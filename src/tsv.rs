//! `rgi tab` / app/ConvertRGIJsonToTSV.py: combine model JSONs and write the TSV report.

use crate::py::{format_fixed, item, py_eq, Dict, Val};
use crate::pycsv::{Cell, CsvWriter};
use crate::pyjson;
use indexmap::IndexMap;
use anyhow::{anyhow, bail, Result};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

/// `ConvertJsonToTSV.__init__`: the JSON path for an output prefix.
pub fn json_path_for(filepath: &Path) -> PathBuf {
    let f_name = filepath.file_name().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default();
    let (_, ext) = splitext(&f_name);
    if ext.to_lowercase() == ".json" {
        filepath.to_path_buf()
    } else {
        filepath.with_file_name(format!("{f_name}.json"))
    }
}

/// Python `os.path.splitext` on a file name.
pub fn splitext(name: &str) -> (String, String) {
    let stripped = name.trim_start_matches('.');
    let lead = name.len() - stripped.len();
    match stripped.rfind('.') {
        Some(i) => {
            let i = i + lead;
            (name[..i].to_string(), name[i..].to_string())
        }
        None => (name.to_string(), String::new()),
    }
}

/// `ConvertJsonToTSV.combine_jsons`: merge per-model JSON files (in order) into the report.
pub fn combine_jsons(filepath: &Path, parts: &[PathBuf]) -> Result<()> {
    let mut loaded = Vec::new();
    for p in parts {
        if p.is_file() {
            loaded.push(pyjson::load_file(p)?);
        }
    }
    let data = merge_parts(loaded)?;
    pyjson::dump_file_dict(&json_path_for(filepath), &data)?;
    Ok(())
}

/// `dict.update`-style merge of the per-model reports, in the order given: a later part adds its
/// hits to an ORF an earlier part already reported, and replaces a hit of the same name.
pub fn merge_parts(parts: Vec<Val>) -> Result<Dict> {
    let mut data = Dict::new();
    // consumed, not borrowed: these reach hundreds of MB, and copying them would double the peak
    for part in parts {
        let part = match part {
            Val::Dict(d) => d,
            _ => bail!("AttributeError: 'list' object has no attribute 'items'"),
        };
        if data.is_empty() {
            data = part;
            continue;
        }
        for (k, v) in part {
            match data.get_mut(&k) {
                Some(Val::Dict(existing)) => match v {
                    Val::Dict(nv) => {
                        for (k2, v2) in nv {
                            existing.insert(k2, v2);
                        }
                    }
                    _ => bail!("TypeError: cannot update dict with non-dict"),
                },
                Some(_) => bail!("AttributeError: object has no attribute 'update'"),
                None => {
                    data.insert(k, v);
                }
            }
        }
    }
    Ok(data)
}

fn g<'a>(d: &'a Dict, k: &str) -> Result<&'a Val> {
    d.get(k).ok_or_else(|| anyhow!("KeyError: '{k}'"))
}

fn py_len(v: &Val) -> Result<i64> {
    match v {
        Val::Str(s) => Ok(s.chars().count() as i64),
        Val::List(l) => Ok(l.len() as i64),
        Val::Dict(d) => Ok(d.len() as i64),
        other => bail!("TypeError: object of type {} has no len()", other.py_repr()),
    }
}

fn snp_text(x: &Dict) -> Result<String> {
    let snp = g(x, "snp")?;
    let s = |k: &str| -> Result<String> {
        match item(snp, k)? {
            Val::Str(s) => Ok(s.clone()),
            other => bail!("TypeError: can only concatenate str (not {})", other.py_repr()),
        }
    };
    Ok(format!("{}{}{}", s("original")?, item(snp, "position")?.py_str(), s("change")?))
}

fn model_id_str(x: &Dict) -> Result<String> {
    match g(x, "model_id")? {
        Val::Str(s) => Ok(s.clone()),
        other => bail!("TypeError: can only concatenate str (not {})", other.py_repr()),
    }
}

fn dedup(v: Vec<String>) -> Vec<String> {
    let mut seen = std::collections::HashSet::new();
    v.into_iter().filter(|x| seen.insert(x.clone())).collect()
}

fn order_categories(best: &Dict) -> Result<[String; 4]> {
    let cats = g(best, "ARO_category")?.as_dict().ok_or_else(|| anyhow!("AttributeError: values"))?;
    let pick = |class: &str| -> Result<String> {
        let mut v: Vec<String> = Vec::new();
        for c in cats.values() {
            if item(c, "category_aro_class_name")?.as_str() == Some(class) {
                v.push(item(c, "category_aro_name")?.py_str());
            }
        }
        v.sort_by_key(|a| a.to_lowercase());
        Ok(v.join("; "))
    };
    Ok([pick("Drug Class")?, pick("Resistance Mechanism")?, pick("AMR Gene Family")?, pick("Antibiotic")?])
}

fn num_sub_abs(a: &Val, b: &Val) -> Result<f64> {
    match (a, b) {
        (Val::Int(x), Val::Int(y)) => Ok((x - y).abs() as f64),
        _ => match (a, b) {
            (Val::Str(_), _) | (_, Val::Str(_)) | (Val::None, _) | (_, Val::None) => {
                bail!("TypeError: unsupported operand type(s) for -")
            }
            _ => {
                let x = a.as_f64().ok_or_else(|| anyhow!("TypeError"))?;
                let y = b.as_f64().ok_or_else(|| anyhow!("TypeError"))?;
                Ok((x - y).abs())
            }
        },
    }
}

fn pct(num: f64, den: i64) -> Result<String> {
    if den == 0 {
        bail!("ZeroDivisionError: division by zero");
    }
    Ok(format_fixed(num / den as f64 * 100.0, 2))
}

/// Python tuple comparison of (bit_score, perc_identity): is `a` > `b`?
fn key_gt(a: &(Val, Val), b: &(Val, Val)) -> bool {
    let cmp = |x: &Val, y: &Val| -> Option<std::cmp::Ordering> {
        match (x, y) {
            (Val::Str(p), Val::Str(q)) => Some(p.cmp(q)),
            _ => x.as_f64()?.partial_cmp(&y.as_f64()?),
        }
    };
    match cmp(&a.0, &b.0) {
        Some(std::cmp::Ordering::Greater) => true,
        Some(std::cmp::Ordering::Equal) | None if py_eq(&a.0, &b.0) => {
            matches!(cmp(&a.1, &b.1), Some(std::cmp::Ordering::Greater))
        }
        _ => false,
    }
}

const HEADER: [&str; 30] = [
    "ORF_ID",
    "Contig",
    "Start",
    "Stop",
    "Orientation",
    "Cut_Off",
    "Pass_Bitscore",
    "Best_Hit_Bitscore",
    "Best_Hit_ARO",
    "Best_Identities",
    "ARO",
    "Model_type",
    "SNPs_in_Best_Hit_ARO",
    "Other_SNPs",
    "Drug Class",
    "Resistance Mechanism",
    "AMR Gene Family",
    "Predicted_DNA",
    "Predicted_Protein",
    "CARD_Protein_Sequence",
    "Percentage Length of Reference Sequence",
    "ID",
    "Model_ID",
    "Nudged",
    "Note",
    "Hit_Start",
    "Hit_End",
    "Antibiotic",
    "AST_Source",
    "CARD_short_name",
];

/// `ConvertJsonToTSV.run` for an output prefix (or a `.json` path).
pub fn run(filepath: &Path) -> Result<()> {
    let json = json_path_for(filepath);
    if !json.is_file() {
        return Ok(());
    }
    let data = match pyjson::load_file(&json)? {
        Val::Dict(d) => d,
        _ => bail!("TypeError: report is not a JSON object"),
    };
    run_with(&json, data)
}

/// The same, for a report already in memory: `rgi main` has just built it, so re-reading the
/// file it wrote (hundreds of MB for a loose-hit-heavy genome) would be pure waste.
pub fn run_with(json: &Path, mut data: Dict) -> Result<()> {
    let f_name = json.file_name().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default();
    let txt = json.with_file_name(format!("{}.txt", splitext(&f_name).0));
    let file = std::fs::File::create(&txt)?;
    let mut w = CsvWriter::new(BufWriter::new(file), '\t');
    // the meta-model column exists only for a run made with --include_meta_models
    let meta = crate::metamodel::column_from_sidecar(json);
    let mut header: Vec<Cell> = HEADER.iter().map(|h| Cell::from(*h)).collect();
    if meta.is_some() {
        header.push(Cell::from("Meta_Models"));
    }
    w.writerow(header)?;
    data.shift_remove("_metadata");
    let res = write_rows(&data, &mut w, meta.as_ref());
    let mut inner = w.into_inner();
    inner.flush()?;
    res
}

fn write_rows<W: Write>(
    data: &Dict,
    w: &mut CsvWriter<W>,
    meta: Option<&IndexMap<String, String>>,
) -> Result<()> {
    for (hsp, hits) in data {
        let hits = hits.as_dict().ok_or_else(|| anyhow!("TypeError: hits are not a dict"))?;
        let mut order: [Vec<(String, (Val, Val))>; 3] = [Vec::new(), Vec::new(), Vec::new()];
        for (hit, h) in hits {
            let h = h.as_dict().ok_or_else(|| anyhow!("TypeError: hit is not a dict"))?;
            let tm = g(h, "type_match")?;
            for (i, name) in ["Perfect", "Strict", "Loose"].iter().enumerate() {
                if tm.as_str() == Some(name) {
                    order[i].push((hit.clone(), (g(h, "bit_score")?.clone(), g(h, "perc_identity")?.clone())));
                }
            }
        }
        let list = if !order[0].is_empty() {
            &order[0]
        } else if !order[1].is_empty() {
            &order[1]
        } else {
            &order[2]
        };
        let mut best_i = match list.first() {
            Some(_) => 0,
            None => bail!("IndexError: pop from empty list"),
        };
        for (i, item) in list.iter().enumerate().skip(1) {
            if key_gt(&item.1, &list[best_i].1) {
                best_i = i;
            }
        }
        let best_key = list[best_i].0.clone();
        let best = hits[&best_key].as_dict().expect("checked above");
        let last = hits.values().last().and_then(|v| v.as_dict()).ok_or_else(|| anyhow!("NameError: hit"))?;
        let dna = best.contains_key("orf_dna_sequence");
        if best.contains_key("ARO_category") {
            let cats = g(last, "ARO_category")?.as_dict().ok_or_else(|| anyhow!("TypeError: ARO_category"))?;
            for c in cats.values() {
                item(c, "category_aro_name")?.as_str().ok_or_else(|| anyhow!("AttributeError: encode"))?;
            }
        }
        let opt = |k: &str| best.get(k).cloned().unwrap_or_else(|| Val::s(""));
        let nudged = opt("nudged");
        let note = opt("note");
        let last_mt = g(last, "model_type_id")?.clone();

        let mut best_snps = String::new();
        let mut other_snps = String::new();
        let collect = |best_snps: &mut String, other_snps: &mut String, dedup_each: bool| -> Result<()> {
            let mut temp2: Vec<String> = Vec::new();
            let mut temp3: Vec<String> = Vec::new();
            for x in hits.values() {
                let x = x.as_dict().ok_or_else(|| anyhow!("TypeError"))?;
                if x.contains_key("snp") {
                    if py_eq(g(x, "model_id")?, g(best, "model_id")?) {
                        temp2.push(snp_text(x)?);
                        *best_snps = temp2.join(", ");
                    } else {
                        temp3.push(format!("{}:{}", snp_text(x)?, model_id_str(x)?));
                        *other_snps = temp3.join(", ");
                    }
                }
                if dedup_each {
                    temp2 = dedup(temp2);
                    *best_snps = temp2.join(", ");
                    temp3 = dedup(temp3);
                    *other_snps = temp3.join(", ");
                }
            }
            Ok(())
        };
        let mut row: Vec<Cell>;
        if dna {
            let (orf_start, orf_end, orf_dna, orf_prot);
            if py_eq(&nudged, &Val::Bool(true)) && g(best, "type_match")?.as_str() == Some("Perfect") {
                orf_start = opt("orf_start_possible");
                orf_end = opt("orf_end_possible");
                orf_dna = opt("orf_dna_sequence_possible");
                orf_prot = opt("orf_prot_sequence_possible");
            } else {
                orf_start = g(best, "orf_start")?.clone();
                orf_end = g(best, "orf_end")?.clone();
                orf_dna = g(best, "orf_dna_sequence")?.clone();
                orf_prot = g(best, "orf_prot_sequence")?.clone();
            }
            if last_mt.eq_int(41091) {
                if best.contains_key("snp") {
                    collect(&mut best_snps, &mut other_snps, false)?;
                } else {
                    best_snps = "n/a".into();
                    other_snps = "n/a".into();
                }
            } else if last_mt.eq_int(40293) || last_mt.eq_int(40295) {
                if best.contains_key("snp") {
                    collect(&mut best_snps, &mut other_snps, true)?;
                } else {
                    best_snps = "n/a".into();
                    other_snps = "n/a".into();
                }
            } else if last_mt.eq_int(40292) {
                best_snps = "n/a".into();
                other_snps = "n/a".into();
            }
            if other_snps.is_empty() {
                other_snps = "n/a".into();
            }
            let percentage = if last_mt.eq_int(40295) {
                pct(num_sub_abs(&orf_end, &orf_start)?, py_len(g(best, "dna_sequence_from_broadstreet")?)?)?
            } else {
                pct(py_len(g(best, "orf_prot_sequence")?)? as f64, py_len(g(best, "sequence_from_broadstreet")?)?)?
            };
            let cats = order_categories(best)?;
            let [c0, c1, c2, c3] = cats;
            row = vec![
                hsp.into(),
                g(best, "orf_from")?.into(),
                orf_start.into(),
                orf_end.into(),
                g(best, "orf_strand")?.into(),
                g(best, "type_match")?.into(),
                g(best, "pass_bitscore")?.into(),
                g(best, "bit_score")?.into(),
                g(best, "ARO_name")?.into(),
                g(best, "perc_identity")?.into(),
                g(best, "ARO_accession")?.into(),
                g(best, "model_type")?.into(),
                best_snps.into(),
                other_snps.into(),
                c0.into(),
                c1.into(),
                c2.into(),
                orf_dna.into(),
                orf_prot.into(),
                g(best, "sequence_from_broadstreet")?.into(),
                percentage.into(),
                best_key.into(),
                g(best, "model_id")?.into(),
                nudged.into(),
                note.into(),
                g(best, "hit_start")?.into(),
                g(best, "hit_end")?.into(),
                c3.into(),
                g(best, "ast_source")?.into(),
                g(best, "CARD_short_name")?.into(),
            ];
        } else {
            if last_mt.eq_int(41091) || last_mt.eq_int(40293) {
                if best.contains_key("snp") {
                    collect(&mut best_snps, &mut other_snps, false)?;
                } else {
                    best_snps = "n/a".into();
                    other_snps = "n/a".into();
                }
            } else if last_mt.eq_int(40292) {
                best_snps = "n/a".into();
                other_snps = "n/a".into();
            }
            let cats = order_categories(best)?;
            let [c0, c1, c2, c3] = cats;
            let percentage =
                pct(py_len(g(best, "orf_prot_sequence")?)? as f64, py_len(g(best, "sequence_from_broadstreet")?)?)?;
            row = vec![
                hsp.into(),
                "".into(),
                "".into(),
                "".into(),
                "".into(),
                g(best, "type_match")?.into(),
                g(best, "pass_bitscore")?.into(),
                g(best, "bit_score")?.into(),
                g(best, "ARO_name")?.into(),
                g(best, "perc_identity")?.into(),
                g(best, "ARO_accession")?.into(),
                g(best, "model_type")?.into(),
                best_snps.into(),
                other_snps.into(),
                c0.into(),
                c1.into(),
                c2.into(),
                "".into(),
                g(best, "orf_prot_sequence")?.into(),
                g(best, "sequence_from_broadstreet")?.into(),
                percentage.into(),
                best_key.into(),
                g(best, "model_id")?.into(),
                nudged.into(),
                note.into(),
                g(best, "hit_start")?.into(),
                g(best, "hit_end")?.into(),
                c3.into(),
                g(best, "ast_source")?.into(),
                g(best, "CARD_short_name")?.into(),
            ];
        }
        if let Some(meta) = meta {
            let model_id = g(best, "model_id").map(|v| v.py_str()).unwrap_or_default();
            row.push(meta.get(&model_id).cloned().unwrap_or_default().into());
        }
        w.writerow(row)?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn splitext_like_python() {
        assert_eq!(splitext("a.json"), ("a".into(), ".json".into()));
        assert_eq!(splitext(".hidden"), (".hidden".into(), "".into()));
        assert_eq!(splitext("a.b.c"), ("a.b".into(), ".c".into()));
        assert_eq!(splitext("noext"), ("noext".into(), "".into()));
        assert_eq!(json_path_for(Path::new("/x/out")), PathBuf::from("/x/out.json"));
        assert_eq!(json_path_for(Path::new("/x/out.JSON")), PathBuf::from("/x/out.JSON"));
    }
}
