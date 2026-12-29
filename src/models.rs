//! Detection models (app/Base.py, HomologModel.py, VariantModel.py,
//! OverexpressionModel.py, RrnaModel.py).
//!
//! Each result dict is built key-by-key in exactly the order RGI builds it, because
//! that order is visible in the JSON output.  Where RGI's `try/except` blocks swallow
//! errors, the corresponding Rust code returns `Err` from an inner closure and the
//! caller logs and continues; errors raised outside those blocks abort the whole
//! model, as an uncaught exception does in RGI's worker processes.

use crate::blastxml::{self, Hsp};
use crate::py::{
    as_str_req, ascii_replace, char_len, item, path, py_float, py_index_char, py_int, py_int_i64, py_isdigit,
    py_rstrip, py_slice, py_split, py_strip, round2, str_repr, trim_after_last_underscore, val_add, val_coord, val_int,
    Dict, Val,
};
use crate::seqio::{reverse_complement, translate11, Faidx};
use anyhow::{anyhow, bail, Result};
use indexmap::IndexMap;
use std::path::Path;

pub type Results = IndexMap<String, Dict>;

/// Everything a model needs besides the BLAST XML.
pub struct Ctx<'a> {
    pub input_type: &'a str,
    pub loose: bool,
    pub include_nudge: bool,
    /// Input FASTA (used by pyfaidx when nudging).
    pub input_sequence: &'a Path,
    pub card: &'a Val,
    pub predicted_dna: &'a IndexMap<String, String>,
    pub predicted_prot: &'a IndexMap<String, String>,
    pub submitted: &'a IndexMap<String, String>,
}

// ------------------------------------------------------------- field parsing

/// `BaseModel.extract_nth_bar`.
pub fn extract_nth_bar(s: &str, n: usize) -> Val {
    let parts: Vec<&str> = s.split('|').collect();
    let tmp = parts.get(n + 3).copied().unwrap_or("");
    let chars: Vec<char> = tmp.chars().collect();
    let found = chars.iter().position(|&c| c == ':').map(|p| p as i64).unwrap_or(-1);
    let from = ((found + 2).max(0) as usize).min(chars.len());
    let result: String = chars[from..].iter().collect();
    let result = py_rstrip(&result).to_string();
    if py_isdigit(&result) {
        return py_int(&result).unwrap_or(Val::Str(result));
    }
    match py_float(&result) {
        Some(f) => Val::Float(f),
        None => Val::Str(result),
    }
}

/// `BaseModel.extract_nth_hash`.
pub fn extract_nth_hash(s: &str, n: usize) -> Result<Val> {
    if !s.contains('#') {
        return Ok(Val::Int(0));
    }
    let arr: Vec<&str> = s.split('#').collect();
    if n >= arr.len() {
        return Ok(Val::s(""));
    }
    let as_int = |x: &str| py_int(x).ok_or_else(|| anyhow!("ValueError: invalid literal for int(): {}", str_repr(x)));
    match n {
        1 | 2 => as_int(arr[n]),
        3 => {
            let v = as_int(arr[n])?;
            Ok(Val::s(if v == Val::Int(1) { "+" } else { "-" }))
        }
        _ => Ok(Val::s(arr[n])),
    }
}

/// `BaseModel.find_num_dash`.
pub fn find_num_dash(subject: &[char], index: i64) -> i64 {
    let mut dash = 0i64;
    let mut out = 0i64;
    for &c in subject {
        if c == '-' {
            dash += 1;
        } else {
            out += 1;
        }
        if out == index {
            break;
        }
    }
    dash
}

fn idx(chars: &[char], i: i64) -> Result<char> {
    py_index_char(chars, i).ok_or_else(|| anyhow!("IndexError: string index out of range"))
}

/// `int(x) + n` style arithmetic on an extract_nth_hash result.
fn hash_plus(v: &Val, n: i64) -> Result<Val> {
    match v {
        Val::Int(i) => Ok(Val::Int(i + n)),
        other => bail!("TypeError: can only concatenate/add numbers, got {}", other.py_repr()),
    }
}

fn val_rstrip(v: &Val) -> Result<String> {
    match v {
        Val::Str(s) => Ok(py_rstrip(s).to_string()),
        other => bail!("AttributeError: {} has no attribute 'rstrip'", other.py_repr()),
    }
}
fn val_trim_underscore(v: &Val) -> Result<String> {
    match v {
        Val::Str(s) => Ok(trim_after_last_underscore(s)),
        other => bail!("AttributeError: {} has no attribute 'rfind'", other.py_repr()),
    }
}

/// Parsed `alignment.title` of a CARD protein DB hit.
struct Title {
    hitid: String,
    model_id: String,
    seq_in_model: String,
}

fn parse_title(title: &str) -> Result<Title> {
    let sp = title.find(' ').ok_or_else(|| anyhow!("ValueError: substring not found"))?;
    let hitid = ascii_replace(&title[..sp]);
    let descr = &title[sp + 1..];
    let us = descr.find('_').ok_or_else(|| anyhow!("ValueError: substring not found"))?;
    let model_id = descr[..us].to_string();
    let sp2 = descr.find(' ').ok_or_else(|| anyhow!("ValueError: substring not found"))?;
    let seq_in_model = if sp2 > us + 1 { descr[us + 1..sp2].to_string() } else { String::new() };
    Ok(Title { hitid, model_id, seq_in_model })
}

/// `BaseModel.get_ast_source`.
pub fn get_ast_source(model: &Val, snp: &Dict) -> Result<String> {
    let s = |k: &str| -> Result<String> {
        match snp.get(k) {
            Some(Val::Str(x)) => Ok(x.clone()),
            Some(other) => bail!("TypeError: can only concatenate str (not {})", other.py_repr()),
            None => bail!("KeyError: {k}"),
        }
    };
    let position = snp.get("position").map(|v| v.py_str()).unwrap_or_default();
    let mutation = format!("{}{}{}", s("original")?, position, s("change")?);
    const SOURCES: [&str; 13] = [
        "Curated-R",
        "FungAMR",
        "CRyPTIC-R",
        "CRyPTIC-S",
        "CRyPTIC-U",
        "ReSeqTB-High",
        "ReSeqTB-Moderate",
        "ReSeqTB-Minimal",
        "ReSeqTB-None",
        "ReSeqTB-Indeterminate",
        "WHO-R",
        "WHO-S",
        "WHO-U",
    ];
    let mut out: Vec<&str> = Vec::new();
    let md = model.as_dict().ok_or_else(|| anyhow!("TypeError: model is not a dict"))?;
    if md.contains_key("model_param") {
        let snpd = path(model, &["model_param", "snp"])?;
        let snpd = snpd.as_dict().ok_or_else(|| anyhow!("AttributeError: 'snp' has no keys()"))?;
        for src in SOURCES {
            if let Some(v) = snpd.get(src) {
                let vals = v.as_dict().ok_or_else(|| anyhow!("AttributeError: no values()"))?;
                if vals.values().any(|x| x.as_str() == Some(mutation.as_str())) {
                    out.push(src);
                }
            }
        }
    }
    Ok(out.join("; "))
}

/// Fields every protein-model hit dict takes from card.json, in RGI's order.
fn card_seq_fields(d: &mut Dict, card_model: &Val, seq: &str, hsp: &Hsp, sbjct_key_first: bool) -> Result<()> {
    let s = path(card_model, &["model_sequences", "sequence", seq])?;
    d.insert("cvterm_id".into(), path(s, &["NCBI_taxonomy", "NCBI_taxonomy_cvterm_id"])?.clone());
    d.insert("query".into(), Val::s(&hsp.query));
    d.insert("match".into(), Val::s(&hsp.mtch));
    let _ = sbjct_key_first;
    d.insert("sequence_from_db".into(), Val::s(&hsp.sbjct));
    d.insert("sequence_from_broadstreet".into(), path(s, &["protein_sequence", "sequence"])?.clone());
    d.insert("dna_sequence_from_broadstreet".into(), path(s, &["dna_sequence", "sequence"])?.clone());
    let dna = item(s, "dna_sequence")?;
    let dna_d = dna.as_dict().ok_or_else(|| anyhow!("AttributeError: no keys()"))?;
    d.insert("partial".into(), dna_d.get("partial").cloned().unwrap_or_else(|| Val::s("0")));
    Ok(())
}

fn perc_identity(d: &mut Dict) -> Result<()> {
    let ident = d.get("max_identities").and_then(|v| v.as_f64()).ok_or_else(|| anyhow!("max_identities"))?;
    let qlen = d.get("query").and_then(|v| v.as_str()).map(char_len).ok_or_else(|| anyhow!("query"))?;
    if qlen == 0 {
        bail!("ZeroDivisionError: float division by zero");
    }
    d.insert("perc_identity".into(), Val::Float(round2(ident * 100.0 / qlen as f64)));
    Ok(())
}

/// How the contig `orf_from` is derived (RGI is inconsistent between dicts).
#[derive(Clone, Copy)]
enum FromMode {
    Rstrip,
    Raw,
}

/// Input-type specific coordinate fields shared by the protein models.
/// Takes each piece separately because the callers assemble them from different sources;
/// grouping them would mean a struct built once per HSP.
#[allow(clippy::too_many_arguments)]
fn coord_fields(
    d: &mut Dict,
    ctx: &Ctx,
    orf: &str,
    query_def: &str,
    hsp: &Hsp,
    real_query_len: i64,
    orf_prot: &str,
    from_mode: FromMode,
) -> Result<()> {
    if ctx.input_type == "contig" {
        let h1 = extract_nth_hash(orf, 1)?;
        d.insert("query_start".into(), hash_plus(&h1, (hsp.query_start - 1) * 3)?);
        d.insert("query_end".into(), hash_plus(&h1, (hsp.query_start - 1) * 3 + real_query_len * 3 - 1)?);
        d.insert("orf_strand".into(), extract_nth_hash(orf, 3)?);
        d.insert("orf_start".into(), extract_nth_hash(orf, 1)?);
        d.insert("orf_end".into(), extract_nth_hash(orf, 2)?);
        let h0 = extract_nth_hash(orf, 0)?;
        let from = match from_mode {
            FromMode::Rstrip => trim_after_last_underscore(&val_rstrip(&h0)?),
            FromMode::Raw => val_trim_underscore(&h0)?,
        };
        d.insert("orf_from".into(), Val::s(from));
        d.insert("hit_start".into(), Val::Int((hsp.sbjct_start - 1) * 3));
        d.insert("hit_end".into(), Val::Int(hsp.sbjct_end * 3));
        let key = py_split(orf, " # ")[0];
        if let Some(dna) = ctx.predicted_dna.get(key) {
            d.insert("orf_dna_sequence".into(), Val::s(dna));
            d.insert("orf_prot_sequence".into(), Val::s(orf_prot));
        } else {
            d.insert("orf_dna_sequence".into(), Val::s(""));
            d.insert("orf_prot_sequence".into(), Val::s(""));
        }
    } else if ctx.input_type == "protein" {
        d.insert("query_start".into(), Val::Int(hsp.query_start));
        d.insert("query_end".into(), Val::Int(hsp.query_start + real_query_len));
        d.insert("query_from".into(), Val::s(query_def));
        d.insert("orf_prot_sequence".into(), Val::s(orf_prot));
        d.insert("hit_start".into(), Val::s(""));
        d.insert("hit_end".into(), Val::s(""));
    }
    Ok(())
}

/// `orf_protein_sequence` as Homolog/Variant derive it (ORF protein FASTA or submitted protein).
fn orf_protein_from_dicts(ctx: &Ctx, orf: &str) -> Result<String> {
    let mut out = String::new();
    if !ctx.predicted_prot.is_empty() {
        // `orfInfo.strip() in dict` compares bytes with str keys and is always False.
        let cut = orf.find(" # ").ok_or_else(|| anyhow!("ValueError: substring not found"))?;
        let key = &orf[..cut];
        let p = ctx.predicted_prot.get(key).ok_or_else(|| anyhow!("KeyError: {}", str_repr(key)))?;
        out = p.trim_matches('*').to_string();
    }
    if !ctx.submitted.is_empty() {
        let key = py_split(orf, " ")[0];
        out = ctx.submitted.get(key).ok_or_else(|| anyhow!("KeyError: {}", str_repr(key)))?.clone();
    }
    Ok(out)
}

fn model_name_ok(card: &Val, model_id: &str) -> Result<()> {
    path(card, &[model_id, "model_name"]).map(|_| ())
}

fn swallow(card: &Val, model_id: &str, r: Result<()>) -> Result<()> {
    if let Err(e) = r {
        crate::warning!("Exception : {} -> Model({})", e, model_id);
        // the except handler itself evaluates json_data[modelID]["model_name"]
        model_name_ok(card, model_id)?;
    }
    Ok(())
}

// ------------------------------------------------------------------ results

#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Which {
    Perfect,
    Strict,
    Loose,
}

pub struct NudgeCtx<'a> {
    pub loose: bool,
    pub include_nudge: bool,
    pub input_type: &'a str,
    pub input_sequence: &'a Path,
}

/// `BaseModel.results`: applies nudges in place and says which dict to report.
pub fn results_select(perfect: &mut Dict, strict: &mut Dict, loose: &mut Dict, nc: &NudgeCtx) -> Option<Which> {
    if perfect.is_empty() && strict.is_empty() && !loose.is_empty() {
        let mut nudged = false;
        if nc.include_nudge {
            nudged = nudge_loose_to_strict(loose);
        }
        // RGI tests `nudged and not loose` and `loose` in separate branches with the same body
        if nudged || nc.loose {
            Some(Which::Loose)
        } else {
            None
        }
    } else if perfect.is_empty() {
        if !strict.is_empty() {
            match nudge_strict_to_perfect(strict, nc) {
                Ok(_) => Some(Which::Strict),
                Err(e) => {
                    crate::error!("{}", e);
                    None
                }
            }
        } else {
            None
        }
    } else {
        Some(Which::Perfect)
    }
}

/// `results` for models whose dicts are fresh per BLAST record.
fn results(blast_results: &mut Results, query: &str, mut perfect: Dict, mut strict: Dict, mut loose: Dict, nc: &NudgeCtx) {
    match results_select(&mut perfect, &mut strict, &mut loose, nc) {
        Some(Which::Perfect) => {
            blast_results.insert(query.to_string(), perfect);
        }
        Some(Which::Strict) => {
            blast_results.insert(query.to_string(), strict);
        }
        Some(Which::Loose) => {
            blast_results.insert(query.to_string(), loose);
        }
        None => {}
    }
}

fn perc_int(e: &Dict) -> i64 {
    e.get("perc_identity").and_then(|v| val_int(v).ok()).unwrap_or(0)
}

/// `BaseModel.nudge_loose_to_strict`.
pub fn nudge_loose_to_strict(loose: &mut Dict) -> bool {
    let mut nudged = false;
    for (_, v) in loose.iter_mut() {
        if let Val::Dict(e) = v {
            let p = perc_int(e);
            if (95..=100).contains(&p) {
                e.insert("type_match".into(), Val::s("Strict"));
                e.insert("nudged".into(), Val::Bool(true));
                nudged = true;
                e.insert("note".into(), Val::s("loose hit with at least 95 percent identity pushed strict"));
            }
        }
    }
    nudged
}

fn get<'a>(e: &'a Dict, k: &str) -> Result<&'a Val> {
    e.get(k).ok_or_else(|| anyhow!("KeyError: {}", str_repr(k)))
}
fn get_str<'a>(e: &'a Dict, k: &str) -> Result<&'a str> {
    as_str_req(get(e, k)?)
}

/// `BaseModel.get_part_sequence`.
fn get_part_sequence(
    fasta: &Path,
    header: &Val,
    start: &Val,
    stop: &Val,
    nterminus: i64,
    strand: &Val,
) -> Result<(String, Val, Val)> {
    let genes = match Faidx::open(fasta) {
        Ok(g) if g.total_len() > 0 => g,
        Ok(_) => bail!("TypeError: cannot unpack non-iterable NoneType object"),
        Err(e) => {
            crate::error!("{}", e);
            bail!("TypeError: cannot unpack non-iterable NoneType object");
        }
    };
    let name = as_str_req(header).map_err(|_| anyhow!("FetchError: invalid rname"))?;
    let fetch = |s: &Val, e: &Val| -> Result<String> { genes.fetch(name, val_coord(s)?, val_coord(e)?) };
    match strand.as_str() {
        Some("-") => {
            let _start = val_add(stop, 1)?;
            let _stop = val_add(stop, nterminus)?;
            if nterminus == 0 {
                Ok((fetch(start, stop)?, start.clone(), stop.clone()))
            } else {
                Ok((fetch(&_start, &_stop)?, _start, _stop))
            }
        }
        Some("+") => {
            let mut _start = val_add(start, -nterminus)?;
            let mut _stop = val_add(start, -1)?;
            if _start.as_f64().map(|x| x <= 0.0).unwrap_or(false) {
                _start = Val::Int(1);
            }
            if _stop.as_f64().map(|x| x <= 0.0).unwrap_or(false) {
                _stop = Val::Int(1);
            }
            if nterminus == 0 {
                Ok((fetch(start, stop)?, start.clone(), stop.clone()))
            } else {
                Ok((fetch(&_start, &_stop)?, _start, _stop))
            }
        }
        _ => bail!("TypeError: cannot unpack non-iterable NoneType object"),
    }
}

/// `BaseModel.nudge_strict_to_perfect`.
pub fn nudge_strict_to_perfect(strict: &mut Dict, nc: &NudgeCtx) -> Result<bool> {
    let mut nudged = false;
    let keys: Vec<String> = strict.keys().cloned().collect();
    for s in keys {
        let e = match strict.get_mut(&s) {
            Some(Val::Dict(e)) => e,
            _ => bail!("TypeError: hit is not a dict"),
        };
        let perc = val_int(get(e, "perc_identity")?)?;
        let is_strict = get(e, "type_match")?.as_str() == Some("Strict");
        let is_40292 = get(e, "model_type_id")?.eq_int(40292);
        if !(perc == 100 && is_strict && is_40292 && nc.input_type == "contig") {
            continue;
        }
        let reference = get_str(e, "sequence_from_broadstreet")?.to_string();
        let query = get_str(e, "orf_prot_sequence")?.to_string();
        let (rlen, qlen) = (char_len(&reference), char_len(&query));
        if qlen < rlen && reference.contains(&query) {
            let length_nucleotides = (rlen - char_len(get_str(e, "match")?)) * 3;
            let (partial_bases, orf_start_, orf_end_) = get_part_sequence(
                nc.input_sequence,
                get(e, "orf_from")?,
                get(e, "orf_start")?,
                get(e, "orf_end")?,
                length_nucleotides,
                get(e, "orf_strand")?,
            )?;
            if char_len(&partial_bases) % 3 == 0 {
                let orf_dna_sequence_;
                let partial_protein;
                if get(e, "orf_strand")?.as_str() == Some("-") {
                    e.insert("orf_end_possible".into(), val_add(&orf_end_, 1)?);
                    let os = get(e, "orf_start")?.clone();
                    e.insert("orf_start_possible".into(), os);
                    let rc = reverse_complement(&partial_bases);
                    orf_dna_sequence_ = format!("{}{}", rc, get_str(e, "orf_dna_sequence")?);
                    partial_protein = translate11(&rc, false)?;
                } else {
                    e.insert("orf_start_possible".into(), orf_start_.clone());
                    let oe = val_int(get(e, "orf_end")?)? + 1;
                    e.insert("orf_end_possible".into(), Val::Int(oe));
                    orf_dna_sequence_ = format!("{}{}", partial_bases, get_str(e, "orf_dna_sequence")?);
                    partial_protein = translate11(&partial_bases, false)?.trim_matches('*').to_string();
                }
                let mut pp = String::new();
                if let Some(first) = partial_protein.chars().next() {
                    pp = first.to_string();
                    if matches!(first, 'L' | 'M' | 'I' | 'V') {
                        pp = format!("M{}", &partial_protein[first.len_utf8()..]);
                    }
                }
                let combine = format!("{}{}", pp, get_str(e, "match")?);
                if get(e, "sequence_from_broadstreet")?.as_str() == Some(combine.as_str()) {
                    nudged = true;
                    e.insert("type_match".into(), Val::s("Perfect"));
                    e.insert("nudged".into(), Val::Bool(nudged));
                    e.insert("note".into(), Val::s("possible complete gene, missing n-terminus"));
                    e.insert("missed_bases_by_prodigal".into(), Val::s(&partial_bases));
                    e.insert("orf_dna_sequence_possible".into(), Val::s(orf_dna_sequence_));
                    e.insert("orf_prot_sequence_possible".into(), Val::s(combine));
                }
            }
        } else if qlen > rlen && query.contains(&reference) {
            if get(e, "partial")?.as_str() == Some("0") {
                let dna = get_str(e, "dna_sequence_from_broadstreet")?.to_string();
                let start_codon = py_slice(&dna, None, Some(3));
                let stop_codon = py_slice(&dna, Some(-3), None);
                let starts = ["TTG", "CTG", "ATT", "ATC", "ATA", "ATG", "GTG"];
                let stops = ["TAA", "TAG", "TGA"];
                if starts.contains(&start_codon.as_str()) && stops.contains(&stop_codon.as_str()) {
                    e.insert(
                        "note".into(),
                        Val::s("possible complete gene, reference contained within open reading frame"),
                    );
                    e.insert("orf_prot_sequence_possible".into(), Val::s(""));
                    let dlen = char_len(&dna);
                    if get(e, "orf_strand")?.as_str() == Some("-") {
                        let os = get(e, "orf_start")?.clone();
                        e.insert("orf_start_possible".into(), os);
                        let oe = val_int(get(e, "orf_start")?)? + dlen - 1;
                        e.insert("orf_end_possible".into(), Val::Int(oe));
                    } else {
                        let os = val_int(get(e, "orf_end")?)? - dlen + 1;
                        e.insert("orf_start_possible".into(), Val::Int(os));
                        let oe = val_int(get(e, "orf_end")?)?;
                        e.insert("orf_end_possible".into(), Val::Int(oe));
                    }
                    let (partial_bases, _, _) = get_part_sequence(
                        nc.input_sequence,
                        get(e, "orf_from")?,
                        get(e, "orf_start_possible")?,
                        get(e, "orf_end_possible")?,
                        0,
                        get(e, "orf_strand")?,
                    )?;
                    let possible = if get(e, "orf_strand")?.as_str() == Some("-") {
                        reverse_complement(&partial_bases)
                    } else {
                        partial_bases
                    };
                    e.insert("orf_dna_sequence_possible".into(), Val::s(&possible));
                    if char_len(&possible) % 3 == 0 {
                        let prot = translate11(&possible, false)?.trim_matches('*').to_string();
                        e.insert("orf_prot_sequence_possible".into(), Val::s(&prot));
                        if get(e, "sequence_from_broadstreet")?.as_str() == Some(prot.as_str()) {
                            e.insert("type_match".into(), Val::s("Perfect"));
                            nudged = true;
                        }
                    } else {
                        crate::warning!(
                            "incorrect open reading frame for coordinate: {}-{} on strand {} for {}",
                            get(e, "orf_start_possible")?.py_str(),
                            get(e, "orf_end_possible")?.py_str(),
                            get(e, "orf_strand")?.py_str(),
                            get(e, "orf_from")?.py_str()
                        );
                    }
                    e.insert("nudged".into(), Val::Bool(nudged));
                } else {
                    crate::warning!(
                        "partial gene in card reference: {}, start_codon: {},  stop_codon: {}",
                        get(e, "ARO_name")?.py_str(),
                        start_codon,
                        stop_codon
                    );
                }
            } else {
                crate::warning!("partial gene in card reference: {}", get(e, "ARO_name")?.py_str());
            }
        }
    }
    Ok(nudged)
}

// ------------------------------------------------------------ the 4 models

fn nudge_ctx<'a>(ctx: &'a Ctx) -> NudgeCtx<'a> {
    NudgeCtx {
        loose: ctx.loose,
        include_nudge: ctx.include_nudge,
        input_type: ctx.input_type,
        input_sequence: ctx.input_sequence,
    }
}

fn ungapped_len(s: &str) -> i64 {
    s.chars().filter(|&c| c != '-').count() as i64
}

/// Common header fields: card lookups that every protein-model dict performs.
fn cs(card_model: &Val, k: &str) -> Result<Val> {
    Ok(item(card_model, k)?.clone())
}

/// HomologModel.Homolog.run
pub fn run_homolog(ctx: &Ctx, xml: &Path) -> Result<Results> {
    let mut blast_results = Results::new();
    let nc = nudge_ctx(ctx);
    let card = ctx.card;
    blastxml::parse(xml, |rec| {
        let mut perfect = Dict::new();
        let mut strict = Dict::new();
        let mut loose = Dict::new();
        for al in &rec.alignments {
            let title = &al.title;
            let orf = ascii_replace(&rec.query);
            let model_type_id = extract_nth_bar(title, 0);
            if model_type_id != Val::Int(40292) {
                continue;
            }
            let t = parse_title(title)?;
            let pass_bitscore = extract_nth_bar(title, 1).py_str();
            let mut init = 0;
            for hsp in &al.hsps {
                let real_query_len = ungapped_len(&hsp.query);
                let mut card_sequence = String::new();
                match path(card, &[&t.model_id, "model_sequences", "sequence", &t.seq_in_model, "protein_sequence", "sequence"]) {
                    Ok(v) => card_sequence = v.py_str(),
                    Err(e) => crate::warning!(
                        "Exception : {} -> Model({}) missing in database. Please generate new database.",
                        e,
                        t.model_id
                    ),
                }
                let orf_prot = orf_protein_from_dicts(ctx, &orf)?;
                let r: Result<()> = (|| {
                    let m = item(card, &t.model_id)?;
                    if card_sequence.to_uppercase() == orf_prot.to_uppercase()
                        || hsp.mtch.to_uppercase() == card_sequence.to_uppercase()
                    {
                        let mut d = Dict::new();
                        d.insert("type_match".into(), Val::s("Perfect"));
                        d.insert("ast_source".into(), Val::s(""));
                        d.insert("CARD_short_name".into(), cs(m, "CARD_short_name")?);
                        d.insert("model_id".into(), Val::s(&t.model_id));
                        d.insert("orf_strand".into(), extract_nth_bar(&orf, 0));
                        d.insert("orf_start".into(), extract_nth_bar(&orf, 1));
                        d.insert("orf_end".into(), extract_nth_bar(&orf, 2));
                        d.insert("orf_from".into(), Val::s(""));
                        d.insert("model_name".into(), cs(m, "model_name")?);
                        d.insert("model_type".into(), cs(m, "model_type")?);
                        d.insert("model_type_id".into(), model_type_id.clone());
                        d.insert("pass_evalue".into(), Val::s("n/a"));
                        d.insert("pass_bitscore".into(), Val::s(&pass_bitscore));
                        d.insert("ARO_accession".into(), cs(m, "ARO_accession")?);
                        d.insert("ARO_name".into(), cs(m, "ARO_name")?);
                        d.insert("ARO_category".into(), cs(m, "ARO_category")?);
                        d.insert("evalue".into(), Val::Float(hsp.expect));
                        d.insert("bit_score".into(), Val::Float(hsp.bits));
                        d.insert("max_identities".into(), Val::Int(hsp.identities));
                        card_seq_fields(&mut d, m, &t.seq_in_model, hsp, false)?;
                        coord_fields(&mut d, ctx, &orf, &rec.query, hsp, real_query_len, &orf_prot, FromMode::Rstrip)?;
                        perc_identity(&mut d)?;
                        perfect.insert(format!("{}|hsp_num:{}", t.hitid, init), Val::Dict(d));
                        init += 1;
                    } else if hsp.bits >= py_float(&pass_bitscore).ok_or_else(|| anyhow!("ValueError: float()"))? {
                        let mut d = Dict::new();
                        d.insert("type_match".into(), Val::s("Strict"));
                        d.insert("ast_source".into(), Val::s(""));
                        d.insert("CARD_short_name".into(), cs(m, "CARD_short_name")?);
                        d.insert("orf_strand".into(), extract_nth_bar(&orf, 0));
                        d.insert("orf_start".into(), extract_nth_bar(&orf, 1));
                        d.insert("orf_end".into(), extract_nth_bar(&orf, 2));
                        d.insert("orf_from".into(), Val::s(""));
                        d.insert("model_name".into(), cs(m, "model_name")?);
                        d.insert("model_type".into(), cs(m, "model_type")?);
                        d.insert("model_type_id".into(), model_type_id.clone());
                        d.insert("model_id".into(), Val::s(&t.model_id));
                        d.insert("pass_evalue".into(), Val::s("n/a"));
                        d.insert("pass_bitscore".into(), Val::s(&pass_bitscore));
                        d.insert("ARO_accession".into(), cs(m, "ARO_accession")?);
                        d.insert("ARO_name".into(), cs(m, "ARO_name")?);
                        d.insert("ARO_category".into(), cs(m, "ARO_category")?);
                        d.insert("evalue".into(), Val::Float(hsp.expect));
                        d.insert("bit_score".into(), Val::Float(hsp.bits));
                        d.insert("max_identities".into(), Val::Int(hsp.identities));
                        card_seq_fields(&mut d, m, &t.seq_in_model, hsp, false)?;
                        coord_fields(&mut d, ctx, &orf, &rec.query, hsp, real_query_len, &orf_prot, FromMode::Rstrip)?;
                        perc_identity(&mut d)?;
                        strict.insert(format!("{}|hsp_num:{}", t.hitid, init), Val::Dict(d));
                        init += 1;
                    } else {
                        let mut d = Dict::new();
                        d.insert("type_match".into(), Val::s("Loose"));
                        d.insert("ast_source".into(), Val::s(""));
                        d.insert("CARD_short_name".into(), cs(m, "CARD_short_name")?);
                        d.insert("orf_strand".into(), extract_nth_bar(&orf, 0));
                        d.insert("orf_start".into(), extract_nth_bar(&orf, 1));
                        d.insert("orf_end".into(), extract_nth_bar(&orf, 2));
                        d.insert("orf_from".into(), Val::s(""));
                        d.insert("model_name".into(), cs(m, "model_name")?);
                        d.insert("model_type".into(), cs(m, "model_type")?);
                        d.insert("model_type_id".into(), model_type_id.clone());
                        d.insert("pass_evalue".into(), Val::s("n/a"));
                        d.insert("pass_bitscore".into(), Val::s(&pass_bitscore));
                        d.insert("model_id".into(), Val::s(&t.model_id));
                        d.insert("ARO_accession".into(), cs(m, "ARO_accession")?);
                        d.insert("ARO_name".into(), cs(m, "ARO_name")?);
                        d.insert("ARO_category".into(), cs(m, "ARO_category")?);
                        d.insert("evalue".into(), Val::Float(hsp.expect));
                        d.insert("max_identities".into(), Val::Int(hsp.identities));
                        d.insert("bit_score".into(), Val::Float(hsp.bits));
                        card_seq_fields(&mut d, m, &t.seq_in_model, hsp, false)?;
                        coord_fields(&mut d, ctx, &orf, &rec.query, hsp, real_query_len, &orf_prot, FromMode::Raw)?;
                        perc_identity(&mut d)?;
                        loose.insert(format!("{}|hsp_num:{}", t.hitid, init), Val::Dict(d));
                        init += 1;
                    }
                    Ok(())
                })();
                swallow(card, &t.model_id, r)?;
            }
        }
        results(&mut blast_results, &rec.query, perfect, strict, loose, &nc);
        Ok(())
    })?;
    Ok(blast_results)
}

/// SNP description used by the variant-type models.
#[derive(Clone)]
struct Snp {
    original: String,
    change: String,
    position: Val,
}

impl Snp {
    fn to_dict(&self) -> Dict {
        let mut d = Dict::new();
        d.insert("original".into(), Val::s(&self.original));
        d.insert("change".into(), Val::s(&self.change));
        d.insert("position".into(), self.position.clone());
        d
    }
}

fn str_or_attr_err(v: &Val, what: &str) -> Result<String> {
    match v {
        Val::Str(s) => Ok(s.clone()),
        other => bail!("AttributeError: {} has no attribute '{}'", other.py_repr(), what),
    }
}

/// VariantModel.Variant.run
pub fn run_variant(ctx: &Ctx, xml: &Path) -> Result<Results> {
    let mut blast_results = Results::new();
    let nc = nudge_ctx(ctx);
    let card = ctx.card;
    blastxml::parse(xml, |rec| {
        let perfect = Dict::new();
        let mut strict = Dict::new();
        let mut loose = Dict::new();
        for al in &rec.alignments {
            let title = &al.title;
            let orf = ascii_replace(&rec.query);
            let model_type_id = extract_nth_bar(title, 0);
            let t = parse_title(title)?;
            let pass_value = extract_nth_bar(title, 1);
            if model_type_id != Val::Int(40293) {
                continue;
            }
            let true_pass_evalue = match &pass_value {
                Val::Int(i) => *i as f64,
                Val::Float(f) => *f,
                Val::Str(s) => match py_float(s) {
                    Some(f) => f,
                    None => {
                        let cut = s.find(' ').map(|i| i as i64).unwrap_or(-1);
                        let head = py_slice(s, Some(0), Some(cut));
                        py_float(&head).ok_or_else(|| anyhow!("ValueError: could not convert string to float"))?
                    }
                },
                other => other.as_f64().ok_or_else(|| anyhow!("TypeError: float()"))?,
            };
            let mut init = 0;
            let evalue_snp = str_or_attr_err(&extract_nth_bar(title, 2), "split")?;
            let mut snps: Vec<Snp> = Vec::new();
            for each_snp in evalue_snp.split(',') {
                let digits: String = each_snp.chars().filter(|c| c.is_ascii_digit()).collect();
                let position = py_int_i64(&digits).ok_or_else(|| anyhow!("ValueError: invalid literal for int()"))?;
                let parts = py_split(each_snp, &digits);
                snps.push(Snp {
                    original: parts[0].to_string(),
                    change: parts[parts.len() - 1].to_string(),
                    position: Val::Int(position),
                });
            }
            for hsp in &al.hsps {
                let real_query_len = ungapped_len(&hsp.query);
                let real_sbjct_len = ungapped_len(&hsp.sbjct);
                let qc: Vec<char> = hsp.query.chars().collect();
                let sc: Vec<char> = hsp.sbjct.chars().collect();
                #[allow(clippy::needless_range_loop)]
                // indexed because the "Var" branch below writes back into snps[si]
                for si in 0..snps.len() {
                    let pos = snps[si].position.as_i64().unwrap_or(0);
                    let ori = snps[si].original.clone();
                    let mut chan = snps[si].change.clone();
                    if !(hsp.sbjct_start < pos && hsp.sbjct_start + real_sbjct_len > pos) {
                        continue;
                    }
                    let orf_prot = orf_protein_from_dicts(ctx, &orf)?;
                    let k = pos - hsp.sbjct_start + find_num_dash(&sc, pos - hsp.sbjct_start);
                    let wildtype = idx(&sc, k)?.to_string();
                    let qry = k;
                    if chan == "Var" {
                        chan = idx(&qc, k)?.to_string();
                        if idx(&qc, qry)?.to_string() == chan && chan != wildtype {
                            snps[si].change = chan.clone();
                        } else {
                            chan = String::new();
                        }
                    }
                    if idx(&qc, qry)?.to_string() != chan {
                        continue;
                    }
                    let d_pos = pos - hsp.sbjct_start - find_num_dash(&qc, pos - hsp.sbjct_start);
                    let mut query_snps = Dict::new();
                    query_snps.insert("original".into(), Val::s(&ori));
                    query_snps.insert("change".into(), Val::s(&chan));
                    query_snps.insert("position".into(), Val::Int(d_pos + 1));
                    let eachs = snps[si].to_dict();
                    let r: Result<()> = (|| {
                        let m = item(card, &t.model_id)?;
                        if hsp.bits >= true_pass_evalue {
                            let mut d = Dict::new();
                            d.insert("type_match".into(), Val::s("Strict"));
                            d.insert("snp".into(), Val::Dict(eachs.clone()));
                            d.insert("ast_source".into(), Val::s(get_ast_source(m, &eachs)?));
                            d.insert("CARD_short_name".into(), cs(m, "CARD_short_name")?);
                            d.insert("query_snp".into(), Val::Dict(query_snps.clone()));
                            d.insert("orf_strand".into(), extract_nth_bar(&orf, 0));
                            d.insert("orf_start".into(), extract_nth_bar(&orf, 1));
                            d.insert("orf_end".into(), extract_nth_bar(&orf, 2));
                            d.insert("orf_from".into(), Val::s(""));
                            d.insert("model_name".into(), cs(m, "model_name")?);
                            d.insert("model_type".into(), cs(m, "model_type")?);
                            d.insert("model_type_id".into(), model_type_id.clone());
                            d.insert("model_id".into(), Val::s(&t.model_id));
                            d.insert("pass_evalue".into(), Val::s("n/a"));
                            d.insert("pass_bitscore".into(), pass_value.clone());
                            d.insert("ARO_accession".into(), cs(m, "ARO_accession")?);
                            d.insert("ARO_name".into(), cs(m, "ARO_name")?);
                            d.insert("ARO_category".into(), cs(m, "ARO_category")?);
                            d.insert("evalue".into(), Val::Float(hsp.expect));
                            d.insert("max_identities".into(), Val::Int(hsp.identities));
                            d.insert("bit_score".into(), Val::Float(hsp.bits));
                            card_seq_fields(&mut d, m, &t.seq_in_model, hsp, false)?;
                            coord_fields(&mut d, ctx, &orf, &rec.query, hsp, real_query_len, &orf_prot, FromMode::Raw)?;
                            perc_identity(&mut d)?;
                            strict.insert(format!("{}|hsp_num:{}", t.hitid, init), Val::Dict(d));
                            init += 1;
                        } else {
                            let mut d = Dict::new();
                            d.insert("type_match".into(), Val::s("Loose"));
                            d.insert("snp".into(), Val::Dict(eachs.clone()));
                            d.insert("ast_source".into(), Val::s(get_ast_source(m, &eachs)?));
                            d.insert("CARD_short_name".into(), cs(m, "CARD_short_name")?);
                            d.insert("query_snp".into(), Val::Dict(query_snps.clone()));
                            d.insert("orf_strand".into(), extract_nth_bar(&orf, 0));
                            d.insert("orf_start".into(), extract_nth_bar(&orf, 1));
                            d.insert("orf_end".into(), extract_nth_bar(&orf, 2));
                            d.insert("orf_from".into(), Val::s(""));
                            d.insert("model_name".into(), cs(m, "model_name")?);
                            d.insert("model_type".into(), cs(m, "model_type")?);
                            d.insert("model_type_id".into(), model_type_id.clone());
                            d.insert("pass_evalue".into(), Val::s("n/a"));
                            d.insert("pass_bitscore".into(), pass_value.clone());
                            d.insert("model_id".into(), Val::s(&t.model_id));
                            d.insert("ARO_accession".into(), cs(m, "ARO_accession")?);
                            d.insert("ARO_name".into(), cs(m, "ARO_name")?);
                            d.insert("ARO_category".into(), cs(m, "ARO_category")?);
                            d.insert("evalue".into(), Val::Float(hsp.expect));
                            d.insert("bit_score".into(), Val::Float(hsp.bits));
                            d.insert("max_identities".into(), Val::Int(hsp.identities));
                            card_seq_fields(&mut d, m, &t.seq_in_model, hsp, false)?;
                            coord_fields(&mut d, ctx, &orf, &rec.query, hsp, real_query_len, &orf_prot, FromMode::Raw)?;
                            perc_identity(&mut d)?;
                            loose.insert(format!("{}|hsp_num:{}", t.hitid, init), Val::Dict(d));
                            init += 1;
                        }
                        Ok(())
                    })();
                    swallow(card, &t.model_id, r)?;
                }
            }
        }
        results(&mut blast_results, &rec.query, perfect, strict, loose, &nc);
        Ok(())
    })?;
    Ok(blast_results)
}

/// OverexpressionModel.Overexpression.run
pub fn run_overexpression(ctx: &Ctx, xml: &Path) -> Result<Results> {
    let mut blast_results = Results::new();
    let nc = nudge_ctx(ctx);
    let card = ctx.card;
    // `card_sequence` is a function-scope variable in RGI that is only ever set to "".
    let mut card_sequence_defined = false;
    blastxml::parse(xml, |rec| {
        let perfect = Dict::new();
        let mut strict = Dict::new();
        let mut loose = Dict::new();
        for al in &rec.alignments {
            let title = &al.title;
            let orf = ascii_replace(&rec.query);
            let model_type_id = extract_nth_bar(title, 0);
            if model_type_id != Val::Int(41091) {
                continue;
            }
            let t = parse_title(title)?;
            let mut init = 0;
            let snp = str_or_attr_err(&extract_nth_bar(title, 2), "split")?;
            let pass_bitscore = extract_nth_bar(title, 1).py_str();
            let mut snps: Vec<Snp> = Vec::new();
            for each in snp.split(',') {
                let chars: Vec<char> = each.chars().collect();
                if chars.is_empty() {
                    bail!("IndexError: string index out of range");
                }
                snps.push(Snp {
                    original: chars[0].to_string(),
                    change: chars[chars.len() - 1].to_string(),
                    position: Val::s(py_slice(each, Some(1), Some(-1))),
                });
            }
            for hsp in &al.hsps {
                let real_query_len = ungapped_len(&hsp.query);
                match path(card, &[&t.model_id, "model_sequences", "sequence", &t.seq_in_model, "protein_sequence", "sequence"]) {
                    Ok(_) => card_sequence_defined = true,
                    Err(e) => crate::warning!(
                        "Exception : {} -> Model({}) missing in database. Please generate new database.",
                        e,
                        t.model_id
                    ),
                }
                let mut orf_prot = String::new();
                if !ctx.predicted_dna.is_empty() {
                    let cut = orf.find(" # ").ok_or_else(|| anyhow!("ValueError: substring not found"))?;
                    let key = &orf[..cut];
                    let dna = ctx.predicted_dna.get(key).ok_or_else(|| anyhow!("KeyError: {}", str_repr(key)))?;
                    orf_prot = translate11(dna, false)?.trim_matches('*').to_string();
                }
                if !ctx.submitted.is_empty() {
                    let key = py_split(&orf, " ")[0];
                    orf_prot = ctx.submitted.get(key).ok_or_else(|| anyhow!("KeyError: {}", str_repr(key)))?.clone();
                }
                let qc: Vec<char> = hsp.query.chars().collect();
                let sc: Vec<char> = hsp.sbjct.chars().collect();
                let r: Result<()> = (|| {
                    if !card_sequence_defined {
                        bail!("NameError: name 'card_sequence' is not defined");
                    }
                    if orf_prot.to_uppercase().is_empty() {
                        // Perfect branch: extract_nth_bar() on bytes raises TypeError
                        let m = item(card, &t.model_id)?;
                        cs(m, "CARD_short_name")?;
                        bail!("TypeError: a bytes-like object is required, not 'str'");
                    } else if hsp.bits >= py_float(&pass_bitscore).ok_or_else(|| anyhow!("ValueError: float()"))? {
                        let mut snp_counter = 0;
                        for eachs in &snps {
                            let pos = py_int_i64(eachs.position.as_str().unwrap_or(""))
                                .ok_or_else(|| anyhow!("ValueError: invalid literal for int()"))?;
                            if !(hsp.sbjct_start < pos && hsp.sbjct_start + real_query_len > pos) {
                                continue;
                            }
                            let qry = pos - hsp.sbjct_start + find_num_dash(&sc, pos - hsp.sbjct_start);
                            if idx(&qc, qry)?.to_string() != eachs.change {
                                continue;
                            }
                            snp_counter += 1;
                            let m = item(card, &t.model_id)?;
                            let ed = eachs.to_dict();
                            let mut d = Dict::new();
                            d.insert("type_match".into(), Val::s("Strict"));
                            d.insert("ast_source".into(), Val::s(get_ast_source(m, &ed)?));
                            d.insert("CARD_short_name".into(), cs(m, "CARD_short_name")?);
                            d.insert("orf_strand".into(), extract_nth_bar(&orf, 0));
                            d.insert("orf_start".into(), extract_nth_bar(&orf, 1));
                            d.insert("orf_end".into(), extract_nth_bar(&orf, 2));
                            d.insert("orf_from".into(), Val::s(""));
                            d.insert("model_name".into(), cs(m, "model_name")?);
                            d.insert("model_type".into(), cs(m, "model_type")?);
                            d.insert("model_type_id".into(), model_type_id.clone());
                            d.insert("model_id".into(), Val::s(&t.model_id));
                            d.insert("snp".into(), Val::Dict(ed));
                            d.insert("pass_evalue".into(), Val::s("n/a"));
                            d.insert("pass_bitscore".into(), Val::s(&pass_bitscore));
                            d.insert("ARO_accession".into(), cs(m, "ARO_accession")?);
                            d.insert("ARO_name".into(), cs(m, "ARO_name")?);
                            d.insert("ARO_category".into(), cs(m, "ARO_category")?);
                            d.insert("evalue".into(), Val::Float(hsp.expect));
                            d.insert("bit_score".into(), Val::Float(hsp.bits));
                            d.insert("max_identities".into(), Val::Int(hsp.identities));
                            card_seq_fields(&mut d, m, &t.seq_in_model, hsp, false)?;
                            coord_fields(&mut d, ctx, &orf, &rec.query, hsp, real_query_len, &orf_prot, FromMode::Rstrip)?;
                            perc_identity(&mut d)?;
                            strict.insert(format!("{}|hsp_num:{}", t.hitid, init), Val::Dict(d));
                            init += 1;
                        }
                        if snp_counter == 0 {
                            let m = item(card, &t.model_id)?;
                            let mut d = Dict::new();
                            d.insert("type_match".into(), Val::s("Strict"));
                            d.insert("ast_source".into(), Val::s(""));
                            d.insert("CARD_short_name".into(), cs(m, "CARD_short_name")?);
                            d.insert("orf_strand".into(), extract_nth_bar(&orf, 0));
                            d.insert("orf_start".into(), extract_nth_bar(&orf, 1));
                            d.insert("orf_end".into(), extract_nth_bar(&orf, 2));
                            d.insert("orf_from".into(), Val::s(""));
                            d.insert("model_name".into(), cs(m, "model_name")?);
                            d.insert("model_type".into(), cs(m, "model_type")?);
                            d.insert("model_type_id".into(), model_type_id.clone());
                            d.insert("model_id".into(), Val::s(&t.model_id));
                            d.insert("pass_evalue".into(), Val::s("n/a"));
                            d.insert("pass_bitscore".into(), Val::s(&pass_bitscore));
                            d.insert("ARO_accession".into(), cs(m, "ARO_accession")?);
                            d.insert("ARO_name".into(), cs(m, "ARO_name")?);
                            d.insert("ARO_category".into(), cs(m, "ARO_category")?);
                            d.insert("evalue".into(), Val::Float(hsp.expect));
                            d.insert("bit_score".into(), Val::Float(hsp.bits));
                            d.insert("max_identities".into(), Val::Int(hsp.identities));
                            card_seq_fields(&mut d, m, &t.seq_in_model, hsp, false)?;
                            coord_fields(&mut d, ctx, &orf, &rec.query, hsp, real_query_len, &orf_prot, FromMode::Rstrip)?;
                            perc_identity(&mut d)?;
                            strict.insert(format!("{}|hsp_num:{}", t.hitid, init), Val::Dict(d));
                            init += 1;
                        }
                    } else {
                        let m = item(card, &t.model_id)?;
                        let mut d = Dict::new();
                        d.insert("type_match".into(), Val::s("Loose"));
                        d.insert("ast_source".into(), Val::s(""));
                        d.insert("CARD_short_name".into(), cs(m, "CARD_short_name")?);
                        d.insert("orf_strand".into(), extract_nth_bar(&orf, 0));
                        d.insert("orf_start".into(), extract_nth_bar(&orf, 1));
                        d.insert("orf_end".into(), extract_nth_bar(&orf, 2));
                        d.insert("orf_from".into(), Val::s(""));
                        d.insert("model_name".into(), cs(m, "model_name")?);
                        d.insert("model_type".into(), cs(m, "model_type")?);
                        d.insert("model_type_id".into(), model_type_id.clone());
                        d.insert("pass_evalue".into(), Val::s("n/a"));
                        d.insert("pass_bitscore".into(), Val::s(&pass_bitscore));
                        d.insert("model_id".into(), Val::s(&t.model_id));
                        d.insert("ARO_accession".into(), cs(m, "ARO_accession")?);
                        d.insert("ARO_name".into(), cs(m, "ARO_name")?);
                        d.insert("ARO_category".into(), cs(m, "ARO_category")?);
                        d.insert("evalue".into(), Val::Float(hsp.expect));
                        d.insert("max_identities".into(), Val::Int(hsp.identities));
                        d.insert("bit_score".into(), Val::Float(hsp.bits));
                        card_seq_fields(&mut d, m, &t.seq_in_model, hsp, false)?;
                        coord_fields(&mut d, ctx, &orf, &rec.query, hsp, real_query_len, &orf_prot, FromMode::Raw)?;
                        perc_identity(&mut d)?;
                        loose.insert(format!("{}|hsp_num:{}", t.hitid, init), Val::Dict(d));
                        init += 1;
                    }
                    Ok(())
                })();
                swallow(card, &t.model_id, r)?;
            }
        }
        results(&mut blast_results, &rec.query, perfect, strict, loose, &nc);
        Ok(())
    })?;
    Ok(blast_results)
}

/// RrnaModel.Rrna.run
///
/// RGI reuses one perfect/strict/loose dict per BLAST record and stores *references*
/// to it under several result keys, so later additions show up under earlier keys.
/// We keep the dicts per record and resolve the references at the end.
pub fn run_rrna(card: &Val, xml: &Path, loose_flag: bool, include_nudge: bool, input_sequence: &Path) -> Result<Results> {
    let nc = NudgeCtx { loose: loose_flag, include_nudge, input_type: "", input_sequence };
    let mut records: Vec<[Dict; 3]> = Vec::new();
    let mut refs: IndexMap<String, (usize, Which)> = IndexMap::new();
    blastxml::parse(xml, |rec| {
        records.push([Dict::new(), Dict::new(), Dict::new()]);
        let ri = records.len() - 1;
        for al in &rec.alignments {
            let title = &al.title;
            let orf_info = &rec.query;
            let parts = py_split(orf_info, " | ");
            let field = |i: usize| -> Result<&str> {
                parts.get(i).copied().ok_or_else(|| anyhow!("IndexError: list index out of range"))
            };
            let after_colon = |s: &str| -> Result<String> {
                let p = py_split(s, ":");
                p.get(1).map(|x| py_strip(x).to_string()).ok_or_else(|| anyhow!("IndexError: list index out of range"))
            };
            let model_type_id = py_int_i64(&after_colon(field(1)?)?).ok_or_else(|| anyhow!("ValueError: int()"))?;
            let sp = title.find(' ').ok_or_else(|| anyhow!("ValueError: substring not found"))?;
            let hit_id = ascii_replace(&title[..sp]);
            let model_info = py_split(field(0)?, "_");
            let model_id = py_strip(model_info[0]).to_string();
            let seq_in_model = py_strip(model_info.get(1).ok_or_else(|| anyhow!("IndexError: list index out of range"))?).to_string();
            let pass_value = after_colon(field(2)?)?;
            if model_type_id != 40295 {
                continue;
            }
            let true_pass_evalue = py_float(&pass_value).ok_or_else(|| anyhow!("ValueError: float()"))?;
            let mut init = 0;
            let evalue_snp = after_colon(field(3)?)?;
            let mut snps: Vec<Snp> = Vec::new();
            for each in evalue_snp.split(',') {
                let chars: Vec<char> = each.chars().collect();
                if chars.is_empty() {
                    bail!("IndexError: string index out of range");
                }
                let p = py_slice(each, Some(1), Some(-1));
                snps.push(Snp {
                    original: chars[0].to_string(),
                    change: chars[chars.len() - 1].to_string(),
                    position: Val::Int(py_int_i64(&p).ok_or_else(|| anyhow!("ValueError: int()"))?),
                });
            }
            for hsp in &al.hsps {
                let real_query_len = ungapped_len(&hsp.query);
                let strand = if hsp.sbjct_end > hsp.sbjct_start { "+" } else { "-" };
                let qc: Vec<char> = hsp.query.chars().collect();
                let sc: Vec<char> = hsp.sbjct.chars().collect();
                for eachs in &snps {
                    let pos = eachs.position.as_i64().unwrap_or(0);
                    if !(hsp.query_start < pos && hsp.query_start + real_query_len > pos) {
                        continue;
                    }
                    let sbj = pos - hsp.query_start + find_num_dash(&qc, pos - hsp.query_start);
                    if idx(&sc, sbj)?.to_lowercase().to_string() != eachs.change.to_lowercase() {
                        continue;
                    }
                    let dd = pos - hsp.query_start - find_num_dash(&sc, pos - hsp.query_start);
                    let mut query_snps = Dict::new();
                    query_snps.insert("original".into(), Val::s(idx(&qc, dd)?.to_string()));
                    query_snps.insert("change".into(), Val::s(idx(&sc, dd)?.to_string()));
                    query_snps.insert("position".into(), Val::Int(dd + 1));
                    let ed = eachs.to_dict();
                    let [_, strict, loose] = &mut records[ri];
                    let r: Result<()> = (|| {
                        let m = item(card, &model_id)?;
                        let is_strict = hsp.bits >= true_pass_evalue;
                        let mut d = Dict::new();
                        d.insert("type_match".into(), Val::s(if is_strict { "Strict" } else { "Loose" }));
                        d.insert("ast_source".into(), Val::s(get_ast_source(m, &ed)?));
                        d.insert("CARD_short_name".into(), cs(m, "CARD_short_name")?);
                        d.insert("snp".into(), Val::Dict(ed.clone()));
                        d.insert("query_snp".into(), Val::Dict(query_snps.clone()));
                        d.insert("orf_strand".into(), Val::s(strand));
                        d.insert("orf_start".into(), Val::Int(hsp.sbjct_start));
                        d.insert("orf_end".into(), Val::Int(hsp.sbjct_end));
                        d.insert("_orf_strand".into(), extract_nth_bar(orf_info, 0));
                        d.insert("_orf_start".into(), extract_nth_bar(orf_info, 1));
                        d.insert("_orf_end".into(), extract_nth_bar(orf_info, 2));
                        d.insert("orf_from".into(), Val::s(&al.hit_def));
                        d.insert("strand".into(), Val::s(strand));
                        d.insert("hit_def".into(), Val::s(&al.hit_def));
                        d.insert("sbjct_start".into(), Val::Int(hsp.sbjct_start));
                        d.insert("sbjct_end".into(), Val::Int(hsp.sbjct_end));
                        d.insert("query_start".into(), Val::Int(hsp.query_start));
                        d.insert("query_end".into(), Val::Int(hsp.query_end));
                        d.insert("model_name".into(), cs(m, "model_name")?);
                        d.insert("model_type".into(), cs(m, "model_type")?);
                        d.insert("model_type_id".into(), Val::Int(model_type_id));
                        if is_strict {
                            d.insert("model_id".into(), Val::s(&model_id));
                            d.insert("pass_evalue".into(), Val::s("n/a"));
                            d.insert("pass_bitscore".into(), Val::s(&pass_value));
                        } else {
                            d.insert("pass_evalue".into(), Val::s("n/a"));
                            d.insert("pass_bitscore".into(), Val::s(&pass_value));
                            d.insert("model_id".into(), Val::s(&model_id));
                        }
                        d.insert("ARO_accession".into(), cs(m, "ARO_accession")?);
                        d.insert("ARO_name".into(), cs(m, "ARO_name")?);
                        d.insert("ARO_category".into(), cs(m, "ARO_category")?);
                        d.insert("evalue".into(), Val::Float(hsp.expect));
                        if is_strict {
                            d.insert("max_identities".into(), Val::Int(hsp.identities));
                            d.insert("bit_score".into(), Val::Float(hsp.bits));
                        } else {
                            d.insert("bit_score".into(), Val::Float(hsp.bits));
                            d.insert("max_identities".into(), Val::Int(hsp.identities));
                        }
                        let s = path(m, &["model_sequences", "sequence", &seq_in_model])?;
                        d.insert("cvterm_id".into(), path(s, &["NCBI_taxonomy", "NCBI_taxonomy_cvterm_id"])?.clone());
                        d.insert("query".into(), Val::s(&hsp.query));
                        d.insert("match".into(), Val::s(&hsp.mtch));
                        if is_strict {
                            d.insert("sbjct".into(), Val::s(&hsp.sbjct));
                            d.insert("sequence_from_db".into(), Val::s(""));
                        } else {
                            d.insert("sequence_from_db".into(), Val::s(""));
                            d.insert("sbjct".into(), Val::s(&hsp.sbjct));
                        }
                        d.insert("orf_dna_sequence".into(), Val::s(&hsp.sbjct));
                        d.insert("orf_prot_sequence".into(), Val::s(""));
                        d.insert("hit_start".into(), Val::Int((hsp.sbjct_start - 1) * 3));
                        d.insert("hit_end".into(), Val::Int(hsp.sbjct_end * 3));
                        d.insert("sequence_from_broadstreet".into(), path(s, &["protein_sequence", "sequence"])?.clone());
                        d.insert("dna_sequence_from_broadstreet".into(), path(s, &["dna_sequence", "sequence"])?.clone());
                        let dna_d = item(s, "dna_sequence")?.as_dict().ok_or_else(|| anyhow!("AttributeError: keys"))?;
                        d.insert("partial".into(), dna_d.get("partial").cloned().unwrap_or_else(|| Val::s("0")));
                        perc_identity(&mut d)?;
                        let key = format!("{hit_id}|hsp_num:{init}");
                        if is_strict {
                            strict.insert(key, Val::Dict(d));
                        } else {
                            loose.insert(key, Val::Dict(d));
                        }
                        init += 1;
                        Ok(())
                    })();
                    swallow(card, &model_id, r)?;
                    let [perfect, strict, loose] = &mut records[ri];
                    let key = format!("{} | QUERY: {}", rec.query, al.hit_def);
                    if let Some(w) = results_select(perfect, strict, loose, &nc) {
                        refs.insert(key, (ri, w));
                    }
                }
            }
        }
        Ok(())
    })?;
    let mut out = Results::new();
    for (k, (ri, w)) in refs {
        let d = match w {
            Which::Perfect => &records[ri][0],
            Which::Strict => &records[ri][1],
            Which::Loose => &records[ri][2],
        };
        out.insert(k, d.clone());
    }
    Ok(out)
}

/// Convert a results map into a Python-like dict value.
pub fn results_to_val(r: Results) -> Val {
    Val::Dict(r.into_iter().map(|(k, v)| (k, Val::Dict(v))).collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bars_and_hashes() {
        let t = "gnl|BL_ORD_ID|0 1234_567 | model_type_id: 40292 | pass_bitscore: 500 | NDM-1";
        assert_eq!(extract_nth_bar(t, 0), Val::Int(40292));
        assert_eq!(extract_nth_bar(t, 1), Val::Int(500));
        assert_eq!(extract_nth_bar(t, 2), Val::s("NDM-1"));
        assert_eq!(extract_nth_bar("contig_1 # 3 # 300", 0), Val::s(""));
        let q = "contig_1_2 # 3 # 300 # -1 # ID=1_2;partial=00";
        assert_eq!(extract_nth_hash(q, 1).unwrap(), Val::Int(3));
        assert_eq!(extract_nth_hash(q, 3).unwrap(), Val::s("-"));
        assert_eq!(extract_nth_hash(q, 0).unwrap(), Val::s("contig_1_2 "));
        assert_eq!(extract_nth_hash("abc", 1).unwrap(), Val::Int(0));
        assert_eq!(extract_nth_hash("a#b", 5).unwrap(), Val::s(""));
    }

    #[test]
    fn dashes() {
        let s: Vec<char> = "AB--CD".chars().collect();
        assert_eq!(find_num_dash(&s, 3), 2);
        assert_eq!(find_num_dash(&s, 2), 0);
        let s: Vec<char> = "-A-".chars().collect();
        assert_eq!(find_num_dash(&s, 0), 1);
    }
}
