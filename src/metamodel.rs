//! CARD meta-models: gene cluster (40298) and efflux pump system (41112).
//!
//! A meta-model names the component models of a complex and is "complete" when every component
//! has been detected. Python RGI 6.0.8 does not implement either type, so nothing here needs to
//! match it; the ordinary report files are untouched unless `--include_meta_models` is given.
//!
//! Completeness counts only components that card.json can resolve to a detection model. Several
//! curated meta-models list components that have no model (for example AcrAB-TolC lists model
//! 2776), and requiring those would make the meta-model unreportable; the number skipped is
//! reported alongside each call. Gene order is computed and reported but never required: it is
//! unknowable for protein input and for components that land on different contigs.

use crate::py::{item, py_isdigit, Dict, Val};
use crate::pycsv::{Cell, CsvWriter};
use crate::pyjson;
use anyhow::{anyhow, Result};
use indexmap::{IndexMap, IndexSet};
use std::io::BufWriter;
use std::path::{Path, PathBuf};

pub const GENE_CLUSTER: &str = "40298";
pub const EFFLUX_PUMP_SYSTEM: &str = "41112";

/// The sidecar `rgi main` writes and `tab` reads to add the meta-model column.
pub fn sidecar_for(output_json: &Path) -> PathBuf {
    let name = output_json.file_name().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default();
    output_json.with_file_name(format!("{}.metamodel.json", crate::tsv::splitext(&name).0))
}

/// One component of a meta-model, as card.json spells it.
#[derive(Clone, Debug)]
struct Component {
    /// `C`, `R` or `A` for a gene cluster (core, regulatory, accessory); None for efflux pumps
    role: Option<char>,
    /// the detection model, when card.json has one
    model_id: Option<String>,
    aro_name: Option<String>,
    aro_accession: Option<String>,
    /// how card.json names it, kept for the report when it cannot be resolved
    spec: String,
}

impl Component {
    fn label(&self) -> String {
        match (&self.aro_name, &self.aro_accession) {
            (Some(n), Some(a)) => format!("{n} (ARO:{a})"),
            _ => format!("unresolved:{}", self.spec),
        }
    }
}

#[derive(Clone, Debug)]
struct MetaModel {
    model_id: String,
    model_type: String,
    model_type_id: String,
    aro_name: String,
    aro_accession: String,
    components: Vec<Component>,
}

impl MetaModel {
    fn identifier(&self) -> String {
        format!("{} (ARO:{})", self.aro_name, self.aro_accession)
    }
}

/// What a meta-model's components looked like in one annotation.
struct Call {
    meta: MetaModel,
    detected: Vec<Component>,
    missing: Vec<Component>,
    unresolvable: usize,
    complete: bool,
    /// Some(true/false) when order could be checked, None when it could not
    order_match: Option<bool>,
    contigs: Vec<String>,
}

/// Index of card.json needed to resolve components.
struct Card<'a> {
    json: &'a Val,
    /// ARO_id (cvterm) -> model_id, first model wins
    by_aro_id: IndexMap<String, String>,
}

impl<'a> Card<'a> {
    fn new(json: &'a Val) -> Result<Self> {
        let d = json.as_dict().ok_or_else(|| anyhow!("card.json is not an object"))?;
        let mut by_aro_id = IndexMap::new();
        for (key, m) in d {
            if !py_isdigit(key) {
                continue;
            }
            if let Some(aro) = m.get("ARO_id").map(|v| v.py_str()) {
                by_aro_id.entry(aro).or_insert_with(|| key.clone());
            }
        }
        Ok(Card { json, by_aro_id })
    }

    fn model(&self, model_id: &str) -> Option<&'a Val> {
        self.json.get(model_id).filter(|m| m.get("ARO_name").is_some())
    }

    fn component(&self, spec: &str, role: Option<char>, by_aro_id: bool) -> Component {
        let key = spec.to_string();
        let model_id = if by_aro_id { self.by_aro_id.get(&key).cloned() } else { Some(key.clone()) };
        let model = model_id.as_deref().and_then(|id| self.model(id));
        Component {
            role,
            model_id: model.and(model_id),
            aro_name: model.and_then(|m| m.get("ARO_name")).map(|v| v.py_str()),
            aro_accession: model.and_then(|m| m.get("ARO_accession")).map(|v| v.py_str()),
            spec: spec.to_string(),
        }
    }
}

/// The single `param_value` string of a model parameter, found by parameter type.
fn param_value(model: &Val, param_type: &str) -> Option<String> {
    let params = model.get("model_param")?.as_dict()?;
    for p in params.values() {
        // a parameter that is not a dict, or not this type, must not stop the search: card.json
        // keeps unrelated entries (such as "snp") alongside the one we want
        let Some(d) = p.as_dict() else { continue };
        if d.get("param_type").and_then(|v| v.as_str()) != Some(param_type) {
            continue;
        }
        let Some(values) = d.get("param_value").and_then(|v| v.as_dict()) else { continue };
        if let Some(v) = values.values().next() {
            return Some(v.py_str());
        }
    }
    None
}

/// Every gene cluster and efflux pump system meta-model in card.json, in card.json order.
fn meta_models(card: &Card) -> Result<Vec<MetaModel>> {
    let d = card.json.as_dict().ok_or_else(|| anyhow!("card.json is not an object"))?;
    let mut out = Vec::new();
    for (key, m) in d {
        if !py_isdigit(key) {
            continue;
        }
        let type_id = m.get("model_type_id").map(|v| v.py_str()).unwrap_or_default();
        // gene clusters list "role:ARO_id"; efflux pump systems list model ids
        let (param, by_aro_id) = match type_id.as_str() {
            GENE_CLUSTER => ("gene order", true),
            EFFLUX_PUMP_SYSTEM => ("efflux pump components", false),
            _ => continue,
        };
        let Some(spec) = param_value(m, param) else {
            crate::warning!("Meta-model {} ({}) has no '{}' parameter; skipping.", key, type_id, param);
            continue;
        };
        let components = spec
            .split(',')
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(|part| match part.split_once(':') {
                Some((role, id)) if by_aro_id => card.component(id, role.chars().next(), true),
                _ => card.component(part.trim_start_matches(':'), None, by_aro_id),
            })
            .collect();
        out.push(MetaModel {
            model_id: key.clone(),
            model_type: m.get("model_type").map(|v| v.py_str()).unwrap_or_default(),
            model_type_id: type_id,
            aro_name: m.get("ARO_name").map(|v| v.py_str()).unwrap_or_default(),
            aro_accession: m.get("ARO_accession").map(|v| v.py_str()).unwrap_or_default(),
            components,
        });
    }
    Ok(out)
}

/// Where a detected component sits, for the gene-order check.
#[derive(Clone)]
struct Placement {
    contig: String,
    start: i64,
}

/// Perfect/Strict hits of an annotation: model_id -> placements, in report order.
fn detected_models(results: &Val) -> Result<IndexMap<String, Vec<Placement>>> {
    let d = results.as_dict().ok_or_else(|| anyhow!("result json is not an object"))?;
    let mut out: IndexMap<String, Vec<Placement>> = IndexMap::new();
    for (orf, hits) in d {
        if orf.starts_with('_') {
            continue;
        }
        let Some(hits) = hits.as_dict() else { continue };
        for hit in hits.values() {
            let Some(h) = hit.as_dict() else { continue };
            match h.get("type_match").and_then(|v| v.as_str()) {
                Some("Perfect") | Some("Strict") => {}
                _ => continue,
            }
            let Some(model_id) = h.get("model_id").map(|v| v.py_str()) else { continue };
            let contig = h.get("orf_from").map(|v| v.py_str()).unwrap_or_default();
            let start = h.get("orf_start").and_then(parse_coord).unwrap_or(0);
            out.entry(model_id).or_default().push(Placement { contig, start });
        }
    }
    Ok(out)
}

fn parse_coord(v: &Val) -> Option<i64> {
    match v {
        Val::Int(i) => Some(*i),
        other => crate::py::py_int_i64(&other.py_str()),
    }
}

/// Whether the components appear in the curated order along one contig, in either direction.
/// None when fewer than two components have coordinates, or they are not all on one contig.
fn order_match(order: &[Option<Placement>]) -> Option<bool> {
    let placed: Vec<&Placement> = order.iter().flatten().collect();
    if placed.len() < 2 {
        return None;
    }
    let contig = &placed[0].contig;
    if contig.is_empty() || placed.iter().any(|p| &p.contig != contig) {
        return None;
    }
    let starts: Vec<i64> = placed.iter().map(|p| p.start).collect();
    let ascending = starts.windows(2).all(|w| w[0] <= w[1]);
    let descending = starts.windows(2).all(|w| w[0] >= w[1]);
    Some(ascending || descending)
}

fn call(meta: &MetaModel, detected: &IndexMap<String, Vec<Placement>>) -> Call {
    let (mut found, mut missing) = (Vec::new(), Vec::new());
    let mut unresolvable = 0usize;
    let mut placements = Vec::new();
    let mut contigs = IndexSet::new();
    for c in &meta.components {
        let Some(id) = c.model_id.clone() else {
            unresolvable += 1;
            continue;
        };
        match detected.get(&id) {
            Some(places) => {
                found.push(c.clone());
                for p in places {
                    if !p.contig.is_empty() {
                        contigs.insert(p.contig.clone());
                    }
                }
                placements.push(places.first().cloned());
            }
            None => {
                missing.push(c.clone());
                placements.push(None);
            }
        }
    }
    let resolvable = meta.components.len() - unresolvable;
    Call {
        meta: meta.clone(),
        complete: resolvable > 0 && missing.is_empty(),
        detected: found,
        missing,
        unresolvable,
        order_match: if meta.model_type_id == GENE_CLUSTER { order_match(&placements) } else { None },
        contigs: contigs.into_iter().collect(),
    }
}

const HEADER: [&str; 12] = [
    "Meta_Model",
    "Meta_Model_ARO",
    "Model_Type",
    "Model_ID",
    "Complete",
    "Components_Detected",
    "Components_Required",
    "Components_Unresolvable",
    "Gene_Order",
    "Contigs",
    "Detected_Components",
    "Missing_Components",
];

fn join(items: &[Component]) -> String {
    items.iter().map(|c| c.label()).collect::<Vec<_>>().join("; ")
}

fn roles(items: &[Component]) -> String {
    items
        .iter()
        .filter_map(|c| c.role.map(|r| format!("{}:{}", r, c.aro_name.clone().unwrap_or_else(|| c.spec.clone()))))
        .collect::<Vec<_>>()
        .join("; ")
}

/// Annotate `{output}.json` with its meta-models: writes `{output}.metamodel.txt` and the
/// `{output}.metamodel.json` sidecar that the TSV writer reads. Returns the number complete.
pub fn run(output_json: &Path, card: &Val) -> Result<usize> {
    let results = pyjson::load_file(output_json)?;
    let card = Card::new(card)?;
    let metas = meta_models(&card)?;
    let detected = detected_models(&results)?;
    let calls: Vec<Call> = metas.iter().map(|m| call(m, &detected)).collect();

    let name = output_json.file_name().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default();
    let stem = crate::tsv::splitext(&name).0;
    let txt = output_json.with_file_name(format!("{stem}.metamodel.txt"));
    let mut w = CsvWriter::new(BufWriter::new(std::fs::File::create(&txt)?), '\t');
    w.writerow(HEADER.iter().map(|h| Cell::from(*h)).collect())?;

    // model_id -> identifiers of the complete meta-models it belongs to, for the report column
    let mut column: IndexMap<String, Vec<String>> = IndexMap::new();
    let mut records = Vec::new();
    let mut complete_count = 0usize;
    for c in &calls {
        let required = c.meta.components.len() - c.unresolvable;
        if c.complete {
            complete_count += 1;
            for comp in &c.detected {
                if let Some(id) = &comp.model_id {
                    column.entry(id.clone()).or_default().push(c.meta.identifier());
                }
            }
        }
        let order = match c.order_match {
            Some(true) => "Correct",
            Some(false) => "Incorrect",
            None => "n/a",
        };
        w.writerow(vec![
            Cell::from(c.meta.aro_name.as_str()),
            Cell::from(c.meta.aro_accession.as_str()),
            Cell::from(c.meta.model_type.as_str()),
            Cell::from(c.meta.model_id.as_str()),
            Cell::from(if c.complete { "Complete" } else { "Incomplete" }),
            Cell::from(c.detected.len() as i64),
            Cell::from(required as i64),
            Cell::from(c.unresolvable as i64),
            Cell::from(order),
            Cell::from(c.contigs.join("; ").as_str()),
            Cell::from(join(&c.detected).as_str()),
            Cell::from(join(&c.missing).as_str()),
        ])?;

        let mut rec = Dict::new();
        rec.insert("meta_model".into(), Val::s(&c.meta.aro_name));
        rec.insert("ARO_accession".into(), Val::s(&c.meta.aro_accession));
        rec.insert("model_id".into(), Val::s(&c.meta.model_id));
        rec.insert("model_type".into(), Val::s(&c.meta.model_type));
        rec.insert("model_type_id".into(), Val::s(&c.meta.model_type_id));
        rec.insert("complete".into(), Val::Bool(c.complete));
        rec.insert("components_detected".into(), Val::Int(c.detected.len() as i64));
        rec.insert("components_required".into(), Val::Int(required as i64));
        rec.insert("components_unresolvable".into(), Val::Int(c.unresolvable as i64));
        rec.insert("gene_order".into(), Val::s(order));
        rec.insert("gene_order_curated".into(), Val::s(roles(&c.meta.components)));
        rec.insert("contigs".into(), Val::List(c.contigs.iter().map(Val::s).collect()));
        rec.insert("detected_components".into(), Val::List(c.detected.iter().map(|x| Val::s(x.label())).collect()));
        rec.insert("missing_components".into(), Val::List(c.missing.iter().map(|x| Val::s(x.label())).collect()));
        records.push(Val::Dict(rec));
    }

    let mut col = Dict::new();
    for (model_id, ids) in &column {
        col.insert(model_id.clone(), Val::s(ids.join("; ")));
    }
    let mut top = Dict::new();
    top.insert("meta_models".into(), Val::List(records));
    top.insert("column_by_model_id".into(), Val::Dict(col));
    pyjson::dump_file_dict(&sidecar_for(output_json), &top)?;
    crate::info!("meta-models: {} of {} complete -> {}", complete_count, calls.len(), txt.display());
    Ok(complete_count)
}

/// `model_id -> column text` from a sidecar, for the extra report column. Absent file: None.
pub fn column_from_sidecar(output_json: &Path) -> Option<IndexMap<String, String>> {
    let p = sidecar_for(output_json);
    if !p.is_file() {
        return None;
    }
    let v = pyjson::load_file(&p).ok()?;
    let d = item(&v, "column_by_model_id").ok()?.as_dict()?;
    Some(d.iter().map(|(k, v)| (k.clone(), v.py_str())).collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn d(pairs: &[(&str, Val)]) -> Val {
        Val::Dict(pairs.iter().map(|(k, v)| (k.to_string(), v.clone())).collect())
    }

    /// A detection model as card.json spells it.
    fn model(aro_id: &str, name: &str, accession: &str, type_id: &str) -> Val {
        d(&[
            ("ARO_id", Val::s(aro_id)),
            ("ARO_name", Val::s(name)),
            ("ARO_accession", Val::s(accession)),
            ("model_type_id", Val::s(type_id)),
        ])
    }

    /// A meta-model with one parameter of `param_type` holding `spec`.
    fn meta(type_id: &str, name: &str, accession: &str, param_type: &str, spec: &str) -> Val {
        d(&[
            ("ARO_name", Val::s(name)),
            ("ARO_accession", Val::s(accession)),
            ("model_type", Val::s("meta-model")),
            ("model_type_id", Val::s(type_id)),
            (
                "model_param",
                d(&[
                    // an unrelated parameter that must not stop the search
                    ("snp", d(&[("Curated-R", d(&[("1", Val::s("A1B"))]))])),
                    (
                        "p",
                        d(&[
                            ("param_type", Val::s(param_type)),
                            ("param_value", d(&[("1", Val::s(spec))])),
                        ]),
                    ),
                ]),
            ),
        ])
    }

    fn hit(model_id: &str, type_match: &str, contig: &str, start: i64) -> Val {
        d(&[
            ("model_id", Val::s(model_id)),
            ("type_match", Val::s(type_match)),
            ("orf_from", Val::s(contig)),
            ("orf_start", Val::Int(start)),
        ])
    }

    /// card.json holding two homolog models (100, 200) plus whatever is passed.
    fn card_with(extra: &[(&str, Val)]) -> Val {
        let mut pairs: Vec<(&str, Val)> = vec![
            ("_version", Val::s("4.0.2")),
            ("100", model("9100", "compA", "3000001", "40292")),
            ("200", model("9200", "compB", "3000002", "40292")),
            ("150", model("9150", "compC", "3000003", "40292")),
        ];
        pairs.extend(extra.iter().cloned());
        d(&pairs)
    }

    fn p(contig: &str, start: i64) -> Option<Placement> {
        Some(Placement { contig: contig.into(), start })
    }

    // ------------------------------------------------------------------ gene order

    #[test]
    fn order_needs_one_contig_and_two_points() {
        assert_eq!(order_match(&[p("c", 1), p("c", 5), p("c", 9)]), Some(true));
        assert_eq!(order_match(&[p("c", 9), p("c", 5), p("c", 1)]), Some(true)); // reverse strand
        assert_eq!(order_match(&[p("c", 1), p("c", 9), p("c", 5)]), Some(false));
        assert_eq!(order_match(&[p("c", 1), p("d", 5)]), None); // different contigs
        assert_eq!(order_match(&[p("c", 1), None, p("c", 5)]), Some(true)); // gaps ignored
        assert_eq!(order_match(&[p("c", 1)]), None); // one point says nothing
        assert_eq!(order_match(&[]), None);
        assert_eq!(order_match(&[None, None]), None);
        assert_eq!(order_match(&[p("", 1), p("", 5)]), None); // protein input: no contig
        assert_eq!(order_match(&[p("c", 5), p("c", 5)]), Some(true)); // equal starts: collinear
    }

    // ------------------------------------------------------------- parameter lookup

    #[test]
    fn param_value_skips_unrelated_and_malformed_entries() {
        let m = meta(EFFLUX_PUMP_SYSTEM, "x", "1", "efflux pump components", "100,200");
        assert_eq!(param_value(&m, "efflux pump components").as_deref(), Some("100,200"));
        assert_eq!(param_value(&m, "gene order"), None);
        // a non-dict parameter must not hide a later valid one
        let m = d(&[(
            "model_param",
            d(&[
                ("junk", Val::s("not a dict")),
                ("p", d(&[("param_type", Val::s("gene order")), ("param_value", d(&[("1", Val::s("C:9100"))]))])),
            ]),
        )]);
        assert_eq!(param_value(&m, "gene order").as_deref(), Some("C:9100"));
        // a parameter of the right type but with no usable value falls through
        let m = d(&[(
            "model_param",
            d(&[("p", d(&[("param_type", Val::s("gene order")), ("param_value", Val::s("scalar"))]))]),
        )]);
        assert_eq!(param_value(&m, "gene order"), None);
        assert_eq!(param_value(&d(&[]), "gene order"), None);
    }

    // ------------------------------------------------------- component resolution

    #[test]
    fn efflux_components_resolve_by_model_id() {
        let card = card_with(&[("300", meta(EFFLUX_PUMP_SYSTEM, "pump", "3009999", "efflux pump components", "100,999,200"))]);
        let c = Card::new(&card).unwrap();
        let ms = meta_models(&c).unwrap();
        assert_eq!(ms.len(), 1);
        let comps = &ms[0].components;
        assert_eq!(comps.len(), 3);
        assert_eq!(comps[0].model_id.as_deref(), Some("100"));
        assert_eq!(comps[0].label(), "compA (ARO:3000001)");
        assert_eq!(comps[1].model_id, None, "model 999 is not in card.json");
        assert_eq!(comps[1].label(), "unresolved:999");
        assert_eq!(comps[2].model_id.as_deref(), Some("200"));
        assert!(comps.iter().all(|c| c.role.is_none()));
    }

    #[test]
    fn cluster_components_resolve_by_aro_id_and_keep_roles() {
        let card = card_with(&[("300", meta(GENE_CLUSTER, "clust", "3008888", "gene order", "C:9100,R:9200,A:9999"))]);
        let c = Card::new(&card).unwrap();
        let ms = meta_models(&c).unwrap();
        let comps = &ms[0].components;
        assert_eq!(comps.iter().map(|c| c.role).collect::<Vec<_>>(), vec![Some('C'), Some('R'), Some('A')]);
        assert_eq!(comps[0].model_id.as_deref(), Some("100"), "ARO 9100 -> model 100");
        assert_eq!(comps[1].model_id.as_deref(), Some("200"));
        assert_eq!(comps[2].model_id, None, "ARO 9999 has no model");
    }

    #[test]
    fn component_specs_tolerate_whitespace_and_empty_fields() {
        let card = card_with(&[("300", meta(EFFLUX_PUMP_SYSTEM, "pump", "1", "efflux pump components", " 100 ,, 200,"))]);
        let c = Card::new(&card).unwrap();
        let comps = &meta_models(&c).unwrap()[0].components;
        assert_eq!(comps.len(), 2, "empty fields dropped");
        assert_eq!(comps[0].model_id.as_deref(), Some("100"));
        assert_eq!(comps[1].model_id.as_deref(), Some("200"));
    }

    #[test]
    fn non_meta_models_and_missing_parameters_are_skipped() {
        let card = card_with(&[
            ("300", meta("40292", "homolog", "1", "efflux pump components", "100")),
            ("301", d(&[("model_type_id", Val::s(GENE_CLUSTER)), ("ARO_name", Val::s("no param"))])),
            ("302", meta(GENE_CLUSTER, "wrong param", "2", "efflux pump components", "100")),
        ]);
        let c = Card::new(&card).unwrap();
        assert!(meta_models(&c).unwrap().is_empty(), "none of these should yield a meta-model");
    }

    #[test]
    fn duplicate_aro_ids_resolve_to_the_first_model() {
        let card = d(&[
            ("100", model("9100", "first", "3000001", "40292")),
            ("200", model("9100", "second", "3000002", "40292")),
            ("300", meta(GENE_CLUSTER, "clust", "1", "gene order", "C:9100")),
        ]);
        let c = Card::new(&card).unwrap();
        let comps = &meta_models(&c).unwrap()[0].components;
        assert_eq!(comps[0].model_id.as_deref(), Some("100"));
    }

    // --------------------------------------------------------------- detection

    #[test]
    fn only_perfect_and_strict_hits_count() {
        let results = d(&[
            ("_metadata", d(&[("x", Val::s("y"))])),
            ("orf1", d(&[("h1", hit("100", "Perfect", "c1", 10))])),
            ("orf2", d(&[("h2", hit("200", "Loose", "c1", 20))])),
            ("orf3", d(&[("h3", hit("300", "Strict", "c1", 30))])),
        ]);
        let got = detected_models(&results).unwrap();
        assert!(got.contains_key("100") && got.contains_key("300"));
        assert!(!got.contains_key("200"), "Loose hits are not components");
        assert_eq!(got["100"][0].start, 10);
        assert_eq!(got["100"][0].contig, "c1");
    }

    #[test]
    fn detection_tolerates_odd_shapes() {
        let results = d(&[
            ("orf1", Val::s("not a dict")),
            ("orf2", d(&[("h", Val::s("not a dict"))])),
            ("orf3", d(&[("h", d(&[("type_match", Val::s("Perfect"))]))])), // no model_id
            ("orf4", d(&[("h", d(&[("model_id", Val::s("100")), ("type_match", Val::s("Perfect"))]))])),
        ]);
        let got = detected_models(&results).unwrap();
        assert_eq!(got.len(), 1);
        assert_eq!(got["100"][0].start, 0, "absent coordinates default to 0");
        assert_eq!(got["100"][0].contig, "");
        assert!(detected_models(&Val::s("nonsense")).is_err());
    }

    #[test]
    fn coordinates_parse_from_ints_and_strings() {
        assert_eq!(parse_coord(&Val::Int(42)), Some(42));
        assert_eq!(parse_coord(&Val::s("42")), Some(42));
        assert_eq!(parse_coord(&Val::s("")), None);
        assert_eq!(parse_coord(&Val::s("1.5")), None);
    }

    // -------------------------------------------------------------- completeness

    fn one_call(spec: &str, type_id: &str, detected_ids: &[&str]) -> Call {
        let placed: Vec<(&str, i64)> =
            detected_ids.iter().enumerate().map(|(i, id)| (*id, (i as i64 + 1) * 100)).collect();
        call_placed(spec, type_id, &placed)
    }

    /// Like `one_call` but with each detected component's start given explicitly.
    fn call_placed(spec: &str, type_id: &str, placed: &[(&str, i64)]) -> Call {
        let param = if type_id == GENE_CLUSTER { "gene order" } else { "efflux pump components" };
        let card = card_with(&[("300", meta(type_id, "m", "3000999", param, spec))]);
        let c = Card::new(&card).unwrap();
        let ms = meta_models(&c).unwrap();
        let detected: IndexMap<String, Vec<Placement>> = placed
            .iter()
            .map(|(id, start)| (id.to_string(), vec![Placement { contig: "c1".into(), start: *start }]))
            .collect();
        call(&ms[0], &detected)
    }

    #[test]
    fn complete_only_when_every_resolvable_component_is_detected() {
        let c = one_call("100,200", EFFLUX_PUMP_SYSTEM, &["100", "200"]);
        assert!(c.complete);
        assert_eq!((c.detected.len(), c.missing.len(), c.unresolvable), (2, 0, 0));

        let c = one_call("100,200", EFFLUX_PUMP_SYSTEM, &["100"]);
        assert!(!c.complete);
        assert_eq!((c.detected.len(), c.missing.len()), (1, 1));

        let c = one_call("100,200", EFFLUX_PUMP_SYSTEM, &[]);
        assert!(!c.complete);
    }

    #[test]
    fn unresolvable_components_are_excluded_not_counted_missing() {
        let c = one_call("100,999,200", EFFLUX_PUMP_SYSTEM, &["100", "200"]);
        assert!(c.complete, "the component with no model must not block completeness");
        assert_eq!(c.unresolvable, 1);
        assert_eq!(c.missing.len(), 0);
        assert_eq!(c.detected.len(), 2);
    }

    #[test]
    fn a_wholly_unresolvable_meta_model_is_never_complete() {
        let c = one_call("998,999", EFFLUX_PUMP_SYSTEM, &["100", "200"]);
        assert!(!c.complete);
        assert_eq!((c.detected.len(), c.unresolvable), (0, 2));
    }

    #[test]
    fn the_report_invariant_holds() {
        // detected + missing == required, and required + unresolvable == all components
        for (spec, ids) in [
            ("100,200", &["100", "200"][..]),
            ("100,200", &["100"][..]),
            ("100,999,200", &["200"][..]),
            ("998,999", &[][..]),
        ] {
            let c = one_call(spec, EFFLUX_PUMP_SYSTEM, ids);
            let required = c.meta.components.len() - c.unresolvable;
            assert_eq!(c.detected.len() + c.missing.len(), required, "spec {spec:?}");
            assert_eq!(c.complete, required > 0 && c.missing.is_empty(), "spec {spec:?}");
        }
    }

    #[test]
    fn gene_order_is_computed_only_for_clusters() {
        let c = one_call("C:9100,R:9200", GENE_CLUSTER, &["100", "200"]);
        assert_eq!(c.order_match, Some(true));
        assert_eq!(c.contigs, vec!["c1".to_string()]);
        // efflux pump systems have no curated order at all
        let c = one_call("100,200", EFFLUX_PUMP_SYSTEM, &["100", "200"]);
        assert_eq!(c.order_match, None);
    }

    #[test]
    fn two_components_cannot_be_out_of_order() {
        // reading a two-gene cluster backwards is the same operon on the other strand, so both
        // layouts are collinear; telling a wrong order apart needs a third gene
        let fwd = call_placed("C:9100,R:9200", GENE_CLUSTER, &[("100", 100), ("200", 900)]);
        let rev = call_placed("C:9100,R:9200", GENE_CLUSTER, &[("100", 900), ("200", 100)]);
        assert_eq!((fwd.order_match, rev.order_match), (Some(true), Some(true)));
    }

    #[test]
    fn three_components_detect_a_wrong_order() {
        let spec = "C:9100,R:9200,A:9150";
        let ordered = call_placed(spec, GENE_CLUSTER, &[("100", 100), ("200", 500), ("150", 900)]);
        assert_eq!(ordered.order_match, Some(true));
        let reversed = call_placed(spec, GENE_CLUSTER, &[("100", 900), ("200", 500), ("150", 100)]);
        assert_eq!(reversed.order_match, Some(true), "reverse strand");
        let shuffled = call_placed(spec, GENE_CLUSTER, &[("100", 100), ("200", 900), ("150", 500)]);
        assert_eq!(shuffled.order_match, Some(false));
        assert!(shuffled.complete, "order never affects completeness");
    }

    #[test]
    fn components_on_separate_contigs_give_no_order_verdict() {
        let card = card_with(&[("300", meta(GENE_CLUSTER, "m", "1", "gene order", "C:9100,R:9200,A:9150"))]);
        let c = Card::new(&card).unwrap();
        let ms = meta_models(&c).unwrap();
        let detected: IndexMap<String, Vec<Placement>> = [
            ("100", "c1", 100),
            ("200", "c2", 200),
            ("150", "c1", 300),
        ]
        .iter()
        .map(|(id, contig, start)| {
            (id.to_string(), vec![Placement { contig: (*contig).into(), start: *start }])
        })
        .collect();
        let got = call(&ms[0], &detected);
        assert_eq!(got.order_match, None, "split across contigs: unknowable");
        assert!(got.complete, "but still complete");
        assert_eq!(got.contigs, vec!["c1".to_string(), "c2".to_string()]);
    }

    // ------------------------------------------------------------------- paths

    #[test]
    fn sidecar_path_follows_the_report() {
        assert_eq!(sidecar_for(Path::new("/x/out.json")), PathBuf::from("/x/out.metamodel.json"));
        assert_eq!(sidecar_for(Path::new("/x/sample.1.json")), PathBuf::from("/x/sample.1.metamodel.json"));
        assert_eq!(sidecar_for(Path::new("out.json")), PathBuf::from("out.metamodel.json"));
    }

    #[test]
    fn component_labels_name_the_aro_or_say_unresolved() {
        let card = card_with(&[("300", meta(EFFLUX_PUMP_SYSTEM, "p", "1", "efflux pump components", "100,999"))]);
        let c = Card::new(&card).unwrap();
        let comps = &meta_models(&c).unwrap()[0].components;
        assert_eq!(join(comps), "compA (ARO:3000001); unresolved:999");
        let card = card_with(&[("300", meta(GENE_CLUSTER, "p", "1", "gene order", "C:9100,A:9999"))]);
        let c = Card::new(&card).unwrap();
        let comps = &meta_models(&c).unwrap()[0].components;
        assert_eq!(roles(comps), "C:compA; A:9999");
    }

    // ------------------------------------------------------- end to end, on disk

    #[test]
    fn run_writes_report_sidecar_and_column_data() {
        let dir = std::env::temp_dir().join(format!("rrgi-meta-test-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let json = dir.join("out.json");
        let results = d(&[
            ("orf1", d(&[("h", hit("100", "Perfect", "c1", 100))])),
            ("orf2", d(&[("h", hit("200", "Strict", "c1", 900))])),
        ]);
        std::fs::write(&json, pyjson::dumps(&results)).unwrap();
        let card = card_with(&[
            ("300", meta(EFFLUX_PUMP_SYSTEM, "pump", "3000777", "efflux pump components", "100,200")),
            ("301", meta(EFFLUX_PUMP_SYSTEM, "halfpump", "3000778", "efflux pump components", "100,999999")),
            ("302", meta(GENE_CLUSTER, "clust", "3000779", "gene order", "C:9100,R:9200")),
        ]);

        let complete = run(&json, &card).unwrap();
        assert_eq!(complete, 3, "pump, clust and halfpump (whose missing part is unresolvable)");

        let txt = std::fs::read_to_string(dir.join("out.metamodel.txt")).unwrap();
        assert!(txt.starts_with("Meta_Model\tMeta_Model_ARO\t"), "header first");
        assert!(txt.ends_with("\r\n"), "csv line endings");
        assert_eq!(txt.lines().count(), 4, "header plus three meta-models");
        assert!(txt.contains("pump\t3000777\tmeta-model\t300\tComplete\t2\t2\t0\tn/a"));
        assert!(txt.contains("clust\t3000779\tmeta-model\t302\tComplete\t2\t2\t0\tCorrect"));
        assert!(txt.contains("halfpump\t3000778\tmeta-model\t301\tComplete\t1\t1\t1\tn/a"));

        let column = column_from_sidecar(&json).unwrap();
        assert_eq!(column["100"], "pump (ARO:3000777); halfpump (ARO:3000778); clust (ARO:3000779)");
        assert_eq!(column["200"], "pump (ARO:3000777); clust (ARO:3000779)");

        // an annotation with no hits: every meta-model incomplete, nothing in the column
        std::fs::write(&json, "{}").unwrap();
        assert_eq!(run(&json, &card).unwrap(), 0);
        assert!(column_from_sidecar(&json).unwrap().is_empty());

        // card.json with no meta-models: the report is just a header, the column empty
        assert_eq!(run(&json, &card_with(&[])).unwrap(), 0);
        let txt = std::fs::read_to_string(dir.join("out.metamodel.txt")).unwrap();
        assert_eq!(txt.lines().count(), 1);

        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn missing_sidecar_means_no_column() {
        assert!(column_from_sidecar(Path::new("/nonexistent/out.json")).is_none());
    }
}
