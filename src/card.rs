use anyhow::{Context, Result};
use serde_json::Value;
use std::path::Path;

use crate::models::{CardModel, CardSequence, MODEL_HOMOLOG, MODEL_OVEREXPRESSION, MODEL_RRNA, MODEL_VARIANT};

const SUPPORTED_PROTEIN: &[&str] = &[MODEL_HOMOLOG, MODEL_VARIANT, MODEL_OVEREXPRESSION];
const SUPPORTED_RRNA: &[&str] = &[MODEL_RRNA];

/// Parse card.json → Vec<CardModel> (only supported model types)
pub fn parse_card_json(path: &Path) -> Result<Vec<CardModel>> {
    let text = std::fs::read_to_string(path)
        .with_context(|| format!("reading {}", path.display()))?;
    let root: Value = serde_json::from_str(&text).context("parsing card.json")?;
    let obj = root.as_object().context("card.json root is not an object")?;

    let all_types: Vec<&str> = SUPPORTED_PROTEIN
        .iter()
        .chain(SUPPORTED_RRNA.iter())
        .copied()
        .collect();

    let mut models = Vec::new();
    for (_key, val) in obj {
        let Some(obj) = val.as_object() else { continue };
        let Some(model_type) = obj.get("model_type").and_then(|v| v.as_str()) else {
            continue
        };
        if !all_types.contains(&model_type) {
            continue;
        }
        if let Some(m) = parse_model(val) {
            models.push(m);
        }
    }
    Ok(models)
}

fn parse_model(val: &Value) -> Option<CardModel> {
    let obj = val.as_object()?;

    let model_id = str_field(obj, "model_id")?;
    let model_name = str_field(obj, "model_name").unwrap_or_default();
    let model_type = str_field(obj, "model_type").unwrap_or_default();
    let model_type_id = str_field(obj, "model_type_id")?;
    let aro_accession = str_field(obj, "ARO_accession").unwrap_or_default();
    let aro_name = str_field(obj, "ARO_name").unwrap_or_default();
    let card_short_name = str_field(obj, "CARD_short_name").unwrap_or_else(|| model_name.clone());

    // model params
    let params = obj.get("model_param").and_then(|v| v.as_object());
    let blastp_bit_score = params
        .and_then(|p| p.get("blastp_bit_score"))
        .and_then(|v| v.get("param_value"))
        .and_then(|v| v.as_str())
        .and_then(|s| s.parse::<f64>().ok());
    let blastn_bit_score = params
        .and_then(|p| p.get("blastn_bit_score"))
        .and_then(|v| v.get("param_value"))
        .and_then(|v| v.as_str())
        .and_then(|s| s.parse::<f64>().ok());

    // SNPs
    let mut snps = Vec::new();
    if let Some(snp_obj) = params.and_then(|p| p.get("snp")).and_then(|v| v.as_object()) {
        if let Some(vals) = snp_obj.get("param_value").and_then(|v| v.as_object()) {
            for (_, sv) in vals {
                if let Some(s) = sv.as_str() {
                    snps.push(s.to_string());
                }
            }
        }
    }

    // sequences
    let mut sequences = Vec::new();
    if let Some(seqs) = obj
        .get("model_sequences")
        .and_then(|v| v.get("sequence"))
        .and_then(|v| v.as_object())
    {
        for (seq_id, seq_val) in seqs {
            let seq_obj = match seq_val.as_object() {
                Some(o) => o,
                None => continue,
            };
            let protein_accession = seq_obj
                .get("protein_sequence")
                .and_then(|v| v.get("accession"))
                .and_then(|v| v.as_str())
                .unwrap_or("")
                .to_string();
            let protein_sequence = seq_obj
                .get("protein_sequence")
                .and_then(|v| v.get("sequence"))
                .and_then(|v| v.as_str())
                .unwrap_or("")
                .to_string();
            let dna_accession = seq_obj
                .get("dna_sequence")
                .and_then(|v| v.get("accession"))
                .and_then(|v| v.as_str())
                .unwrap_or("")
                .to_string();
            let dna_sequence = seq_obj
                .get("dna_sequence")
                .and_then(|v| v.get("sequence"))
                .and_then(|v| v.as_str())
                .unwrap_or("")
                .to_string();
            sequences.push(CardSequence {
                seq_id: seq_id.clone(),
                model_id: model_id.clone(),
                protein_accession,
                protein_sequence,
                dna_accession,
                dna_sequence,
            });
        }
    }

    // ARO categories
    let mut gene_families = Vec::new();
    let mut drug_classes = Vec::new();
    let mut resistance_mechanisms = Vec::new();
    if let Some(cats) = obj.get("ARO_category").and_then(|v| v.as_object()) {
        for (_, cat) in cats {
            let name = cat
                .get("category_aro_name")
                .and_then(|v| v.as_str())
                .unwrap_or("")
                .to_string();
            let class = cat
                .get("category_aro_class_name")
                .and_then(|v| v.as_str())
                .unwrap_or("");
            match class {
                "AMR Gene Family" => gene_families.push(name),
                "Drug Class" | "Antibiotic" => drug_classes.push(name),
                "Resistance Mechanism" => resistance_mechanisms.push(name),
                _ => {}
            }
        }
    }

    Some(CardModel {
        model_id,
        model_name,
        model_type,
        model_type_id,
        aro_accession,
        aro_name,
        card_short_name,
        blastp_bit_score,
        blastn_bit_score,
        snps,
        sequences,
        drug_classes,
        gene_families,
        resistance_mechanisms,
    })
}

fn str_field(obj: &serde_json::Map<String, Value>, key: &str) -> Option<String> {
    obj.get(key)?.as_str().map(|s| s.to_string())
}

/// Version string from card.json _version field
pub fn card_version(path: &Path) -> Result<String> {
    let text = std::fs::read_to_string(path)?;
    let root: Value = serde_json::from_str(&text)?;
    Ok(root
        .get("_version")
        .and_then(|v| v.as_str())
        .unwrap_or("unknown")
        .to_string())
}

/// Write unique protein sequences (for homolog + variant + overexpression models) to FASTA.
/// Returns number of sequences written.
pub fn write_protein_fasta(models: &[CardModel], path: &Path) -> Result<usize> {
    use std::collections::HashSet;
    use std::io::Write;
    let mut f = std::io::BufWriter::new(
        std::fs::File::create(path).with_context(|| format!("creating {}", path.display()))?,
    );
    let supported: &[&str] = &[MODEL_HOMOLOG, MODEL_VARIANT, MODEL_OVEREXPRESSION];
    let mut seen: HashSet<String> = HashSet::new();
    let mut count = 0;
    for m in models {
        if !supported.contains(&m.model_type.as_str()) {
            continue;
        }
        for seq in &m.sequences {
            if seq.protein_sequence.is_empty() {
                continue;
            }
            let key = format!("{}|{}", m.model_id, seq.seq_id);
            if seen.insert(key.clone()) {
                writeln!(f, ">{key}")?;
                writeln!(f, "{}", seq.protein_sequence)?;
                count += 1;
            }
        }
    }
    Ok(count)
}

/// Write unique nucleotide sequences for protein models.
pub fn write_nucleotide_fasta(models: &[CardModel], path: &Path) -> Result<usize> {
    use std::collections::HashSet;
    use std::io::Write;
    let mut f = std::io::BufWriter::new(
        std::fs::File::create(path).with_context(|| format!("creating {}", path.display()))?,
    );
    let supported: &[&str] = &[MODEL_HOMOLOG, MODEL_VARIANT, MODEL_OVEREXPRESSION];
    let mut seen: HashSet<String> = HashSet::new();
    let mut count = 0;
    for m in models {
        if !supported.contains(&m.model_type.as_str()) {
            continue;
        }
        for seq in &m.sequences {
            if seq.dna_sequence.is_empty() {
                continue;
            }
            let key = format!("{}|{}", m.model_id, seq.seq_id);
            if seen.insert(key.clone()) {
                writeln!(f, ">{key}")?;
                writeln!(f, "{}", seq.dna_sequence)?;
                count += 1;
            }
        }
    }
    Ok(count)
}

/// Write nucleotide sequences for rRNA models.
pub fn write_rrna_fasta(models: &[CardModel], path: &Path) -> Result<usize> {
    use std::collections::HashSet;
    use std::io::Write;
    let mut f = std::io::BufWriter::new(
        std::fs::File::create(path).with_context(|| format!("creating {}", path.display()))?,
    );
    let mut seen: HashSet<String> = HashSet::new();
    let mut count = 0;
    for m in models {
        if m.model_type != MODEL_RRNA {
            continue;
        }
        for seq in &m.sequences {
            if seq.dna_sequence.is_empty() {
                continue;
            }
            let key = format!("{}|{}", m.model_id, seq.seq_id);
            if seen.insert(key.clone()) {
                writeln!(f, ">{key}")?;
                writeln!(f, "{}", seq.dna_sequence)?;
                count += 1;
            }
        }
    }
    Ok(count)
}
