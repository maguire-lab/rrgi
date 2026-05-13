use anyhow::{Context, Result};
use serde_json::json;
use std::io::Write;
use std::path::Path;

use crate::models::RgiHit;

pub fn write_tsv(hits: &[RgiHit], path: &Path) -> Result<()> {
    let mut f = std::io::BufWriter::new(
        std::fs::File::create(path).with_context(|| format!("creating {}", path.display()))?,
    );
    writeln!(
        f,
        "ORF_ID\tModel_ID\tModel_Name\tModel_Type\tARO_Accession\tCard_Short_Name\tMatch_Type\tPct_Identity\tBit_Score\tE_Value\tSNPs\tDrug_Classes\tAMR_Gene_Family\tResistance_Mechanism"
    )?;
    for h in hits {
        writeln!(
            f,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.2}\t{:.1}\t{:.2e}\t{}\t{}\t{}\t{}",
            h.query_id,
            h.model_id,
            h.model_name,
            h.model_type,
            h.aro_accession,
            h.card_short_name,
            h.match_type,
            h.pct_identity,
            h.bit_score,
            h.evalue,
            h.snps_in_best_hit.join(";"),
            h.drug_classes.join(";"),
            h.gene_families.join(";"),
            h.resistance_mechanisms.join(";"),
        )?;
    }
    Ok(())
}

pub fn write_json(hits: &[RgiHit], path: &Path) -> Result<()> {
    let arr: Vec<_> = hits
        .iter()
        .map(|h| {
            json!({
                "orf_id": h.query_id,
                "model_id": h.model_id,
                "model_name": h.model_name,
                "model_type": h.model_type,
                "aro_accession": h.aro_accession,
                "card_short_name": h.card_short_name,
                "match_type": h.match_type.to_string(),
                "pct_identity": h.pct_identity,
                "bit_score": h.bit_score,
                "evalue": h.evalue,
                "snps": h.snps_in_best_hit,
                "drug_classes": h.drug_classes,
                "amr_gene_family": h.gene_families,
                "resistance_mechanism": h.resistance_mechanisms,
            })
        })
        .collect();
    let text = serde_json::to_string_pretty(&arr).context("serializing JSON output")?;
    std::fs::write(path, text).with_context(|| format!("writing {}", path.display()))?;
    Ok(())
}
