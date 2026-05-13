use anyhow::{bail, Result};
use log::info;
use std::collections::HashMap;
use std::path::{Path, PathBuf};

use crate::{
    aligner,
    cli::InputType,
    db::Db,
    detection,
    models::{CardModel, RgiHit, parse_blast_tabular, MODEL_HOMOLOG, MODEL_OVEREXPRESSION, MODEL_RRNA, MODEL_VARIANT},
    output,
};

pub fn run(
    db_dir: &Path,
    input_type: &InputType,
    inputs: &[PathBuf],
    output_prefix: &Path,
    threads: usize,
    loose: bool,
    keep_temp: bool,
) -> Result<()> {
    // --- validate inputs ---
    for p in inputs {
        if !p.exists() {
            bail!("input file not found: {}", p.display());
        }
    }

    // --- load database ---
    let db_path = db_dir.join("card.db");
    if !db_path.exists() {
        bail!(
            "CARD database not found at {}. Run `rrgi update` first.",
            db_path.display()
        );
    }
    info!("Loading CARD database from {}", db_path.display());
    let db = Db::open(&db_path)?;

    // load protein models (homolog + variant + overexpression)
    let protein_models = db.load_models_by_type(&[MODEL_HOMOLOG, MODEL_VARIANT, MODEL_OVEREXPRESSION])?;
    let rrna_models = db.load_models_by_type(&[MODEL_RRNA])?;

    let protein_model_map: HashMap<String, CardModel> = protein_models
        .into_iter()
        .map(|m| (m.model_id.clone(), m))
        .collect();
    let rrna_model_map: HashMap<String, CardModel> = rrna_models
        .into_iter()
        .map(|m| (m.model_id.clone(), m))
        .collect();

    info!(
        "Loaded {} protein models, {} rRNA models",
        protein_model_map.len(),
        rrna_model_map.len()
    );

    let tmpdir = tempfile::Builder::new().prefix("rrgi_").tempdir()?;
    let tmp = tmpdir.path();

    let mut all_hits: Vec<RgiHit> = Vec::new();

    match input_type {
        InputType::Contig => {
            // Merge all contig inputs
            let contig_file = if inputs.len() == 1 {
                inputs[0].clone()
            } else {
                let merged = tmp.join("contigs.fasta");
                merge_fastas(inputs, &merged)?;
                merged
            };

            // prodigal → protein ORFs
            let orf_prot = tmp.join("orfs.faa");
            let orf_nuc = tmp.join("orfs.fna");
            info!("Running prodigal on {}", contig_file.display());
            aligner::run_prodigal(&contig_file, &orf_prot, &orf_nuc)?;

            // BLASTP ORFs vs protein DB
            let prot_hits = blast_protein(&orf_prot, db_dir, threads)?;
            classify_protein_hits(&prot_hits, &protein_model_map, loose, &mut all_hits);

            // BLASTN contigs vs rRNA DB
            let rrna_hits = blast_rrna(&contig_file, db_dir, threads)?;
            classify_rrna_hits(&rrna_hits, &rrna_model_map, loose, &mut all_hits);
        }

        InputType::Orf => {
            // Merge ORF inputs
            let orf_file = if inputs.len() == 1 {
                inputs[0].clone()
            } else {
                let merged = tmp.join("orfs.faa");
                merge_fastas(inputs, &merged)?;
                merged
            };

            let prot_hits = blast_protein(&orf_file, db_dir, threads)?;
            classify_protein_hits(&prot_hits, &protein_model_map, loose, &mut all_hits);

            // BLASTN ORF sequences vs rRNA DB (catches rRNA genes in nucleotide ORF input)
            let rrna_hits = blast_rrna(&orf_file, db_dir, threads)?;
            classify_rrna_hits(&rrna_hits, &rrna_model_map, loose, &mut all_hits);
        }

        InputType::Read => {
            // KMA alignment of reads vs nucleotide DB
            let read_refs: Vec<&Path> = inputs.iter().map(|p| p.as_path()).collect();
            let kma_prefix = tmp.join("kma_out");
            let kma_db = db_dir.join("kma_nuc");
            info!("Running KMA...");
            aligner::run_kma(&read_refs, &kma_db, &kma_prefix, threads)?;

            let res_path = PathBuf::from(format!("{}.res", kma_prefix.display()));
            let kma_hits = detection::parse_kma_results(&res_path);
            let rgi_hits = detection::detect_kma(&kma_hits, &protein_model_map, loose);
            all_hits.extend(rgi_hits);

            // also KMA vs rRNA
            let kma_rrna_prefix = tmp.join("kma_rrna_out");
            let kma_rrna_db = db_dir.join("kma_rrna");
            aligner::run_kma(&read_refs, &kma_rrna_db, &kma_rrna_prefix, threads)?;
            let rrna_res = PathBuf::from(format!("{}.res", kma_rrna_prefix.display()));
            let rrna_kma_hits = detection::parse_kma_results(&rrna_res);
            let rrna_rgi_hits = detection::detect_kma(&rrna_kma_hits, &rrna_model_map, loose);
            all_hits.extend(rrna_rgi_hits);
        }
    }

    info!("{} resistance hits found", all_hits.len());

    // --- write output ---
    let tsv_path = PathBuf::from(format!("{}.tsv", output_prefix.display()));
    let json_path = PathBuf::from(format!("{}.json", output_prefix.display()));
    output::write_tsv(&all_hits, &tsv_path)?;
    output::write_json(&all_hits, &json_path)?;
    info!("Results written to {} / {}", tsv_path.display(), json_path.display());

    if keep_temp {
        let keep = PathBuf::from(format!("{}_tmp", output_prefix.display()));
        if let Err(e) = std::fs::rename(tmp, &keep) {
            log::warn!("could not preserve temp dir: {e}");
        }
    }
    Ok(())
}

fn blast_protein(query: &Path, db_dir: &Path, threads: usize) -> Result<Vec<crate::models::BlastHit>> {
    let db = db_dir.join("blast_prot");
    info!("BLASTP {} vs {}", query.display(), db.display());
    let output = aligner::run_blast("blastp", query, &db, threads, 1e-5, &[])?;
    Ok(parse_blast_tabular(&output))
}

fn blast_rrna(query: &Path, db_dir: &Path, threads: usize) -> Result<Vec<crate::models::BlastHit>> {
    let db = db_dir.join("blast_rrna");
    info!("BLASTN {} vs {}", query.display(), db.display());
    let output = aligner::run_blast("blastn", query, &db, threads, 1e-5, &["-perc_identity", "70"])?;
    Ok(parse_blast_tabular(&output))
}

fn classify_protein_hits(
    hits: &[crate::models::BlastHit],
    model_map: &HashMap<String, CardModel>,
    loose: bool,
    out: &mut Vec<RgiHit>,
) {
    // separate hits by model type
    let (homolog_hits, variant_hits): (Vec<_>, Vec<_>) = hits.iter().cloned().partition(|h| {
        if let Some((mid, _)) = crate::models::parse_subject_id(&h.subject_id) {
            if let Some(m) = model_map.get(mid) {
                return m.model_type == MODEL_HOMOLOG;
            }
        }
        true // default to homolog processing
    });

    let mut rgi = detection::detect_homolog(&homolog_hits, model_map, loose);
    rgi.extend(detection::detect_variant(&variant_hits, model_map, loose));
    // also run variant detection on overexpression model hits
    let overexp: Vec<_> = hits
        .iter()
        .filter(|h| {
            if let Some((mid, _)) = crate::models::parse_subject_id(&h.subject_id) {
                if let Some(m) = model_map.get(mid) {
                    return m.model_type == MODEL_OVEREXPRESSION;
                }
            }
            false
        })
        .cloned()
        .collect();
    rgi.extend(detection::detect_variant(&overexp, model_map, loose));
    out.extend(rgi);
}

fn classify_rrna_hits(
    hits: &[crate::models::BlastHit],
    model_map: &HashMap<String, CardModel>,
    loose: bool,
    out: &mut Vec<RgiHit>,
) {
    let rgi = detection::detect_rrna(hits, model_map, loose);
    out.extend(rgi);
}

fn merge_fastas(inputs: &[PathBuf], dest: &Path) -> Result<()> {
    use std::io::Write;
    let mut out = std::io::BufWriter::new(std::fs::File::create(dest)?);
    for p in inputs {
        let data = std::fs::read(p)?;
        out.write_all(&data)?;
    }
    Ok(())
}
