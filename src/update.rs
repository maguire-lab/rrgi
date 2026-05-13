use anyhow::{bail, Context, Result};
use log::info;
use std::path::{Path, PathBuf};

use crate::{aligner::{self, DbType}, card, db::Db};

const CARD_DOWNLOAD_PAGE: &str = "https://card.mcmaster.ca/download";
const CARD_LATEST_DATA_URL: &str = "https://card.mcmaster.ca/latest/data";

pub fn run(db_dir: &Path, force: bool) -> Result<()> {
    std::fs::create_dir_all(db_dir)
        .with_context(|| format!("creating db dir {}", db_dir.display()))?;

    // --- check latest version ---
    let latest_version = fetch_latest_version().unwrap_or_else(|e| {
        log::warn!("could not check latest CARD version: {e}");
        String::new()
    });
    let db_path = db_dir.join("card.db");
    let current_version = if db_path.exists() {
        let db = Db::open(&db_path)?;
        db.get_meta("card_version")?.unwrap_or_default()
    } else {
        String::new()
    };

    if !force && !latest_version.is_empty() && current_version == latest_version {
        info!("CARD database is already up to date (version {current_version})");
        return Ok(());
    }

    info!(
        "Downloading CARD data (current={current_version:?}, latest={latest_version:?})"
    );

    // --- download (skip if we already have the file locally) ---
    let tar_path = db_dir.join("card-data.tar.bz2");
    // check if there's a local copy to avoid re-downloading during development
    let local_copy = std::path::Path::new("card-data.tar.bz2");
    if local_copy.exists() && !tar_path.exists() {
        info!("Using local card-data.tar.bz2");
        std::fs::copy(local_copy, &tar_path)?;
    } else {
        download_card_data(CARD_LATEST_DATA_URL, &tar_path)?;
    }

    // --- extract ---
    let extract_dir = db_dir.join("card-data");
    std::fs::create_dir_all(&extract_dir)?;
    extract_tarball(&tar_path, &extract_dir)?;

    let card_json = find_file(&extract_dir, "card.json")?;
    let version = card::card_version(&card_json).unwrap_or_else(|_| latest_version.clone());
    info!("CARD version: {version}");

    // --- parse card.json ---
    info!("Parsing card.json...");
    let models = card::parse_card_json(&card_json)?;
    info!("Parsed {} models", models.len());

    // --- write SQLite ---
    info!("Writing database...");
    let db = Db::open(&db_path)?;
    db.create_schema()?;
    db.set_meta("card_version", &version)?;
    db.insert_models(&models)?;

    // --- write FASTAs ---
    let prot_fasta = db_dir.join("protein.fasta");
    let nuc_fasta = db_dir.join("nucleotide.fasta");
    let rrna_fasta = db_dir.join("rrna.fasta");

    let n_prot = card::write_protein_fasta(&models, &prot_fasta)?;
    info!("Wrote {n_prot} protein sequences → {}", prot_fasta.display());

    let n_nuc = card::write_nucleotide_fasta(&models, &nuc_fasta)?;
    info!("Wrote {n_nuc} nucleotide sequences → {}", nuc_fasta.display());

    let n_rrna = card::write_rrna_fasta(&models, &rrna_fasta)?;
    info!("Wrote {n_rrna} rRNA sequences → {}", rrna_fasta.display());

    // --- BLAST databases ---
    info!("Building BLAST protein database...");
    let prot_db = db_dir.join("blast_prot");
    aligner::makeblastdb(&prot_fasta, &prot_db, DbType::Prot)?;

    info!("Building BLAST nucleotide database...");
    let nuc_db = db_dir.join("blast_nuc");
    aligner::makeblastdb(&nuc_fasta, &nuc_db, DbType::Nucl)?;

    info!("Building BLAST rRNA database...");
    let rrna_db = db_dir.join("blast_rrna");
    aligner::makeblastdb(&rrna_fasta, &rrna_db, DbType::Nucl)?;

    // --- KMA databases ---
    info!("Building KMA nucleotide database...");
    let kma_nuc_db = db_dir.join("kma_nuc");
    aligner::kma_index(&nuc_fasta, &kma_nuc_db)?;

    info!("Building KMA rRNA database...");
    let kma_rrna_db = db_dir.join("kma_rrna");
    aligner::kma_index(&rrna_fasta, &kma_rrna_db)?;

    info!("Database update complete (version {version}).");
    Ok(())
}

fn fetch_latest_version() -> Result<String> {
    let client = reqwest::blocking::Client::builder()
        .timeout(std::time::Duration::from_secs(30))
        .build()?;
    let body = client
        .get(CARD_DOWNLOAD_PAGE)
        .send()
        .context("fetching CARD download page")?
        .text()?;

    // look for version string in the page - pattern like "data-3.3.0.tar.bz2" or similar
    // The download page typically shows current version
    for line in body.lines() {
        if let Some(ver) = extract_version_from_line(line) {
            return Ok(ver);
        }
    }
    bail!("could not find CARD version on download page")
}

fn extract_version_from_line(line: &str) -> Option<String> {
    // Look for patterns like: data-3.3.0.tar or version="3.3.0" or v3.3.0
    let patterns = ["broadstreet-v", "data-v", "card-v", "version-", "v="];
    for pat in &patterns {
        if let Some(idx) = line.to_lowercase().find(pat) {
            let rest = &line[idx + pat.len()..];
            let ver: String = rest
                .chars()
                .take_while(|c| c.is_ascii_digit() || *c == '.')
                .collect();
            if !ver.is_empty() {
                return Some(ver);
            }
        }
    }
    // also look for bare semver pattern in href/data attributes
    let lower = line.to_lowercase();
    if lower.contains("tar.bz2") || lower.contains("card") {
        // regex-free: look for N.N.N pattern
        let chars: Vec<char> = line.chars().collect();
        for i in 0..chars.len() {
            if chars[i].is_ascii_digit() {
                let ver: String = chars[i..]
                    .iter()
                    .take_while(|&&c| c.is_ascii_digit() || c == '.')
                    .collect();
                let parts: Vec<&str> = ver.split('.').collect();
                if parts.len() >= 2 && parts.iter().all(|p| !p.is_empty()) {
                    return Some(ver);
                }
            }
        }
    }
    None
}

fn download_card_data(url: &str, dest: &Path) -> Result<()> {
    info!("Downloading {url} → {}", dest.display());
    let client = reqwest::blocking::Client::builder()
        .timeout(std::time::Duration::from_secs(600))
        .build()?;
    let mut resp = client.get(url).send().context("downloading CARD data")?;
    if !resp.status().is_success() {
        bail!("download failed: HTTP {}", resp.status());
    }
    let mut file = std::fs::File::create(dest)
        .with_context(|| format!("creating {}", dest.display()))?;
    resp.copy_to(&mut file).context("writing downloaded data")?;
    Ok(())
}

fn extract_tarball(tar_path: &Path, dest: &Path) -> Result<()> {
    info!("Extracting {} → {}", tar_path.display(), dest.display());
    let file = std::fs::File::open(tar_path)
        .with_context(|| format!("opening {}", tar_path.display()))?;
    let bz = bzip2::read::BzDecoder::new(file);
    let mut archive = tar::Archive::new(bz);
    archive
        .unpack(dest)
        .with_context(|| format!("extracting to {}", dest.display()))?;
    Ok(())
}

fn find_file(dir: &Path, name: &str) -> Result<PathBuf> {
    for entry in walkdir(dir) {
        if entry.file_name().to_str() == Some(name) {
            return Ok(entry.path());
        }
    }
    bail!("could not find {name} under {}", dir.display())
}

struct WalkDir {
    stack: Vec<std::fs::DirEntry>,
}

fn walkdir(dir: &Path) -> impl Iterator<Item = std::fs::DirEntry> {
    let mut stack = Vec::new();
    if let Ok(rd) = std::fs::read_dir(dir) {
        for e in rd.flatten() {
            stack.push(e);
        }
    }
    WalkDir { stack }
}

impl Iterator for WalkDir {
    type Item = std::fs::DirEntry;
    fn next(&mut self) -> Option<Self::Item> {
        while let Some(entry) = self.stack.pop() {
            if entry.file_type().map(|t| t.is_dir()).unwrap_or(false) {
                if let Ok(rd) = std::fs::read_dir(entry.path()) {
                    for e in rd.flatten() {
                        self.stack.push(e);
                    }
                }
            } else {
                return Some(entry);
            }
        }
        None
    }
}
