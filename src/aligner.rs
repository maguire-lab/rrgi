use anyhow::{bail, Context, Result};
use std::path::Path;
use std::process::Command;

fn find_tool(name: &str) -> String {
    // prefer conda env tools
    let conda = format!("{}/bin/{}", std::env::var("CONDA_PREFIX").unwrap_or_default(), name);
    if std::path::Path::new(&conda).exists() {
        return conda;
    }
    name.to_string()
}

pub enum DbType {
    Nucl,
    Prot,
}

impl DbType {
    fn as_str(&self) -> &'static str {
        match self {
            DbType::Nucl => "nucl",
            DbType::Prot => "prot",
        }
    }
}

/// Build a BLAST database (nucleotide or protein)
pub fn makeblastdb(fasta: &Path, db_prefix: &Path, db_type: DbType) -> Result<()> {
    let out = Command::new(find_tool("makeblastdb"))
        .args([
            "-in",
            fasta.to_str().unwrap(),
            "-dbtype",
            db_type.as_str(),
            "-out",
            db_prefix.to_str().unwrap(),
        ])
        .output()
        .context("running makeblastdb")?;
    if !out.status.success() {
        bail!(
            "makeblastdb ({}) failed for {}: {}",
            db_type.as_str(),
            fasta.display(),
            String::from_utf8_lossy(&out.stderr)
        );
    }
    Ok(())
}

const BLAST_OUTFMT: &str =
    "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen qseq sseq";

/// Run BLAST (blastp or blastn) and return tabular output
pub fn run_blast(
    program: &str,
    query: &Path,
    db: &Path,
    threads: usize,
    evalue: f64,
    extra_args: &[&str],
) -> Result<String> {
    let out = Command::new(find_tool(program))
        .args([
            "-query",
            query.to_str().unwrap(),
            "-db",
            db.to_str().unwrap(),
            "-outfmt",
            BLAST_OUTFMT,
            "-evalue",
            &evalue.to_string(),
            "-num_threads",
            &threads.to_string(),
            "-max_target_seqs",
            "500",
        ])
        .args(extra_args)
        .output()
        .with_context(|| format!("running {program}"))?;
    if !out.status.success() {
        bail!(
            "{program} failed: {}",
            String::from_utf8_lossy(&out.stderr)
        );
    }
    Ok(String::from_utf8_lossy(&out.stdout).into_owned())
}

/// Build a KMA database from a FASTA file
pub fn kma_index(fasta: &Path, db_prefix: &Path) -> Result<()> {
    let out = Command::new(find_tool("kma"))
        .args([
            "index",
            "-i",
            fasta.to_str().unwrap(),
            "-o",
            db_prefix.to_str().unwrap(),
        ])
        .output()
        .context("running kma index")?;
    if !out.status.success() {
        bail!(
            "kma index failed for {}: {}",
            fasta.display(),
            String::from_utf8_lossy(&out.stderr)
        );
    }
    Ok(())
}

/// Run KMA alignment; returns path to the output prefix used
pub fn run_kma(
    reads: &[&Path],
    db_prefix: &Path,
    output_prefix: &Path,
    threads: usize,
) -> Result<()> {
    let is_paired = reads.len() == 2;
    let mut args = if is_paired {
        vec!["-ipe".to_string()]
    } else {
        vec!["-i".to_string()]
    };
    for r in reads {
        args.push(r.to_str().unwrap().to_string());
    }
    args.extend([
        "-db".to_string(),
        db_prefix.to_str().unwrap().to_string(),
        "-o".to_string(),
        output_prefix.to_str().unwrap().to_string(),
        "-t".to_string(),
        threads.to_string(),
        "-tmp".to_string(),
        output_prefix.parent().unwrap_or(std::path::Path::new(".")).to_str().unwrap().to_string(),
    ]);
    let status = Command::new(find_tool("kma"))
        .args(&args)
        .status()
        .context("running kma")?;
    if !status.success() {
        bail!("kma failed");
    }
    Ok(())
}

/// Run prodigal to call ORFs from contigs; writes protein FASTA to prot_out and nucleotide to nuc_out.
/// Trailing stop-codon `*` characters are stripped from protein sequences so that BLASTP
/// alignment lengths match reference lengths exactly (enabling Perfect classification).
pub fn run_prodigal(contigs: &Path, prot_out: &Path, nuc_out: &Path) -> Result<()> {
    let status = Command::new(find_tool("prodigal"))
        .args([
            "-i",
            contigs.to_str().unwrap(),
            "-a",
            prot_out.to_str().unwrap(),
            "-d",
            nuc_out.to_str().unwrap(),
            "-p",
            "meta",
            "-f",
            "gbk",
            "-o",
            "/dev/null",
        ])
        .status()
        .context("running prodigal")?;
    if !status.success() {
        bail!("prodigal failed on {}", contigs.display());
    }
    strip_stop_codons(prot_out)
}

/// Remove trailing `*` from every sequence in a protein FASTA (in-place).
fn strip_stop_codons(fasta: &Path) -> Result<()> {
    use std::io::{BufRead, Write};
    let content = std::fs::read(fasta)?;
    let mut out = Vec::with_capacity(content.len());
    for line in content.split(|&b| b == b'\n') {
        if line.starts_with(b">") {
            out.extend_from_slice(line);
        } else {
            let trimmed = line.strip_suffix(b"*").unwrap_or(line);
            out.extend_from_slice(trimmed);
        }
        out.push(b'\n');
    }
    std::fs::write(fasta, &out)?;
    Ok(())
}
