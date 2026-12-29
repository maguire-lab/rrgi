//! The simplified interface: `rrgi run` and `rrgi db`.
//!
//! Both only decide what to run and then call the RGI-equivalent commands (`main`, `bwt`,
//! `kmer_query`, `card_annotation`, `wildcard_annotation`, `clean`, `load`) with the arguments
//! RGI would get, so every file they write is what the corresponding RGI commands write.

use crate::{bwt, dbmanage, kmer_query, pyjson, rgi_main, settings};
use anyhow::{anyhow, bail, Context, Result};
use clap::Args;
use std::io::Read;
use std::path::{Path, PathBuf};

// ---------------------------------------------------------------------- run

#[derive(Args)]
pub struct RunArgs {
    /// contigs/genes (nucleotide FASTA), proteins (FASTA) or reads (FASTQ: first mate, or
    /// interleaved pairs without -2); may be gzip or bzip2 compressed
    #[arg(short = 'i', long = "input")]
    pub input: PathBuf,
    /// second mate of paired-end reads (FASTQ)
    #[arg(short = '2', long = "read_two")]
    pub read_two: Option<PathBuf>,
    /// output path prefix, e.g. results/sample1
    #[arg(short = 'o', long = "output")]
    pub output: PathBuf,
    /// input type [default: detected from the file content]
    #[arg(short = 't', long = "type", value_parser = ["contig", "protein", "reads"])]
    pub kind: Option<String>,
    /// number of threads
    #[arg(short = 'n', long = "threads", default_value_t = settings::cpu_count())]
    pub threads: usize,
    /// use the database in ./localDB instead of the one next to the executable
    #[arg(long = "local")]
    pub local_database: bool,
    /// remove temporary files
    #[arg(long)]
    pub clean: bool,
    /// debug logging
    #[arg(long)]
    pub debug: bool,

    /// alignment tool (DIAMOND; BLAST is no longer supported)
    #[arg(short = 'a', long = "alignment_tool", value_parser = crate::upper_choice(&["DIAMOND"]),
          help_heading = "Contigs and proteins (rgi main)")]
    pub alignment_tool: Option<String>,
    /// include loose hits in addition to strict and perfect hits
    #[arg(long = "include_loose", help_heading = "Contigs and proteins (rgi main)")]
    pub include_loose: bool,
    /// include hits nudged from loose to strict
    #[arg(long = "include_nudge", help_heading = "Contigs and proteins (rgi main)")]
    pub include_nudge: bool,
    /// short contigs: let Prodigal predict partial genes
    #[arg(long = "low_quality", help_heading = "Contigs and proteins (rgi main)")]
    pub low_quality: bool,
    /// keep the Prodigal CDS when used with --clean
    #[arg(long, help_heading = "Contigs and proteins (rgi main)")]
    pub keep: bool,

    /// add Resistomes & Variants context (pathogens, genomes, plasmids) to the reports
    #[arg(long = "include_wildcard", help_heading = "Reads (rgi bwt, KMA)")]
    pub include_wildcard: bool,
    /// also use variant, rRNA, knockout and overexpression models
    #[arg(long = "include_other_models", help_heading = "Reads (rgi bwt, KMA)")]
    pub include_other_models: bool,

    /// annotate CARD gene cluster and efflux pump system meta-models: reports each complex
    /// whose component genes were all detected, and adds a Meta_Models report column
    #[arg(long = "include_meta_models", help_heading = "Contigs and proteins (rgi main)")]
    pub include_meta_models: bool,

    /// predict the pathogen of origin of the hits from CARD k-mers (rgi kmer_query)
    #[arg(long, help_heading = "Pathogen of origin")]
    pub kmers: bool,
    /// k-mer size [default: the largest loaded]
    #[arg(long = "kmer_size", help_heading = "Pathogen of origin")]
    pub kmer_size: Option<String>,
    /// minimum number of k-mers for a call [default: 10]
    #[arg(long = "kmer_min", help_heading = "Pathogen of origin")]
    pub kmer_min: Option<String>,
}

/// What `run` will do with the input.
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum InputKind {
    Contig,
    Protein,
    Reads,
}

impl InputKind {
    fn name(self) -> &'static str {
        match self {
            InputKind::Contig => "contig",
            InputKind::Protein => "protein",
            InputKind::Reads => "reads",
        }
    }
}

/// The first MiB of a file, decompressed if it is gzip or bzip2.
fn head(path: &Path) -> Result<Vec<u8>> {
    let open = || std::fs::File::open(path).with_context(|| format!("cannot open {}", path.display()));
    let mut magic = Vec::new();
    open()?.take(3).read_to_end(&mut magic)?;
    let f = open()?;
    let r: Box<dyn Read> = if magic.starts_with(&[0x1f, 0x8b]) {
        Box::new(flate2::read::MultiGzDecoder::new(f))
    } else if magic.starts_with(b"BZh") {
        Box::new(bzip2::read::MultiBzDecoder::new(f))
    } else {
        Box::new(f)
    };
    let mut buf = Vec::new();
    // a file cut short inside the first MiB still gives what was decoded
    let _ = r.take(1 << 20).read_to_end(&mut buf);
    Ok(buf)
}

/// FASTQ starts with '@'. FASTA starts with '>' and is nucleotide when at least 90% of its
/// residues (gaps and stops ignored) are A, C, G, T, U or N.
pub fn classify(text: &[u8]) -> Option<InputKind> {
    let text = String::from_utf8_lossy(text);
    match text.trim_start().chars().next()? {
        '@' => Some(InputKind::Reads),
        '>' => {
            let (mut total, mut nuc) = (0usize, 0usize);
            for line in text.lines().filter(|l| !l.starts_with('>')) {
                for c in line.trim().chars().filter(|c| !matches!(c, '-' | '*' | '.')) {
                    total += 1;
                    if matches!(c.to_ascii_uppercase(), 'A' | 'C' | 'G' | 'T' | 'U' | 'N') {
                        nuc += 1;
                    }
                }
            }
            if total == 0 {
                return None;
            }
            Some(if nuc * 10 >= total * 9 { InputKind::Contig } else { InputKind::Protein })
        }
        _ => None,
    }
}

fn detect(path: &Path) -> Result<InputKind> {
    classify(&head(path)?).ok_or_else(|| {
        anyhow!(
            "cannot tell what {} holds: expected FASTA ('>' with sequence) or FASTQ ('@'); give --type",
            path.display()
        )
    })
}

/// k-mer sizes recorded in loaded_databases.json.
fn loaded_kmer_sizes(local: bool) -> Result<Vec<String>> {
    let f = settings::locations(local).1.join("loaded_databases.json");
    if !f.is_file() {
        return Ok(vec![]);
    }
    let j = pyjson::load_file(&f)?;
    Ok(j.get("card_kmers")
        .and_then(|d| d.get("kmer_sizes"))
        .and_then(|l| l.as_list())
        .map(|l| l.iter().filter_map(|v| v.as_str().map(str::to_string)).collect())
        .unwrap_or_default())
}

fn choose_kmer_size(a: &RunArgs) -> Result<String> {
    let loaded = loaded_kmer_sizes(a.local_database)?;
    if loaded.is_empty() {
        bail!("--kmers needs a k-mer database: load one with `rrgi db --auto` or `rrgi db --card ... --variants ...`");
    }
    match &a.kmer_size {
        Some(k) if loaded.contains(k) => Ok(k.clone()),
        Some(k) => bail!("no {}-mer database is loaded (loaded k-mer sizes: {})", k, loaded.join(", ")),
        None => loaded
            .iter()
            .max_by_key(|k| k.parse::<u64>().unwrap_or(0))
            .cloned()
            .ok_or_else(|| anyhow!("no k-mer size")),
    }
}

pub fn run(a: RunArgs) -> Result<()> {
    settings::set_debug(a.debug);
    let kind = match a.kind.as_deref() {
        Some("contig") => InputKind::Contig,
        Some("protein") => InputKind::Protein,
        Some(_) => InputKind::Reads,
        None => detect(&a.input)?,
    };
    if let Some(r2) = &a.read_two {
        if kind != InputKind::Reads {
            bail!("-2 {} is for paired-end reads, but {} is {} FASTA", r2.display(), a.input.display(), kind.name());
        }
    }
    let flags_for = |kind: InputKind| -> Vec<&'static str> {
        let mut v = vec![];
        if kind == InputKind::Reads {
            if a.alignment_tool.is_some() {
                v.push("--alignment_tool");
            }
            if a.include_loose {
                v.push("--include_loose");
            }
            if a.include_nudge {
                v.push("--include_nudge");
            }
            if a.low_quality {
                v.push("--low_quality");
            }
            if a.keep {
                v.push("--keep");
            }
            if a.include_meta_models {
                v.push("--include_meta_models");
            }
        } else {
            if a.include_wildcard {
                v.push("--include_wildcard");
            }
            if a.include_other_models {
                v.push("--include_other_models");
            }
        }
        v
    };
    let wrong = flags_for(kind);
    if !wrong.is_empty() {
        bail!(
            "{} {} not apply to {} input ({})",
            wrong.join(", "),
            if wrong.len() == 1 { "does" } else { "do" },
            kind.name(),
            a.input.display()
        );
    }
    if !a.kmers && (a.kmer_size.is_some() || a.kmer_min.is_some()) {
        bail!("--kmer_size and --kmer_min need --kmers");
    }
    // fail before the (long) annotation if the k-mer step cannot run
    let kmer_size = if a.kmers { Some(choose_kmer_size(&a)?) } else { None };

    let out = a.output.to_string_lossy().into_owned();
    let input = a.input.to_string_lossy().into_owned();
    match kind {
        InputKind::Reads => {
            eprintln!(
                "rrgi run: {} is reads ({}): rgi bwt with KMA",
                input,
                if a.read_two.is_some() { "paired" } else { "single file" }
            );
            bwt::run(bwt::BwtArgs {
                read_one: input,
                read_two: a.read_two.as_ref().map(|p| p.to_string_lossy().into_owned()),
                aligner: "kma".into(),
                threads: a.threads,
                output_file: out.clone(),
                debug: a.debug,
                clean: a.clean,
                local_database: a.local_database,
                include_wildcard: a.include_wildcard,
                include_other_models: a.include_other_models,
                include_baits: false,
                mapq: None,
                mapped: None,
                coverage: None,
            })?;
        }
        _ => {
            eprintln!("rrgi run: {} is {} FASTA: rgi main -t {}", input, kind.name(), kind.name());
            rgi_main::run(rgi_main::MainArgs {
                input_sequence: a.input.clone(),
                output_file: a.output.clone(),
                input_type: kind.name().into(),
                aligner: a.alignment_tool.clone().unwrap_or_else(|| "DIAMOND".into()),
                threads: a.threads,
                loose: a.include_loose,
                include_nudge: a.include_nudge,
                local_database: a.local_database,
                clean: a.clean,
                keep: a.keep,
                low_quality: a.low_quality,
                orf_finder: "PRODIGAL".into(),
                include_meta_models: a.include_meta_models,
            })?;
        }
    }
    if let Some(k) = kmer_size {
        let reads = kind == InputKind::Reads;
        let hits = if reads { format!("{out}.sorted.length_100.bam") } else { format!("{out}.json") };
        eprintln!("rrgi run: pathogen of origin from {}-mers: rgi kmer_query --{}", k, if reads { "bwt" } else { "rgi" });
        kmer_query::run(kmer_query::KmerQueryArgs {
            input: hits,
            bwt: reads,
            rgi: !reads,
            fasta: false,
            k,
            min: a.kmer_min.clone().unwrap_or_else(|| "10".into()),
            threads: a.threads,
            output: out,
            local_database: a.local_database,
            debug: a.debug,
        })?;
    }
    Ok(())
}

// ----------------------------------------------------------------------- db

#[derive(Args)]
#[command(group = clap::ArgGroup::new("source").args(["auto", "card", "clean"]))]
pub struct DbArgs {
    /// download the latest CARD and Resistomes & Variants data from card.mcmaster.ca, then load
    #[arg(long)]
    pub auto: bool,
    /// with --auto: CARD canonical data only (no Resistomes & Variants, no k-mers)
    #[arg(long, requires = "auto")]
    pub canonical: bool,
    /// CARD data to load: card.json, the directory holding it, or a CARD download archive
    /// (broadstreet-v*.tar.bz2)
    #[arg(long)]
    pub card: Option<PathBuf>,
    /// Resistomes & Variants data to load with --card: its directory or download archive
    /// (prevalence-v*.tar.bz2); compressed (.gz) files are fine
    #[arg(long, requires = "card")]
    pub variants: Option<PathBuf>,
    /// version of the Resistomes & Variants data [default: from the archive or directory name]
    #[arg(long = "variants_version", requires = "variants")]
    pub variants_version: Option<String>,
    /// k-mer sizes to load from the Resistomes & Variants data, e.g. 61 or 15,61
    /// [default: 61, as rgi auto_load; every size present if there is no 61-mer data]
    #[arg(long = "kmer_size", value_delimiter = ',')]
    pub kmer_size: Vec<String>,
    /// keep downloads, extracted data and annotation FASTAs here
    /// [default: a temporary directory in the current directory, removed afterwards]
    #[arg(long = "work_dir")]
    pub work_dir: Option<PathBuf>,
    /// remove the loaded databases and built indexes (as rgi clean)
    #[arg(long)]
    pub clean: bool,
    /// use the database in ./localDB instead of the one next to the executable
    #[arg(long = "local")]
    pub local_database: bool,
    /// debug logging
    #[arg(long)]
    pub debug: bool,
}

pub fn db(a: DbArgs) -> Result<()> {
    settings::set_debug(a.debug);
    if a.clean {
        dbmanage::clean(a.local_database)?;
        eprintln!("rrgi db: removed the loaded databases");
        return show(a.local_database);
    }
    if !a.auto && a.card.is_none() {
        return show(a.local_database);
    }
    let (work, temporary) = match &a.work_dir {
        Some(d) => {
            std::fs::create_dir_all(d).with_context(|| format!("cannot create {}", d.display()))?;
            (crate::rgi_main::abspath(d), false)
        }
        None => (make_temp_dir()?, true),
    };
    let r = fetch_annotate_load(&a, &work);
    if temporary && !(a.debug && r.is_err()) {
        let _ = std::fs::remove_dir_all(&work);
    }
    r?;
    show(a.local_database)
}

fn show(local: bool) -> Result<()> {
    let data = settings::locations(local).1;
    if !data.join("loaded_databases.json").is_file() {
        println!("no database loaded in {}", data.display());
        return Ok(());
    }
    println!("database: {}", data.display());
    print!("{}", dbmanage::database(local, true)?);
    Ok(())
}

fn make_temp_dir() -> Result<PathBuf> {
    let cwd = std::env::current_dir()?;
    for n in 0u32.. {
        let p = cwd.join(format!("rrgi_db_{:x}{:04x}", std::process::id(), n));
        if std::fs::create_dir(&p).is_ok() {
            return Ok(p);
        }
    }
    unreachable!()
}

fn download(url: &str, to: &Path) -> Result<()> {
    eprintln!("rrgi db: downloading {url}");
    let st = std::process::Command::new("wget")
        .args(["-q", "-O"])
        .arg(to)
        .arg(url)
        .status()
        .context("failed to run wget")?;
    if !st.success() {
        bail!("download failed ({st}): {url}");
    }
    Ok(())
}

fn is_archive(p: &Path) -> bool {
    let n = p.to_string_lossy();
    p.is_file() && [".tar", ".tar.bz2", ".tar.gz", ".tgz", ".tbz2"].iter().any(|e| n.ends_with(e))
}

fn extract(archive: &Path, to: &Path) -> Result<()> {
    std::fs::create_dir_all(to)?;
    eprintln!("rrgi db: extracting {}", archive.display());
    let st = std::process::Command::new("tar")
        .arg("xf")
        .arg(archive)
        .arg("-C")
        .arg(to)
        .status()
        .context("failed to run tar")?;
    if !st.success() {
        bail!("cannot extract {} ({})", archive.display(), st);
    }
    Ok(())
}

/// `name` in `dir` or in one of its immediate subdirectories (archives may wrap their files).
fn find_in(dir: &Path, name: &str) -> Option<PathBuf> {
    let p = dir.join(name);
    if p.exists() {
        return Some(p);
    }
    let mut subs: Vec<PathBuf> = std::fs::read_dir(dir).ok()?.flatten().map(|e| e.path()).filter(|p| p.is_dir()).collect();
    subs.sort();
    subs.into_iter().map(|d| d.join(name)).find(|p| p.exists())
}

fn resolve_card(src: &Path, work: &Path) -> Result<PathBuf> {
    let dir = if is_archive(src) {
        let d = work.join("card_data");
        extract(src, &d)?;
        d
    } else if src.is_dir() {
        src.to_path_buf()
    } else if src.is_file() {
        return Ok(crate::rgi_main::abspath(src));
    } else {
        bail!("--card {}: no such file or directory", src.display());
    };
    find_in(&dir, "card.json").map(|p| crate::rgi_main::abspath(&p)).ok_or_else(|| anyhow!("no card.json in {}", src.display()))
}

/// Files `wildcard_annotation` reads (`load` also takes the index).
const VARIANT_FILES: [&str; 5] = [
    "index-for-model-sequences.txt",
    "nucleotide_fasta_protein_homolog_model_variants.fasta",
    "nucleotide_fasta_protein_overexpression_model_variants.fasta",
    "nucleotide_fasta_protein_variant_model_variants.fasta",
    "nucleotide_fasta_rRNA_gene_variant_model_variants.fasta",
];

struct Variants {
    /// holds only the files above, uncompressed (links or decompressed copies)
    dir: PathBuf,
    /// (k, k-mer database, AMR k-mer list), ascending k
    kmers: Vec<(String, PathBuf, PathBuf)>,
}

/// Put `name` from `src` into `dst`: a symlink to the plain file, or a decompressed copy of
/// `name.gz`. Returns the staged path, or None when neither exists.
fn stage(src: &Path, name: &str, dst: &Path) -> Result<Option<PathBuf>> {
    let out = dst.join(name);
    if let Some(p) = find_in(src, name).filter(|p| p.is_file()) {
        let p = crate::rgi_main::abspath(&p);
        if std::os::unix::fs::symlink(&p, &out).is_err() {
            std::fs::copy(&p, &out).with_context(|| format!("cannot copy {}", p.display()))?;
        }
        return Ok(Some(out));
    }
    if let Some(p) = find_in(src, &format!("{name}.gz")).filter(|p| p.is_file()) {
        eprintln!("rrgi db: decompressing {}", p.display());
        let mut r = flate2::read::MultiGzDecoder::new(std::fs::File::open(&p)?);
        let mut w = std::io::BufWriter::new(std::fs::File::create(&out)?);
        std::io::copy(&mut r, &mut w).with_context(|| format!("cannot decompress {}", p.display()))?;
        return Ok(Some(out));
    }
    Ok(None)
}

fn stage_variants(src: &Path, work: &Path, wanted_k: &[String]) -> Result<Variants> {
    let raw = if is_archive(src) {
        let d = work.join("variants_download");
        extract(src, &d)?;
        d
    } else if src.is_dir() {
        src.to_path_buf()
    } else {
        bail!("--variants {}: expected a directory or a .tar.bz2 archive", src.display());
    };
    // k-mer sizes with both a database and an AMR k-mer list (checked before staging anything)
    let mut names: Vec<String> = Vec::new();
    for d in std::iter::once(raw.clone()).chain(
        std::fs::read_dir(&raw)?.flatten().map(|e| e.path()).filter(|p| p.is_dir()),
    ) {
        for e in std::fs::read_dir(&d)?.flatten() {
            names.push(e.file_name().to_string_lossy().into_owned());
        }
    }
    let re_db = regex::Regex::new(r"^(\d+)_kmer_db\.json(\.gz)?$").expect("static regex");
    let mut found: Vec<u64> = names
        .iter()
        .filter_map(|n| re_db.captures(n).map(|c| c[1].to_string()))
        .filter(|k| names.iter().any(|n| n == &format!("all_amr_{k}mers.txt") || n == &format!("all_amr_{k}mers.txt.gz")))
        .filter_map(|k| k.parse().ok())
        .collect();
    found.sort_unstable();
    found.dedup();
    let found: Vec<String> = found.iter().map(|k| k.to_string()).collect();
    for k in wanted_k {
        if !found.contains(k) {
            bail!(
                "no {k}-mer files ({k}_kmer_db.json, all_amr_{k}mers.txt) in {} (found: {})",
                src.display(),
                if found.is_empty() { "none".to_string() } else { found.join(", ") }
            );
        }
    }
    let dir = work.join("card_variants");
    if dir.exists() {
        std::fs::remove_dir_all(&dir)?;
    }
    std::fs::create_dir_all(&dir)?;
    for name in VARIANT_FILES {
        if stage(&raw, name, &dir)?.is_none() && name.starts_with("index") {
            bail!("no {} in {}", name, src.display());
        }
    }
    let mut kmers = Vec::new();
    // default as `rgi auto_load`: the 61-mers; every size found when there are none
    let chosen: Vec<String> = if !wanted_k.is_empty() {
        found.into_iter().filter(|k| wanted_k.contains(k)).collect()
    } else if found.iter().any(|k| k == "61") {
        vec!["61".to_string()]
    } else {
        found
    };
    for k in chosen {
        let db = stage(&raw, &format!("{k}_kmer_db.json"), &dir)?.ok_or_else(|| anyhow!("k-mer database vanished"))?;
        let amr = stage(&raw, &format!("all_amr_{k}mers.txt"), &dir)?.ok_or_else(|| anyhow!("AMR k-mers vanished"))?;
        kmers.push((k, db, amr));
    }
    Ok(Variants { dir, kmers })
}

/// A version such as 4.0.2 in a file or directory name (prevalence-v4.0.2.tar.bz2).
fn version_in_name(p: &Path) -> Option<String> {
    let re = regex::Regex::new(r"(\d+\.\d+\.\d+)").expect("static regex");
    let name = p.file_name()?.to_string_lossy().into_owned();
    re.captures(&name).map(|c| c[1].to_string())
}

/// What `rgi auto_load` does after downloading: card_annotation, wildcard_annotation, clean,
/// load (all annotations, the R&V index and k-mers).
fn fetch_annotate_load(a: &DbArgs, work: &Path) -> Result<()> {
    let (card_src, variants_src, variants_version) = if a.auto {
        let (cv, vv) = dbmanage::get_versions()?;
        eprintln!("rrgi db: latest CARD data v{cv}, Resistomes & Variants v{vv}");
        let card = work.join(format!("broadstreet-v{cv}.tar.bz2"));
        download(&format!("https://card.mcmaster.ca/download/0/broadstreet-v{cv}.tar.bz2"), &card)?;
        let variants = if a.canonical {
            None
        } else {
            let p = work.join(format!("prevalence-v{vv}.tar.bz2"));
            download(&format!("https://card.mcmaster.ca/download/6/prevalence-v{vv}.tar.bz2"), &p)?;
            Some(p)
        };
        (card, variants, Some(vv))
    } else {
        let card = a.card.clone().ok_or_else(|| anyhow!("--card is required"))?;
        (card, a.variants.clone(), a.variants_version.clone())
    };
    if variants_src.is_none() && !a.kmer_size.is_empty() {
        bail!("--kmer_size needs Resistomes & Variants data (--variants or --auto without --canonical)");
    }
    let variants_version = match &variants_src {
        Some(v) => Some(variants_version.or_else(|| version_in_name(v)).ok_or_else(|| {
            anyhow!("cannot tell the Resistomes & Variants version from {}: give --variants_version", v.display())
        })?),
        None => None,
    };

    let card_json = resolve_card(&card_src, work)?;
    let variants = match &variants_src {
        Some(v) => Some(stage_variants(v, work, &a.kmer_size)?),
        None => None,
    };

    eprintln!("rrgi db: writing CARD annotations from {}", card_json.display());
    let cv = dbmanage::card_annotation_to(&card_json, false, work)?;
    if let (Some(v), Some(vv)) = (&variants, &variants_version) {
        eprintln!("rrgi db: writing Resistomes & Variants v{vv} annotations");
        dbmanage::wildcard_annotation_to(&v.dir, vv, work)?;
    }
    dbmanage::clean(a.local_database)?;

    let file = |name: String| Some(work.join(name));
    let mut load = dbmanage::LoadArgs {
        card_json: card_json.clone(),
        card_annotation: file(format!("card_database_v{cv}.fasta")),
        card_annotation_all_models: file(format!("card_database_v{cv}_all.fasta")),
        local_database: a.local_database,
        ..Default::default()
    };
    let mut extra_kmers = Vec::new();
    if let (Some(v), Some(vv)) = (&variants, &variants_version) {
        load.wildcard_annotation = file(format!("wildcard_database_v{vv}.fasta"));
        load.wildcard_annotation_all_models = file(format!("wildcard_database_v{vv}_all.fasta"));
        load.wildcard_index = Some(v.dir.join("index-for-model-sequences.txt"));
        load.wildcard_version = Some(vv.clone());
        let mut ks = v.kmers.clone().into_iter();
        if let Some((k, db, amr)) = ks.next() {
            load.kmer_database = Some(db);
            load.amr_kmers = Some(amr);
            load.kmer_size = Some(k);
        }
        extra_kmers = ks.collect();
    }
    eprintln!("rrgi db: loading");
    dbmanage::load(&load)?;
    // further k-mer sizes: `rgi load --card_json ... --kmer_database ... --amr_kmers ... --kmer_size k`
    for (k, db, amr) in extra_kmers {
        dbmanage::load(&dbmanage::LoadArgs {
            card_json: card_json.clone(),
            kmer_database: Some(db),
            amr_kmers: Some(amr),
            kmer_size: Some(k),
            local_database: a.local_database,
            ..Default::default()
        })?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn classifies_inputs() {
        assert_eq!(classify(b"@r1 1:N:0:1\nACGT\n+\nIIII\n"), Some(InputKind::Reads));
        assert_eq!(classify(b"\n>c1 x\nACGTNNACGTRACGTACGTA\nacgtacgt\n"), Some(InputKind::Contig));
        assert_eq!(classify(b">p1\nMSKIVKIGNTRAQLLELAEK*\n"), Some(InputKind::Protein));
        assert_eq!(classify(b">empty\n"), None);
        assert_eq!(classify(b"LOCUS x\n"), None);
        assert_eq!(classify(b""), None);
    }

    #[test]
    fn versions_from_names() {
        assert_eq!(version_in_name(Path::new("/x/prevalence-v4.0.2.tar.bz2")).as_deref(), Some("4.0.2"));
        assert_eq!(version_in_name(Path::new("card_variants")), None);
    }
}
