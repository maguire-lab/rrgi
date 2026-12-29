//! `rgi bwt`: align reads to CARD (and optionally Resistomes & Variants) references with KMA
//! and write the allele / gene level reports (port of `app/BWT.py`).
//!
//! Every external step is the same shell command RGI runs, so the intermediate files are the
//! same; the report generation is re-implemented. Per-reference summaries are reported in
//! reference order (RGI reports them in thread completion order, which varies run to run).

use crate::py::{float_repr, format_fixed, py_float, py_int_i64, py_isdigit, py_split_ws, py_strip, sorted_casefold, Dict, Val};
use crate::pycsv::{universal_newlines, Cell, CsvReader, CsvWriter};
use crate::seqio::{parse_fasta_str, translate11_str};
use crate::settings::{cpu_count, locations, ps as s, run_shell_checked as shell_checked, run_shell_ignored as system};
use crate::{info, warning};
use anyhow::{anyhow, bail, Context, Result};
use clap::Args;
use indexmap::IndexMap;
use std::collections::{HashMap, HashSet};
use std::io::{BufRead, BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::process::Command;

#[derive(Args)]
pub struct BwtArgs {
    /// raw read one (qc and trimmed)
    #[arg(short = '1', long = "read_one", required = true)]
    pub read_one: String,
    /// raw read two (qc and trimmed)
    #[arg(short = '2', long = "read_two")]
    pub read_two: Option<String>,
    /// select read aligner (default=kma); rrgi supports kma only
    #[arg(short = 'a', long = "aligner", default_value = "kma", value_parser = ["kma", "bowtie2", "bwa"])]
    pub aligner: String,
    /// number of threads (CPUs) to use
    #[arg(short = 'n', long = "threads", default_value_t = cpu_count())]
    pub threads: usize,
    /// name of output filename(s)
    #[arg(short = 'o', long = "output_file", required = true)]
    pub output_file: String,
    /// debug mode (default=False)
    #[arg(long)]
    pub debug: bool,
    /// removes temporary files (default=False)
    #[arg(long)]
    pub clean: bool,
    /// use local database (default: uses database in executable directory)
    #[arg(long = "local")]
    pub local_database: bool,
    /// include wildcard (default=False)
    #[arg(long = "include_wildcard")]
    pub include_wildcard: bool,
    /// include protein variant, rRNA variant, knockout, and protein overexpression models (default=False)
    #[arg(long = "include_other_models")]
    pub include_other_models: bool,
    /// include baits (not supported by rrgi)
    #[arg(long = "include_baits")]
    pub include_baits: bool,
    /// filter reads based on MAPQ score (accepted, unused, as in RGI)
    #[arg(long)]
    pub mapq: Option<String>,
    /// filter reads based on mapped reads (accepted, unused, as in RGI)
    #[arg(long)]
    pub mapped: Option<String>,
    /// filter reads based on coverage of reference sequence (accepted, unused, as in RGI)
    #[arg(long)]
    pub coverage: Option<String>,
}

struct Paths {
    sam: PathBuf,
    bam: PathBuf,
    sorted: PathBuf,
    len100: PathBuf,
    overall: PathBuf,
    artifacts: PathBuf,
    reference_stats: PathBuf,
    tab: PathBuf,
    seqs: PathBuf,
    cov: PathBuf,
    cov_all: PathBuf,
    cov_summary: PathBuf,
    species: PathBuf,
    allele_json: PathBuf,
    allele_tab: PathBuf,
    gene_tab: PathBuf,
}

impl Paths {
    fn new(wd: &Path, out: &str) -> Paths {
        let p = |suffix: &str| wd.join(format!("{out}{suffix}"));
        Paths {
            sam: p(".temp.sam"),
            bam: p(".temp.bam"),
            sorted: p(".sorted.temp.bam"),
            len100: p(".sorted.length_100.bam"),
            overall: p(".overall_mapping_stats.txt"),
            artifacts: p(".artifacts_mapping_stats.txt"),
            reference_stats: p(".reference_mapping_stats.txt"),
            tab: p(".temp.txt"),
            seqs: p(".seqs.temp.txt"),
            cov: p(".coverage.temp.txt"),
            cov_all: p(".coverage_all_positions.temp.txt"),
            cov_summary: p(".coverage_all_positions.summary.temp.txt"),
            species: p(".model_species_data_type.temp.txt"),
            allele_json: p(".allele_mapping_data.json"),
            allele_tab: p(".allele_mapping_data.txt"),
            gene_tab: p(".gene_mapping_data.txt"),
        }
    }
}

struct Bwt {
    a: BwtArgs,
    data: PathBuf,
    reference: PathBuf,
    index_kma: PathBuf,
    wd: PathBuf,
    p: Paths,
}

pub fn run(a: BwtArgs) -> Result<()> {
    if a.aligner != "kma" {
        bail!("aligner '{}' is not supported by rrgi: only kma is implemented", a.aligner);
    }
    if a.include_baits {
        bail!("--include_baits is not supported by rrgi");
    }
    let t0 = std::time::Instant::now();
    let (db, data) = locations(a.local_database);
    let name = match (a.include_wildcard, a.include_other_models) {
        (true, false) => "card_wildcard_reference",
        (false, true) => "card_reference_all",
        (true, true) => "card_wildcard_reference_all",
        (false, false) => "card_reference",
    };
    let reference = data.join(format!("{name}.fasta"));
    let index_kma = db.join("bwt").join(name).join("kma");
    let wd = std::env::current_dir()?;
    let p = Paths::new(&wd, &a.output_file);
    let b = Bwt { a, data, reference, index_kma, wd, p };
    b.run()?;
    info!("Total Time: {} seconds", format_fixed(t0.elapsed().as_secs_f64(), 3));
    Ok(())
}

impl Bwt {
    fn run(&self) -> Result<()> {
        let t = self.a.threads;
        let p = &self.p;
        info!("align using kma");
        self.check_index()?;
        let cmd = match &self.a.read_two {
            None => format!(
                "kma -mem_mode -ex_mode -1t1 -vcf -int {} -t {} -t_db {} -o {}.temp -sam > {}",
                self.a.read_one,
                t,
                s(&self.index_kma),
                s(&p.sam),
                s(&p.sam)
            ),
            Some(r2) => format!(
                "kma -mem_mode -ex_mode -1t1 -vcf -ipe {} {} -t {} -t_db {} -o {}.temp -sam > {}",
                self.a.read_one,
                r2,
                t,
                s(&self.index_kma),
                s(&p.sam),
                s(&p.sam)
            ),
        };
        system(&cmd)?;
        info!("convert SAM file to BAM file");
        system(&format!(
            "samtools fixmate --verbosity 0 -z all --threads {} -m {} -O bam {}",
            t,
            s(&p.sam),
            s(&p.bam)
        ))?;
        info!("sort BAM file");
        system(&format!(
            "samtools sort --threads {} -T {}.sorted -o {} {}",
            t,
            self.a.output_file,
            s(&p.sorted),
            s(&p.bam)
        ))?;
        system(&format!("samtools index {}", s(&p.sorted)))?;
        info!("only extract alignment of specific length");
        Command::new("bamtools")
            .args(["filter", "-in", &s(&p.sorted), "-out", &s(&p.len100)])
            .status()
            .context("failed to run `bamtools` (is it installed and on PATH?)")?;
        system(&format!("samtools index {}", s(&p.len100)))?;
        info!("pull aligned");
        shell_checked(&format!("samtools idxstats {} > {}", s(&p.len100), s(&p.tab)))?;
        info!("pull qname, rname and sequence");
        shell_checked(&format!(
            "samtools view --threads {} {} | cut -f 1,2,3,4,5,7 | sort -s -n -k 1,1 > {}",
            t,
            s(&p.len100),
            s(&p.seqs)
        ))?;
        let alignments = self.preload_alignments()?;
        info!("get coverage");
        shell_checked(&format!("samtools depth {} > {}", s(&p.len100), s(&p.cov)))?;
        info!("get coverage for all positions");
        shell_checked(&format!("bedtools genomecov -ibam {} > {}", s(&p.len100), s(&p.cov_all)))?;
        shell_checked(&format!(
            "cat {} | awk '$2 > 0' | cut -f1,3,4,5 > {}",
            s(&p.cov_all),
            s(&p.cov_summary)
        ))?;
        info!("get summary");
        self.get_summary(&alignments)?;
        info!("get statistics");
        self.get_stats()?;
        self.clean_files()
    }

    /// `check_index`: build the KMA index unless all four index files exist.
    fn check_index(&self) -> Result<()> {
        let parent = self.index_kma.parent().unwrap_or(Path::new("."));
        let files: HashSet<String> = crate::dbmanage::glob_star(parent)
            .iter()
            .filter_map(|f| f.file_name().map(|n| n.to_string_lossy().into_owned()))
            .collect();
        if ["kma.comp.b", "kma.length.b", "kma.seq.b", "kma.name"].iter().all(|f| files.contains(*f)) {
            info!("index already exists for reference: {} using aligner: kma", s(&self.reference));
            return Ok(());
        }
        info!("create index for reference: {} using aligner: kma ", s(&self.reference));
        if !self.index_kma.exists() {
            std::fs::create_dir_all(&self.index_kma)
                .with_context(|| format!("cannot create {}", self.index_kma.display()))?;
        }
        system(&format!("kma index -i {} -o {}", s(&self.reference), s(&self.index_kma)))
    }

    fn preload_alignments(&self) -> Result<HashMap<String, Vec<[String; 6]>>> {
        let text = read_text(&self.p.seqs)?;
        let mut out: HashMap<String, Vec<[String; 6]>> = HashMap::new();
        for row in CsvReader::new(&text, '\t', '|') {
            let row = row?;
            if row.len() < 6 {
                bail!("IndexError: list index out of range ({})", self.p.seqs.display());
            }
            let rec = [row[0].clone(), row[1].clone(), row[2].clone(), row[3].clone(), row[4].clone(), row[5].clone()];
            out.entry(row[2].clone()).or_default().push(rec);
        }
        Ok(out)
    }

    /// `get_reads_count`: idxstats rows with mapped reads, and the reference stats file.
    fn get_reads_count(&self) -> Result<IndexMap<String, [String; 3]>> {
        let text = read_text(&self.p.tab)?;
        let mut seqs: IndexMap<String, [String; 3]> = IndexMap::new();
        for row in CsvReader::new(&text, '\t', '|') {
            let row = row?;
            let field = |i: usize| row.get(i).ok_or_else(|| anyhow!("IndexError: list index out of range"));
            let mapped = pyint(field(2)?)?;
            if mapped > 0 {
                let unmapped = pyint(field(3)?)?;
                seqs.insert(
                    field(0)?.clone(),
                    [field(2)?.clone(), field(3)?.clone(), (mapped + unmapped).to_string()],
                );
            }
        }
        let mut f = std::fs::File::create(&self.p.reference_stats)?;
        write!(
            f,
            "**********************************************\nStats for Reference: \n**********************************************\n\nhow many reference terms (or ARO terms): {}\n\n",
            seqs.len()
        )?;
        Ok(seqs)
    }

    fn get_stats(&self) -> Result<()> {
        shell_checked(&format!("bamtools stats -in {} > {}", s(&self.p.len100), s(&self.p.overall)))?;
        std::fs::write(
            &self.p.artifacts,
            "**********************************************\nStats for Artifacts: \n**********************************************\n\n",
        )?;
        shell_checked(&format!("samtools flagstat {} >> {}", s(&self.p.len100), s(&self.p.artifacts)))
    }

    fn clean_files(&self) -> Result<()> {
        if !self.a.clean {
            info!("Clean up skipped.");
            return Ok(());
        }
        let out = &self.a.output_file;
        let base = Path::new(out).file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
        self.clean_directory(&self.wd, &base)?;
        let d = Path::new(out).parent().map(|d| d.to_path_buf()).unwrap_or_default();
        self.clean_directory(&d, &base)
    }

    /// Remove every file whose path (as `glob` spells it) contains the output basename and ".temp".
    fn clean_directory(&self, dir: &Path, base: &str) -> Result<()> {
        let listing = if dir.as_os_str().is_empty() { list_dir(Path::new("."), true) } else { list_dir(dir, false) };
        for f in listing {
            let fs = s(&f);
            if fs.contains(base) && fs.contains(".temp") && f.is_file() {
                info!("Removed file: {}", fs);
                std::fs::remove_file(&f).with_context(|| format!("cannot remove {fs}"))?;
            }
        }
        Ok(())
    }
}

/// `glob.glob(os.path.join(dir, "*"))`; with `relative`, names are reported without a directory
/// (`glob.glob("*")`).
fn list_dir(dir: &Path, relative: bool) -> Vec<PathBuf> {
    crate::dbmanage::glob_star(dir)
        .into_iter()
        .map(|p| if relative { PathBuf::from(p.file_name().unwrap_or_default()) } else { p })
        .collect()
}

fn read_text(path: &Path) -> Result<String> {
    crate::pycsv::read_text(path).with_context(|| format!("cannot read {}", path.display()))
}

fn pyint(x: &str) -> Result<i64> {
    py_int_i64(x).ok_or_else(|| anyhow!("ValueError: invalid literal for int() with base 10: '{x}'"))
}

fn pyfloat(x: &str) -> Result<f64> {
    py_float(x).ok_or_else(|| anyhow!("ValueError: could not convert string to float: '{x}'"))
}

/// Python 3.11 `sum(map(float, xs))`: a plain left fold.
fn sum_floats(xs: &[String]) -> Result<f64> {
    let mut acc = 0.0f64;
    for x in xs {
        acc += pyfloat(x)?;
    }
    Ok(acc)
}

// ------------------------------------------------------------------ card.json model details

struct ModelInfo {
    aro_accession: Val,
    model_name: Val,
    model_type: Val,
    categories: IndexMap<String, Vec<String>>,
    taxon: Vec<String>,
}

/// `get_model_details`: (models by model_id, model_id by ARO accession).
fn get_model_details(data: &Path) -> Result<(HashMap<String, ModelInfo>, HashMap<String, String>)> {
    let card = crate::pyjson::load_file(&data.join("card.json")).map_err(|e| {
        crate::error!("{}", e);
        e
    })?;
    let card = card.as_dict().ok_or_else(|| anyhow!("card.json is not a JSON object"))?;
    let mut models = HashMap::new();
    let mut by_accession = HashMap::new();
    for (i, m) in card {
        if !py_isdigit(i) {
            continue;
        }
        let mut taxon: Vec<String> = Vec::new();
        if let Some(ms) = m.get("model_sequences") {
            let seqs = crate::py::item(ms, "sequence")?;
            for (_, sq) in seqs.as_dict().ok_or_else(|| anyhow!("TypeError: sequence is not a dict"))? {
                let name = crate::py::path(sq, &["NCBI_taxonomy", "NCBI_taxonomy_name"])?;
                let name = crate::py::as_str_req(name)?;
                let taxa = py_split_ws(name).into_iter().take(2).collect::<Vec<_>>().join(" ");
                if !taxon.contains(&taxa) {
                    taxon.push(taxa);
                }
            }
        }
        let mut categories: IndexMap<String, Vec<String>> = IndexMap::new();
        let cats = crate::py::item(m, "ARO_category")?;
        for (_, c) in cats.as_dict().ok_or_else(|| anyhow!("TypeError: ARO_category is not a dict"))? {
            let class = crate::py::as_str_req(crate::py::item(c, "category_aro_class_name")?)?.to_string();
            let name = crate::py::as_str_req(crate::py::item(c, "category_aro_name")?)?.to_string();
            let list = categories.entry(class).or_default();
            if !list.contains(&name) {
                list.push(name);
            }
        }
        let model_id = crate::py::item(m, "model_id")?.py_str();
        let aro_accession = crate::py::item(m, "ARO_accession")?.clone();
        let info = ModelInfo {
            aro_accession: aro_accession.clone(),
            model_name: crate::py::item(m, "model_name")?.clone(),
            model_type: crate::py::item(m, "model_type")?.clone(),
            categories,
            taxon,
        };
        by_accession.insert(aro_accession.py_str(), model_id.clone());
        models.insert(model_id, info);
    }
    Ok((models, by_accession))
}

/// `get_model_id`; `Err` is fatal (raised outside RGI's try block).
fn get_model_id(by_accession: &HashMap<String, String>, hit: &str, warn: bool) -> Result<String> {
    let parts: Vec<&str> = hit.split('|').collect();
    if hit.starts_with("Prevalence_Sequence_ID") || hit.starts_with("ARO:") {
        let f = parts.get(1).ok_or_else(|| anyhow!("IndexError: list index out of range ({hit})"))?;
        let sub: Vec<&str> = f.split(':').collect();
        return Ok(sub.get(1).ok_or_else(|| anyhow!("IndexError: list index out of range ({hit})"))?.to_string());
    }
    let f = parts.get(4).ok_or_else(|| anyhow!("IndexError: list index out of range ({hit})"))?;
    let sub: Vec<&str> = f.split(':').collect();
    let accession = sub.get(1).ok_or_else(|| anyhow!("IndexError: list index out of range ({hit})"))?;
    match by_accession.get(*accession) {
        Some(m) => Ok(m.clone()),
        None => {
            if warn {
                warning!("missing aro accession: {} for alignment {} -> '{}'", accession, hit, accession);
            }
            Ok(String::new())
        }
    }
}

// ------------------------------------------------------------------ R&V index

struct VarEntry {
    data_type: String,
    rgi_criteria: String,
    percent_identity: String,
    species_name: String,
}

/// model_id -> prevalence_sequence_id -> accession -> entry (insertion ordered).
type Variants = HashMap<String, IndexMap<String, IndexMap<String, VarEntry>>>;

const PANDAS_NA: [&str; 19] = [
    "", "#N/A", "#N/A N/A", "#NA", "-1.#IND", "-1.#QNAN", "-NaN", "-nan", "1.#IND", "1.#QNAN", "<NA>", "N/A", "NA",
    "NULL", "NaN", "None", "n/a", "nan", "null",
];

fn na_str(x: &str) -> &str {
    if PANDAS_NA.contains(&x) {
        ""
    } else {
        x
    }
}

/// pandas' `astype(int)` of a column read with `assume_missing=True` (float64).
fn pandas_int(x: &str) -> Result<String> {
    if PANDAS_NA.contains(&x) {
        bail!("IntCastingNaNError: Cannot convert non-finite values (NA or inf) to integer");
    }
    let f = py_float(x).ok_or_else(|| anyhow!("ValueError: could not convert string to float: '{x}'"))?;
    if !f.is_finite() {
        bail!("IntCastingNaNError: Cannot convert non-finite values (NA or inf) to integer");
    }
    Ok(format!("{}", f.trunc() as i64))
}

fn pandas_float(x: &str) -> String {
    if PANDAS_NA.contains(&x) {
        return String::new();
    }
    match py_float(x) {
        Some(f) if f.is_nan() => String::new(),
        Some(f) if f.is_infinite() => (if f > 0.0 { "inf" } else { "-inf" }).to_string(),
        Some(f) => float_repr(f),
        None => x.to_string(),
    }
}

/// `get_variant_details`: RGI rewrites seven columns of the R&V index with dask
/// (`{out}.model_species_data_type.temp.txt`) and loads all of it; this streams the index,
/// writes the same file and keeps only the models in `needed`.
fn get_variant_details(index: &Path, out: &Path, needed: &HashSet<String>) -> Result<Variants> {
    let f = std::fs::File::open(index).with_context(|| format!("cannot read {}", index.display()))?;
    let mut rd = std::io::BufReader::with_capacity(1 << 20, f);
    let mut w = BufWriter::with_capacity(1 << 20, std::fs::File::create(out)?);
    let cols = [
        "prevalence_sequence_id",
        "model_id",
        "species_name",
        "ncbi_accession",
        "data_type",
        "rgi_criteria",
        "percent_identity",
    ];
    let mut header = String::new();
    rd.read_line(&mut header)?;
    let header: Vec<String> = header.trim_end_matches(['\n', '\r']).split('\t').map(|x| x.to_string()).collect();
    let mut idx = Vec::new();
    for c in cols {
        match header.iter().position(|h| h == c) {
            Some(i) => idx.push(i),
            None => bail!("ValueError: Usecols do not match columns, columns expected but not found: ['{c}']"),
        }
    }
    // usecols keeps file order
    let mut order: Vec<(usize, &str)> = idx.iter().copied().zip(cols.iter().copied()).collect();
    order.sort();
    if order.iter().map(|o| o.1).collect::<Vec<_>>() != cols {
        bail!("R&V index columns are not in the order RGI expects");
    }
    let mut variants: Variants = HashMap::new();
    let mut add = |row: [String; 7]| {
        if !needed.contains(&row[1]) {
            return;
        }
        let [pid, mid, species, acc, dtype, crit, pi] = row;
        variants.entry(mid).or_default().entry(pid).or_default().insert(
            acc,
            VarEntry { data_type: dtype, rgi_criteria: crit, percent_identity: pi, species_name: species },
        );
    };
    writeln!(w, "{}", cols.join("\t"))?;
    // the header line is read back as a row too
    add(cols.map(|c| c.to_string()));
    let mut line = String::new();
    loop {
        line.clear();
        if rd.read_line(&mut line)? == 0 {
            break;
        }
        let l = line.trim_end_matches(['\n', '\r']);
        let fields: Vec<&str> = l.split('\t').collect();
        let get = |i: usize| fields.get(i).copied().unwrap_or("");
        let row = [
            pandas_int(get(idx[0]))?,
            pandas_int(get(idx[1]))?,
            na_str(get(idx[2])).to_string(),
            na_str(get(idx[3])).to_string(),
            na_str(get(idx[4])).to_string(),
            na_str(get(idx[5])).to_string(),
            pandas_float(get(idx[6])),
        ];
        writeln!(w, "{}", row.join("\t"))?;
        add(row);
    }
    w.flush()?;
    Ok(variants)
}

// ------------------------------------------------------------------ KMA outputs

fn read_gz_text(path: &Path) -> Result<String> {
    let f = std::fs::File::open(path).with_context(|| format!("cannot read {}", path.display()))?;
    let mut bytes = Vec::new();
    flate2::read::MultiGzDecoder::new(std::io::BufReader::new(f)).read_to_end(&mut bytes)?;
    let text = String::from_utf8(bytes).map_err(|e| anyhow!("{}: {}", path.display(), e))?;
    Ok(universal_newlines(&text).into_owned())
}

/// `get_mutation_details`: template -> ["{REF}{POS}{ALT}", ...] from KMA's VCF.
fn get_mutation_details(path: &Path) -> Result<HashMap<String, Vec<String>>> {
    let text = read_gz_text(path)?;
    let mut out: HashMap<String, Vec<String>> = HashMap::new();
    for row in CsvReader::new(&text, '\t', '"') {
        let row = row?;
        let first = row.first().ok_or_else(|| anyhow!("IndexError: list index out of range"))?;
        if first.contains('#') {
            continue;
        }
        if row.len() < 5 {
            bail!("IndexError: list index out of range ({})", path.display());
        }
        out.entry(first.clone())
            .or_default()
            .push(format!("{}{}{}", py_strip(&row[3]), py_strip(&row[1]), py_strip(&row[4])));
    }
    Ok(out)
}

/// `get_read_coverage`: template -> depth column of KMA's .res file.
fn get_read_coverage(path: &Path) -> Result<HashMap<String, String>> {
    let text = read_text(path)?;
    let mut out = HashMap::new();
    for row in CsvReader::new(&text, '\t', '"') {
        let row = row?;
        let first = row.first().ok_or_else(|| anyhow!("IndexError: list index out of range"))?;
        if first != "#Template" {
            let depth = row.get(8).ok_or_else(|| anyhow!("IndexError: list index out of range"))?;
            out.insert(first.clone(), py_strip(depth).to_string());
        }
    }
    Ok(out)
}

/// `SeqIO.to_dict(SeqIO.parse(fsa, "fasta"))`.
fn get_consensus_sequence(path: &Path) -> Result<HashMap<String, String>> {
    let text = std::fs::read(path).with_context(|| format!("cannot read {}", path.display()))?;
    let text = String::from_utf8(text).map_err(|e| anyhow!("{}: {}", path.display(), e))?;
    let mut out = HashMap::new();
    for r in parse_fasta_str(&universal_newlines(&text)) {
        if out.contains_key(&r.id) {
            bail!("ValueError: Duplicate key '{}'", r.id);
        }
        out.insert(r.id, r.seq);
    }
    Ok(out)
}

// ------------------------------------------------------------------ per-reference summary

struct AlleleRec {
    id: String,
    cvterm_name: Val,
    aro_accession: Val,
    model_type: Val,
    database: &'static str,
    reference_allele_source: String,
    observed_in_genomes: String,
    observed_in_plasmids: String,
    observed_in_pathogens: Vec<String>,
    range: f64,
    reads: [String; 3],
    alignments: Vec<[String; 6]>,
    mapq_average: String,
    mate_pair: Vec<String>,
    pct_covered: String,
    pct_uncovered: String,
    len_covered: i64,
    len_uncovered: i64,
    length: i64,
    resistomes: IndexMap<String, Vec<String>>,
    depth: String,
    snps: String,
    cons_dna: String,
    cons_prot: String,
}

enum Summ {
    /// the summary raised: `None` in the JSON report
    Null,
    /// too few reads for a consensus: `{}` in the JSON report
    Empty,
    Rec(Box<AlleleRec>),
}

struct Inputs<'a> {
    models: &'a HashMap<String, ModelInfo>,
    by_accession: &'a HashMap<String, String>,
    variants: &'a Variants,
    reads: &'a IndexMap<String, [String; 3]>,
    alignments: &'a HashMap<String, Vec<[String; 6]>>,
    coverage: &'a Coverage,
    mutation: &'a HashMap<String, Vec<String>>,
    read_coverage: &'a HashMap<String, String>,
    consensus: &'a HashMap<String, String>,
}

/// Rows of `{out}.coverage_all_positions.summary.temp.txt` (name, bases, length, fraction).
struct Coverage {
    rows: HashMap<String, Vec<(String, String)>>,
    has_empty_row: bool,
}

impl Coverage {
    fn load(path: &Path) -> Result<Coverage> {
        let text = read_text(path)?;
        let mut rows: HashMap<String, Vec<(String, String)>> = HashMap::new();
        let mut has_empty_row = false;
        for row in CsvReader::new(&text, '\t', '|') {
            let row = row?;
            match row.first() {
                None => has_empty_row = true,
                Some(name) => rows
                    .entry(name.clone())
                    .or_default()
                    .push((row.get(1).cloned().unwrap_or_default(), row.get(2).cloned().unwrap_or_default())),
            }
        }
        Ok(Coverage { rows, has_empty_row })
    }

    /// `get_coverage_details`: (covered, uncovered, length).
    fn details(&self, hit: &str) -> Result<(i64, i64, i64)> {
        if self.has_empty_row {
            bail!("IndexError: list index out of range (empty row in coverage summary)");
        }
        let (mut covered, mut length) = (0i64, 0i64);
        for (bases, len) in self.rows.get(hit).map(|v| v.as_slice()).unwrap_or(&[]) {
            covered += pyint(bases)?;
            length = pyint(len)?;
        }
        Ok((covered, length - covered, length))
    }
}

/// Python `str` slicing `s[:-1]` (by code point).
fn drop_last_char(s: &str) -> String {
    let mut c = s.chars();
    c.next_back();
    c.as_str().to_string()
}

/// The `kma` block of `summary`: consensus DNA/protein, depth and SNPs; `None` = `return {}`.
fn kma_details(hit: &str, inp: &Inputs) -> Option<(String, String, String, String)> {
    let dna = inp.consensus.get(hit)?.clone();
    let mut input = dna.clone();
    let trailing = input.chars().count() % 3;
    if trailing == 1 {
        input.push_str("NN");
    } else if trailing == 2 {
        input.push('N');
    }
    let mut prot = match translate11_str(&input, true) {
        Ok(p) => p,
        Err(_) => translate11_str(&input, false).ok()?,
    };
    if trailing != 0 {
        prot = drop_last_char(&prot);
    }
    let depth = inp.read_coverage.get(hit).cloned().unwrap_or_default();
    let snps = inp.mutation.get(hit).filter(|m| !m.is_empty()).map(|m| m.join("; ")).unwrap_or_default();
    Some((dna, prot, depth, snps))
}

/// `summary(alignment_hit, ...)`. `Err` = exception outside RGI's try block (fatal).
fn summary(hit: &str, inp: &Inputs) -> Result<Summ> {
    let (covered, uncovered, length) = inp.coverage.details(hit)?;
    let model_id = get_model_id(inp.by_accession, hit, true)?;
    let fail = |e: String| {
        warning!("missing model with id : {}, Exception: {}", model_id, e);
        Ok(Summ::Null)
    };
    let model = inp.models.get(&model_id);
    let alignments: Vec<[String; 6]> = inp.alignments.get(hit).cloned().unwrap_or_default();
    let mut mapq_sum: i64 = 0;
    let mut mate_pair: Vec<String> = Vec::new();
    for a in &alignments {
        match py_int_i64(&a[4]) {
            Some(q) => mapq_sum += q,
            None => return fail(format!("invalid literal for int() with base 10: '{}'", a[4])),
        }
        if a[5] != "=" && !mate_pair.contains(&a[5]) {
            let Some(m) = model else { return fail(format!("'{model_id}'")) };
            if !a[5].contains(&format!("ARO:{}", m.aro_accession.py_str())) {
                mate_pair.push(a[5].clone());
            }
        }
    }
    let mapq_average = if alignments.is_empty() { 0.0 } else { mapq_sum as f64 / alignments.len() as f64 };

    let mut observed_in_genomes = "no data".to_string();
    let mut observed_in_plasmids = "no data".to_string();
    let mut percent_identity = 0.0f64;
    let mut observed_in_pathogens: Vec<String>;
    let mut database = "CARD";
    let mut reference_allele_source = "CARD curation".to_string();
    let mut rv_model = false;
    if hit.contains("Prevalence_Sequence_ID") {
        database = "Resistomes & Variants";
        if let Some(by_prev) = inp.variants.get(&model_id) {
            rv_model = true;
            observed_in_pathogens = Vec::new();
            let mut observed_data_types: Vec<String> = Vec::new();
            let prevalence_sequence_id = hit.split('|').next().unwrap_or("").rsplit(':').next().unwrap_or("").to_string();
            let mut accession_last = String::new();
            // RGI repeats this body once per prevalence sequence of the model; every repeat
            // after the first only re-appends species names containing '"' (the membership
            // test sees the quoted name, the list holds it with quotes removed).
            let Some(accs) = by_prev.get(&prevalence_sequence_id) else {
                return fail(format!("'{prevalence_sequence_id}'"));
            };
            observed_in_genomes = "NO".to_string();
            observed_in_plasmids = "NO".to_string();
            let mut quoted: Vec<String> = Vec::new();
            for (acc, e) in accs {
                accession_last = acc.clone();
                if !observed_data_types.contains(&e.data_type) {
                    observed_data_types.push(e.data_type.clone());
                }
                if !observed_in_pathogens.contains(&e.species_name) {
                    let stripped = e.species_name.replace('"', "");
                    if e.species_name.contains('"') {
                        quoted.push(stripped.clone());
                    }
                    observed_in_pathogens.push(stripped);
                }
            }
            for _ in 1..by_prev.len() {
                observed_in_pathogens.extend(quoted.iter().cloned());
            }
            if observed_data_types.iter().any(|d| d == "ncbi_chromosome") {
                observed_in_genomes = "YES".to_string();
            }
            if observed_data_types.iter().any(|d| d == "ncbi_plasmid") {
                observed_in_plasmids = "YES".to_string();
            }
            match accs.get(&accession_last) {
                Some(e) => {
                    reference_allele_source =
                        format!("In silico {} {}% identity", e.rgi_criteria, e.percent_identity);
                    match py_float(&e.percent_identity) {
                        Some(f) => percent_identity = f,
                        None => {
                            reference_allele_source = String::new();
                            warning!(
                                "missing key with Prev_id: {}, Exception: could not convert string to float: '{}', Database: {} for model_id: {}",
                                prevalence_sequence_id, e.percent_identity, database, model_id
                            );
                        }
                    }
                }
                None => {
                    reference_allele_source = String::new();
                    warning!(
                        "missing key with Prev_id: {}, Exception: '{}', Database: {} for model_id: {}",
                        prevalence_sequence_id, accession_last, database, model_id
                    );
                }
            }
        } else {
            observed_in_pathogens = Vec::new();
        }
    } else {
        observed_in_pathogens = Vec::new();
    }
    let Some(m) = model else { return fail(format!("'{model_id}'")) };
    if !rv_model {
        observed_in_pathogens = m.taxon.clone();
        percent_identity = 100.0;
    }
    let mut resistomes = m.categories.clone();
    for k in ["AMR Gene Family", "Drug Class", "Resistance Mechanism"] {
        resistomes.entry(k.to_string()).or_default();
    }

    let Some((mut cons_dna, mut cons_prot, depth, mut snps)) = kma_details(hit, inp) else {
        warning!("model with id : {}, has few mapped reads to make consensus sequence skipping", model_id);
        return Ok(Summ::Empty);
    };
    let d = py_strip(&depth);
    let depth_val = if d.is_empty() {
        0.0
    } else {
        match py_float(d) {
            Some(v) => v,
            None => return fail(format!("could not convert string to float: '{d}'")),
        }
    };
    if depth_val < 5.0 {
        snps.clear();
        cons_dna.clear();
        cons_prot.clear();
    }
    if length == 0 {
        return fail("division by zero".to_string());
    }
    let reads = inp.reads.get(hit).cloned().unwrap_or_default();
    Ok(Summ::Rec(Box::new(AlleleRec {
        id: hit.to_string(),
        cvterm_name: m.model_name.clone(),
        aro_accession: m.aro_accession.clone(),
        model_type: m.model_type.clone(),
        database,
        reference_allele_source,
        observed_in_genomes,
        observed_in_plasmids,
        observed_in_pathogens,
        range: percent_identity,
        reads,
        alignments,
        mapq_average: format_fixed(mapq_average, 2),
        mate_pair,
        pct_covered: format_fixed((covered as f64 / length as f64) * 100.0, 2),
        pct_uncovered: format_fixed((uncovered as f64 / length as f64) * 100.0, 2),
        len_covered: covered,
        len_uncovered: uncovered,
        length,
        resistomes,
        depth,
        snps,
        cons_dna,
        cons_prot,
    })))
}

fn strs(v: &[String]) -> Val {
    Val::List(v.iter().map(|x| Val::s(x.clone())).collect())
}

fn dict(items: Vec<(&str, Val)>) -> Val {
    let mut d = Dict::new();
    for (k, v) in items {
        d.insert(k.to_string(), v);
    }
    Val::Dict(d)
}

impl AlleleRec {
    fn to_val(&self) -> Val {
        let alignments = self
            .alignments
            .iter()
            .map(|a| {
                dict(vec![
                    ("qname", Val::s(a[0].clone())),
                    ("flag", Val::s(a[1].clone())),
                    ("rname", Val::s(a[2].clone())),
                    ("pos", Val::s(a[3].clone())),
                    ("mapq", Val::s(a[4].clone())),
                    ("mrnm", Val::s(a[5].clone())),
                ])
            })
            .collect();
        let mut res = Dict::new();
        for (k, v) in &self.resistomes {
            res.insert(k.clone(), strs(v));
        }
        dict(vec![
            ("id", Val::s(self.id.clone())),
            ("cvterm_name", self.cvterm_name.clone()),
            ("aro_accession", self.aro_accession.clone()),
            ("model_type", self.model_type.clone()),
            ("database", Val::s(self.database)),
            ("reference_allele_source", Val::s(self.reference_allele_source.clone())),
            ("observed_in_genomes", Val::s(self.observed_in_genomes.clone())),
            ("observed_in_plasmids", Val::s(self.observed_in_plasmids.clone())),
            ("observed_in_pathogens", strs(&self.observed_in_pathogens)),
            ("range_of_reference_allele_source", Val::Float(self.range)),
            (
                "reads",
                dict(vec![
                    ("mapped", Val::s(self.reads[0].clone())),
                    ("unmapped", Val::s(self.reads[1].clone())),
                    ("all", Val::s(self.reads[2].clone())),
                ]),
            ),
            ("alignments", Val::List(alignments)),
            ("mapq_average", Val::s(self.mapq_average.clone())),
            ("number_of_mapped_baits", Val::Int(0)),
            ("number_of_mapped_baits_with_reads", Val::Int(0)),
            ("average_bait_coverage", Val::Int(0)),
            ("bait_coverage_coefficient_of_variation", Val::Int(0)),
            ("mate_pair", strs(&self.mate_pair)),
            (
                "percent_coverage",
                dict(vec![
                    ("covered", Val::s(self.pct_covered.clone())),
                    ("uncovered", Val::s(self.pct_uncovered.clone())),
                ]),
            ),
            (
                "length_coverage",
                dict(vec![
                    ("covered", Val::s(self.len_covered.to_string())),
                    ("uncovered", Val::s(self.len_uncovered.to_string())),
                ]),
            ),
            ("reference", dict(vec![("sequence_length", Val::s(self.length.to_string()))])),
            ("mutation", Val::s("N/A")),
            ("resistomes", Val::Dict(res)),
            ("predicted_pathogen", Val::s("N/A")),
            ("depth", Val::s(self.depth.clone())),
            ("snps", Val::s(self.snps.clone())),
            ("consensus_sequence_dna", Val::s(self.cons_dna.clone())),
            ("consensus_sequence_protein", Val::s(self.cons_prot.clone())),
        ])
    }

    fn res(&self, k: &str) -> &[String] {
        self.resistomes.get(k).map(|v| v.as_slice()).unwrap_or(&[])
    }
}

// ------------------------------------------------------------------ gene level summary

#[derive(Default)]
struct GeneSummary {
    cvterm_name: Vec<String>,
    model_type: Vec<String>,
    database: Vec<String>,
    range: Vec<f64>,
    genomes: Vec<String>,
    plasmids: Vec<String>,
    pathogens: Vec<String>,
    mapped: Vec<String>,
    unmapped: Vec<String>,
    all: Vec<String>,
    percent_coverage: Vec<String>,
    length_coverage: Vec<String>,
    mapq_average: Vec<String>,
    mate_pair: Vec<String>,
    reference_sequence_length: Vec<String>,
    amr: Vec<String>,
    drug: Vec<String>,
    mech: Vec<String>,
}

fn push_unique(v: &mut Vec<String>, x: &str) {
    if !v.iter().any(|y| y == x) {
        v.push(x.to_string());
    }
}

fn mate_pair_names(r: &AlleleRec, out: &mut Vec<String>) -> Result<()> {
    for m in &r.mate_pair {
        if m == "*" {
            continue;
        }
        let arr: Vec<&str> = m.split('|').collect();
        if arr.len() == 4 {
            let sub: Vec<&str> = arr[2].split(':').collect();
            out.push(sub.get(1).ok_or_else(|| anyhow!("IndexError: list index out of range ({m})"))?.to_string());
        } else if arr.len() == 7 {
            out.push(arr[5].to_string());
        }
    }
    Ok(())
}

/// `"{}".format(float)`
fn fstr(x: f64) -> String {
    if x.is_nan() {
        "nan".into()
    } else if x.is_infinite() {
        (if x > 0.0 { "inf" } else { "-inf" }).into()
    } else {
        float_repr(x)
    }
}

/// Python `min()` / `max()` over a non-empty float list (first extreme wins).
fn py_min(v: &[f64]) -> f64 {
    let mut m = v[0];
    for &x in &v[1..] {
        if x < m {
            m = x;
        }
    }
    m
}
fn py_max(v: &[f64]) -> f64 {
    let mut m = v[0];
    for &x in &v[1..] {
        if x > m {
            m = x;
        }
    }
    m
}

impl Bwt {
    fn get_summary(&self, alignments: &HashMap<String, Vec<[String; 6]>>) -> Result<()> {
        let p = &self.p;
        info!("get_reads_count ...");
        let reads = self.get_reads_count()?;
        info!("get_model_details ...");
        let (models, by_accession) = get_model_details(&self.data)?;
        let base = |suffix: &str| self.wd.join(format!("{}{}", self.a.output_file, suffix));
        info!("get_mutation_details ...");
        let mutation = get_mutation_details(&base(".temp.sam.temp.vcf.gz"))?;
        info!("get_read_coverage ...");
        let read_coverage = get_read_coverage(&base(".temp.sam.temp.res"))?;
        info!("get_consensus_sequence ...");
        let consensus = get_consensus_sequence(&base(".temp.sam.temp.fsa"))?;
        let variants = if self.a.include_wildcard {
            info!("get_variant_details ...");
            let needed: HashSet<String> =
                reads.keys().filter_map(|h| get_model_id(&by_accession, h, false).ok()).collect();
            get_variant_details(&self.data.join("index-for-model-sequences.txt"), &p.species, &needed)?
        } else {
            HashMap::new()
        };
        let coverage = Coverage::load(&p.cov_summary)?;
        let inp = Inputs {
            models: &models,
            by_accession: &by_accession,
            variants: &variants,
            reads: &reads,
            alignments,
            coverage: &coverage,
            mutation: &mutation,
            read_coverage: &read_coverage,
            consensus: &consensus,
        };
        let mut summaries = Vec::with_capacity(reads.len());
        for hit in reads.keys() {
            summaries.push(summary(hit, &inp)?);
        }

        let json = Val::List(
            summaries
                .iter()
                .map(|r| match r {
                    Summ::Null => Val::None,
                    Summ::Empty => Val::Dict(Dict::new()),
                    Summ::Rec(r) => r.to_val(),
                })
                .collect(),
        );
        crate::pyjson::dump_file_sorted(&p.allele_json, &json)?;
        let recs: Vec<&AlleleRec> = summaries
            .iter()
            .filter_map(|r| if let Summ::Rec(r) = r { Some(r.as_ref()) } else { None })
            .collect();
        self.write_allele_tab(&recs)?;
        self.write_gene_tab(&recs)
    }

    fn write_allele_tab(&self, recs: &[&AlleleRec]) -> Result<()> {
        let mut w = CsvWriter::new(BufWriter::new(std::fs::File::create(&self.p.allele_tab)?), '\t');
        w.writerow(
            [
                "Reference Sequence",
                "ARO Term",
                "ARO Accession",
                "Reference Model Type",
                "Reference DB",
                "Reference Allele Source",
                "Resistomes & Variants: Observed in Genome(s)",
                "Resistomes & Variants: Observed in Plasmid(s)",
                "Resistomes & Variants: Observed Pathogen(s)",
                "Completely Mapped Reads",
                "Mapped Reads with Flanking Sequence",
                "All Mapped Reads",
                "Percent Coverage",
                "Length Coverage (bp)",
                "Average MAPQ (Completely Mapped Reads)",
                "Mate Pair Linkage",
                "Reference Length",
                "AMR Gene Family",
                "Drug Class",
                "Resistance Mechanism",
                "Depth",
                "SNPs",
                "Consensus Sequence DNA",
                "Consensus Sequence Protein",
            ]
            .iter()
            .map(|x| Cell::from(*x))
            .collect(),
        )?;
        for r in recs {
            w.writerow(vec![
                Cell::from(r.id.as_str()),
                Cell::from(&r.cvterm_name),
                Cell::from(&r.aro_accession),
                Cell::from(&r.model_type),
                Cell::from(r.database),
                Cell::from(r.reference_allele_source.as_str()),
                Cell::from(r.observed_in_genomes.as_str()),
                Cell::from(r.observed_in_plasmids.as_str()),
                Cell::from(r.observed_in_pathogens.join("; ")),
                Cell::from(r.reads[0].as_str()),
                Cell::from(r.reads[1].as_str()),
                Cell::from(r.reads[2].as_str()),
                Cell::from(r.pct_covered.as_str()),
                Cell::from(r.len_covered.to_string()),
                Cell::from(r.mapq_average.as_str()),
                Cell::from(r.mate_pair.join("; ")),
                Cell::from(r.length.to_string()),
                Cell::from(sorted_casefold(r.res("AMR Gene Family")).join("; ")),
                Cell::from(sorted_casefold(r.res("Drug Class")).join("; ")),
                Cell::from(sorted_casefold(r.res("Resistance Mechanism")).join("; ")),
                Cell::from(r.depth.as_str()),
                Cell::from(r.snps.as_str()),
                Cell::from(r.cons_dna.as_str()),
                Cell::from(r.cons_prot.as_str()),
            ])?;
        }
        w.into_inner().flush()?;
        Ok(())
    }

    fn write_gene_tab(&self, recs: &[&AlleleRec]) -> Result<()> {
        let mut summary: IndexMap<String, GeneSummary> = IndexMap::new();
        let mut alleles_mapped: Vec<String> = Vec::new();
        for r in recs {
            let key = r.aro_accession.py_str();
            alleles_mapped.push(key.clone());
            let first = !summary.contains_key(&key);
            let g = summary.entry(key).or_default();
            if first {
                g.cvterm_name.push(r.cvterm_name.py_str());
                g.model_type.push(r.model_type.py_str());
                g.database.push(r.database.to_string());
                g.genomes.push(r.observed_in_genomes.clone());
                g.plasmids.push(r.observed_in_plasmids.clone());
                g.pathogens.extend(r.observed_in_pathogens.iter().cloned());
            } else {
                push_unique(&mut g.model_type, &r.model_type.py_str());
                push_unique(&mut g.database, r.database);
                push_unique(&mut g.genomes, &r.observed_in_genomes);
                push_unique(&mut g.plasmids, &r.observed_in_plasmids);
                for x in &r.observed_in_pathogens {
                    push_unique(&mut g.pathogens, x);
                }
            }
            g.mapped.push(r.reads[0].clone());
            g.range.push(r.range);
            g.unmapped.push(r.reads[1].clone());
            g.all.push(r.reads[2].clone());
            g.percent_coverage.push(r.pct_covered.clone());
            g.length_coverage.push(r.len_covered.to_string());
            g.mapq_average.push(r.mapq_average.clone());
            g.reference_sequence_length.push(r.length.to_string());
            mate_pair_names(r, &mut g.mate_pair)?;
            for (list, k) in [(&mut g.amr, "AMR Gene Family"), (&mut g.drug, "Drug Class"), (&mut g.mech, "Resistance Mechanism")] {
                for x in r.res(k) {
                    if first {
                        list.push(x.clone());
                    } else {
                        push_unique(list, x);
                    }
                }
            }
        }

        let mut w = CsvWriter::new(BufWriter::new(std::fs::File::create(&self.p.gene_tab)?), '\t');
        w.writerow(
            [
                "ARO Term",
                "ARO Accession",
                "Reference Model Type",
                "Reference DB",
                "Alleles with Mapped Reads",
                "Reference Allele(s) Identity to CARD Reference Protein (%)",
                "Resistomes & Variants: Observed in Genome(s)",
                "Resistomes & Variants: Observed in Plasmid(s)",
                "Resistomes & Variants: Observed Pathogen(s)",
                "Completely Mapped Reads",
                "Mapped Reads with Flanking Sequence",
                "All Mapped Reads",
                "Average Percent Coverage",
                "Average Length Coverage (bp)",
                "Average MAPQ (Completely Mapped Reads)",
                "Number of Mapped Baits",
                "Number of Mapped Baits with Reads",
                "Average Number of reads per Bait",
                "Number of reads per Bait Coefficient of Variation (%)",
                "Number of reads mapping to baits and mapping to complete gene",
                "Number of reads mapping to baits and mapping to complete gene (%)",
                "Mate Pair Linkage (# reads)",
                "Reference Length",
                "AMR Gene Family",
                "Drug Class",
                "Resistance Mechanism",
            ]
            .iter()
            .map(|x| Cell::from(*x))
            .collect(),
        )?;
        let mut am: HashMap<&str, usize> = HashMap::new();
        for a in &alleles_mapped {
            *am.entry(a.as_str()).or_default() += 1;
        }
        for (i, g) in &summary {
            let tri = |v: &[String]| -> String {
                if v.iter().any(|x| x == "YES") {
                    "YES".into()
                } else if v.iter().any(|x| x == "no data") {
                    "no data".into()
                } else {
                    "NO".into()
                }
            };
            let avg = |v: &[String]| -> Result<f64> {
                Ok(if v.is_empty() { 0.0 } else { sum_floats(v)? / v.len() as f64 })
            };
            let average_percent_coverage = avg(&g.percent_coverage)?;
            let average_length_coverage = avg(&g.length_coverage)?;
            let average_mapq = avg(&g.mapq_average)?;
            let mut mp: IndexMap<&str, usize> = IndexMap::new();
            for m in &g.mate_pair {
                *mp.entry(m.as_str()).or_default() += 1;
            }
            let key = i.replace(' ', "_");
            let mate_pairs: Vec<String> = mp
                .iter()
                .filter(|(k, _)| **k != key && !g.cvterm_name.iter().any(|c| c == *k))
                .map(|(k, n)| format!("{k} ({n})"))
                .collect();
            let (min_i, max_i) = (py_min(&g.range), py_max(&g.range));
            let identity_range = if min_i == 0.0 && max_i > 0.0 {
                fstr(max_i)
            } else if min_i > 0.0 && max_i > min_i {
                format!("{} - {}", fstr(min_i), fstr(max_i))
            } else if min_i == max_i && min_i > 0.0 {
                fstr(max_i)
            } else {
                String::new()
            };
            if !self.a.include_other_models && !g.model_type.iter().any(|t| t == "protein homolog model") {
                continue;
            }
            w.writerow(vec![
                Cell::from(g.cvterm_name.join("; ")),
                Cell::from(i.as_str()),
                Cell::from(g.model_type.join("; ")),
                Cell::from(g.database.join("; ")),
                Cell::from(am[i.as_str()]),
                Cell::from(identity_range),
                Cell::from(tri(&g.genomes)),
                Cell::from(tri(&g.plasmids)),
                Cell::from(g.pathogens.join("; ")),
                Cell::from(format_fixed(sum_floats(&g.mapped)?, 2)),
                Cell::from(format_fixed(sum_floats(&g.unmapped)?, 2)),
                Cell::from(format_fixed(sum_floats(&g.all)?, 2)),
                Cell::from(format_fixed(average_percent_coverage, 2)),
                Cell::from(format_fixed(average_length_coverage, 2)),
                Cell::from(format_fixed(average_mapq, 2)),
                Cell::from("0"),
                Cell::from("0"),
                Cell::from("0"),
                Cell::from("0"),
                Cell::from("N/A"),
                Cell::from("N/A"),
                Cell::from(mate_pairs.join("; ")),
                Cell::from(g.reference_sequence_length.join("; ")),
                Cell::from(sorted_casefold(&g.amr).join("; ")),
                Cell::from(sorted_casefold(&g.drug).join("; ")),
                Cell::from(sorted_casefold(&g.mech).join("; ")),
            ])?;
        }
        w.into_inner().flush()?;
        Ok(())
    }
}
