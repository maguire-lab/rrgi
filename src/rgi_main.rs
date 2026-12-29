//! `rgi main` (app/RGI.py, app/ORF.py, app/Blast.py, app/Diamond.py, app/Filter.py).

use crate::database::Database;
use crate::models::{self, Ctx, Results};
use crate::pycsv::universal_newlines;
use crate::pyjson;
use crate::seqio::fasta_dict;
use crate::settings::{cpu_count, locations, run_tool};
use crate::tsv;
use anyhow::{anyhow, bail, Context, Result};

/// Data the model workers share: ORF DNA, ORF proteins, submitted proteins, card.json.
type Shared = (IndexMap<String, String>, IndexMap<String, String>, IndexMap<String, String>, crate::py::Val);
use indexmap::IndexMap;
use std::io::Read;
use std::path::{Component, Path, PathBuf};

pub struct MainArgs {
    pub input_sequence: PathBuf,
    pub output_file: PathBuf,
    pub input_type: String,
    pub aligner: String,
    pub threads: usize,
    pub loose: bool,
    pub include_nudge: bool,
    pub local_database: bool,
    pub clean: bool,
    pub keep: bool,
    pub low_quality: bool,
    pub orf_finder: String,
    /// annotate CARD's gene cluster and efflux pump system meta-models (not an RGI feature)
    pub include_meta_models: bool,
}

/// Python `os.path.abspath` (lexical normalisation, no symlink resolution).
pub fn abspath(p: &Path) -> PathBuf {
    let joined = if p.is_absolute() {
        p.to_path_buf()
    } else {
        std::env::current_dir().unwrap_or_else(|_| PathBuf::from("/")).join(p)
    };
    let mut out = PathBuf::new();
    for c in joined.components() {
        match c {
            Component::ParentDir => {
                out.pop();
            }
            Component::CurDir => {}
            other => out.push(other.as_os_str()),
        }
    }
    out
}

/// Adds `offset` to the sequence ordinal Prodigal writes, in the four places it appears. Each
/// marker is matched with the punctuation around it, so a contig whose own name contains `ID=`
/// is left alone: the fields are `# ID=n_m` in a FASTA header, `/note="ID=n_m` in the draft,
/// and `seqnum=n` on a `DEFINITION` or `# Sequence Data:` line.
fn renumber(text: &str, offset: usize) -> String {
    if offset == 0 {
        return text.to_string();
    }
    let mut out = String::with_capacity(text.len() + text.len() / 64);
    for line in text.split_inclusive('\n') {
        let marker = if line.starts_with('>') {
            Some(" # ID=")
        } else if line.contains("/note=\"ID=") {
            Some("/note=\"ID=")
        } else if line.starts_with("DEFINITION") || line.starts_with("# Sequence Data:") {
            Some("seqnum=")
        } else {
            None
        };
        match marker.and_then(|m| bump(line, m, offset)) {
            Some(fixed) => out.push_str(&fixed),
            None => out.push_str(line),
        }
    }
    out
}

/// Rewrites the digits that follow the last `marker` in `line`, adding `offset`.
fn bump(line: &str, marker: &str, offset: usize) -> Option<String> {
    let at = line.rfind(marker)? + marker.len();
    let digits: String = line[at..].chars().take_while(|c| c.is_ascii_digit()).collect();
    if digits.is_empty() {
        return None;
    }
    let n: usize = digits.parse().ok()?;
    Some(format!("{}{}{}", &line[..at], n + offset, &line[at + digits.len()..]))
}

pub fn basename(p: &Path) -> String {
    p.file_name().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default()
}

/// What `filetype.guess` would report for the file (None for plain text).
fn guess_kind(path: &Path) -> Result<Option<&'static str>> {
    let mut f = std::fs::File::open(path)?;
    let mut buf = vec![0u8; 262];
    let mut n = 0;
    while n < buf.len() {
        let k = f.read(&mut buf[n..])?;
        if k == 0 {
            break;
        }
        n += k;
    }
    let b = &buf[..n];
    let starts = |sig: &[u8]| b.len() >= sig.len() && &b[..sig.len()] == sig;
    Ok(if starts(&[0x1f, 0x8b, 0x08]) {
        Some("gz")
    } else if starts(b"BZh") {
        Some("bz2")
    } else if starts(b"PK\x03\x04") || starts(b"PK\x05\x06") || starts(b"PK\x07\x08") {
        Some("application/zip")
    } else if starts(&[0xfd, b'7', b'z', b'X', b'Z', 0x00]) {
        Some("application/x-xz")
    } else if starts(&[0x28, 0xb5, 0x2f, 0xfd]) {
        Some("application/zstd")
    } else if starts(&[b'7', b'z', 0xbc, 0xaf, 0x27, 0x1c]) {
        Some("application/x-7z-compressed")
    } else if b.len() >= 262 && &b[257..262] == b"ustar" {
        Some("application/x-tar")
    } else if starts(b"%PDF") {
        Some("application/pdf")
    } else {
        None
    })
}

fn decompress_to_string(path: &Path, kind: &str) -> Result<String> {
    let f = std::fs::File::open(path)?;
    let mut s = String::new();
    if kind == "gz" {
        flate2::read::MultiGzDecoder::new(f).read_to_string(&mut s)?;
    } else {
        bzip2::read::MultiBzDecoder::new(f).read_to_string(&mut s)?;
    }
    Ok(universal_newlines(&s).into_owned())
}

struct Rgi {
    input_type: String,
    input_sequence: PathBuf,
    threads: usize,
    output_file: PathBuf,
    loose: bool,
    clean: bool,
    low_quality: bool,
    local_database: bool,
    db: PathBuf,
    dp: PathBuf,
    working_directory: PathBuf,
    include_nudge: bool,
    uncompressed_file: Option<PathBuf>,
    keep: bool,
    include_meta_models: bool,
}

pub fn run(a: MainArgs) -> Result<()> {
    let t0 = std::time::Instant::now();
    if a.orf_finder.to_uppercase() == "PYRODIGAL" {
        bail!("--orf_finder PYRODIGAL is not supported by rrgi; use PRODIGAL");
    }
    let output_file = abspath(&a.output_file);
    let working_directory = output_file.parent().map(|p| p.to_path_buf()).unwrap_or_else(|| PathBuf::from("/"));
    let (db, dp) = locations(a.local_database);
    let mut rgi = Rgi {
        input_type: a.input_type.to_lowercase(),
        input_sequence: abspath(&a.input_sequence),
        threads: a.threads,
        output_file,
        loose: a.loose,
        clean: a.clean,
        low_quality: a.low_quality,
        local_database: a.local_database,
        db,
        dp,
        working_directory,
        include_nudge: a.include_nudge,
        uncompressed_file: None,
        keep: a.keep,
        include_meta_models: a.include_meta_models,
    };
    rgi.validate_inputs()?;
    Database::new(rgi.local_database).build_databases()?;
    let xml = rgi.run_blast()?;
    rgi.filter_process(xml)?;
    crate::info!("Total running time {}s", (t0.elapsed().as_secs_f64() * 1000.0).round() / 1000.0);
    Ok(())
}

impl Rgi {
    fn validate_inputs(&mut self) -> Result<()> {
        if !self.input_sequence.exists() {
            bail!("input file does not exist: {}", self.input_sequence.display());
        }
        if self.output_file == self.input_sequence && self.clean {
            bail!(
                "output path same as input, must specify different path when cleaning to prevent accidental deletion of input files"
            );
        }
        match guess_kind(&self.input_sequence)? {
            None => {
                // RGI's is_fasta() parses the file but ignores the outcome of its checks, so the
                // records are discarded as they are read rather than collected.
                crate::seqio::for_each_fasta(&self.input_sequence, |_| Ok(()))?;
            }
            Some(kind @ ("gz" | "bz2")) => {
                let text = decompress_to_string(&self.input_sequence, kind)?;
                crate::seqio::parse_fasta_str(&text);
                let name = basename(&self.input_sequence);
                let out = self.working_directory.join(format!("{name}.temp.uncompressed.fsa"));
                std::fs::write(&out, text)?;
                self.input_sequence = out.clone();
                self.uncompressed_file = Some(out);
            }
            Some(mime) => bail!("Sorry, no support for file format {mime}"),
        }
        if self.threads > cpu_count() {
            bail!(
                "Argument num_threads illegal value, expected (>=1 and =<{}):  given `{}`)",
                cpu_count(),
                self.threads
            );
        }
        Ok(())
    }

    fn run_aligner(&self, input: &Path, output: &Path) -> Result<()> {
        let threads = self.threads.to_string();
        crate::info!("run diamond");
        let db = self.db.join("protein.db.dmnd");
        run_tool(
            "diamond",
            &[
                "blastp",
                "--xml-blord-format",
                "--db",
                &db.to_string_lossy(),
                "--query",
                &input.to_string_lossy(),
                "--outfmt",
                "5",
                "--out",
                &output.to_string_lossy(),
                "--threads",
                &threads,
                "--index-chunks",
                "1",
                "--block-size",
                "1",
                "--salltitles",
                "--quiet",
                "--more-sensitive",
            ],
            false,
            false,
        )?;
        Ok(())
    }

    /// Returns the BLAST XML path, or None when no ORFs were found (stub output written).
    fn run_blast(&self) -> Result<Option<PathBuf>> {
        let file_name = basename(&self.input_sequence);
        match self.input_type.as_str() {
            "protein" => {
                let xml = self.working_directory.join(format!("{file_name}.temp.blastRes.xml"));
                self.run_aligner(&self.input_sequence, &xml)?;
                Ok(Some(xml))
            }
            "contig" => {
                self.orf_prodigal()?;
                let contig_fsa = self.working_directory.join(format!("{file_name}.temp.contig.fsa"));
                let xml = self.working_directory.join(format!("{file_name}.temp.contig.fsa.blastRes.xml"));
                match std::fs::metadata(&contig_fsa) {
                    Ok(m) if m.len() > 0 => {
                        crate::info!("work with file {}", contig_fsa.display());
                        self.run_aligner(&contig_fsa, &xml)?;
                        Ok(Some(xml))
                    }
                    Ok(_) => {
                        self.write_stub_output_file()?;
                        crate::error!("no open reading frames (orfs) found.");
                        Ok(None)
                    }
                    Err(_) => {
                        self.write_stub_output_file()?;
                        crate::error!("failed to write orf file");
                        Ok(None)
                    }
                }
            }
            other => bail!("Invalid input_type: {other} "),
        }
    }

    fn write_stub_output_file(&self) -> Result<()> {
        std::fs::write(&self.output_file, "{}")?;
        Ok(())
    }

    fn orf_prodigal(&self) -> Result<()> {
        let mut lens: Vec<usize> = Vec::new();
        crate::seqio::for_each_fasta(&self.input_sequence, |r| {
            lens.push(r.seq.chars().count());
            Ok(())
        })?;
        let min = *lens.iter().min().ok_or_else(|| anyhow!("ValueError: min() arg is an empty sequence"))?;
        let max = *lens.iter().max().unwrap_or(&0);
        crate::info!(
            "minimum sequence length: {}, maximun sequence length {}, number of sequences: {}",
            min,
            max,
            lens.len()
        );
        let quality: &[&str] = if self.low_quality || min < 20000 { &["-p", "meta"] } else { &["-n", "-p", "single"] };
        let filename = basename(&self.input_sequence);
        let wd = &self.working_directory;
        let trans = wd.join(format!("{filename}.temp.contig.fsa"));
        let draft = wd.join(format!("{filename}.temp.draft"));
        let nuc = wd.join(format!("{filename}.temp.contigToORF.fsa"));
        let potential = wd.join(format!("{filename}.temp.potentialGenes"));
        let mut args: Vec<String> = vec![
            "-q".into(),
            "-m".into(),
            "-a".into(),
            trans.to_string_lossy().into(),
            "-i".into(),
            self.input_sequence.to_string_lossy().into(),
            "-o".into(),
            draft.to_string_lossy().into(),
            "-d".into(),
            nuc.to_string_lossy().into(),
            "-s".into(),
            potential.to_string_lossy().into(),
        ];
        args.extend(quality.iter().map(|s| s.to_string()));
        // In `-p meta` Prodigal calls genes one sequence at a time, so splitting the contigs
        // across processes gives the same calls; only the sequence ordinal in `seqnum=` and
        // `ID=n_m` has to be restored. `-p single` trains on the whole input and is never split.
        let meta = quality.first() == Some(&"-p");
        if meta && self.threads > 1 && lens.len() > 1 {
            self.prodigal_parallel(&args, &trans, &draft, &nuc, &potential)?;
        } else {
            let argv: Vec<&str> = args.iter().map(|s| s.as_str()).collect();
            run_tool("prodigal", &argv, false, true)?;
        }
        if self.clean {
            std::fs::remove_file(&draft).with_context(|| format!("cannot remove {}", draft.display()))?;
        }
        Ok(())
    }

    /// Runs Prodigal over chunks of the contigs at once and reassembles its four output files
    /// byte for byte. The chunks are raw byte ranges of the input, cut at `>` lines, so each
    /// process reads exactly the bytes the single process would have read.
    fn prodigal_parallel(&self, args: &[String], trans: &Path, draft: &Path, nuc: &Path, potential: &Path) -> Result<()> {
        let bytes = std::fs::read(&self.input_sequence)
            .with_context(|| format!("cannot read {}", self.input_sequence.display()))?;
        // byte offset of every record, i.e. every '>' that starts a line
        let mut starts: Vec<usize> = Vec::new();
        for (i, &b) in bytes.iter().enumerate() {
            if b == b'>' && (i == 0 || bytes[i - 1] == b'\n' || bytes[i - 1] == b'\r') {
                starts.push(i);
            }
        }
        let nchunks = self.threads.min(starts.len());
        if starts.is_empty() || nchunks < 2 {
            let argv: Vec<&str> = args.iter().map(|s| s.as_str()).collect();
            run_tool("prodigal", &argv, false, true)?;
            return Ok(());
        }
        // contiguous groups of whole records, balanced by bases so the processes finish together
        let total = bytes.len() - starts[0];
        let target = total / nchunks;
        let mut groups: Vec<(usize, usize)> = Vec::new(); // (first record index, record count)
        let (mut first, mut taken) = (0usize, 0usize);
        for i in 0..starts.len() {
            let end = starts.get(i + 1).copied().unwrap_or(bytes.len());
            taken += end - starts[i];
            let left = starts.len() - (i + 1);
            if (taken >= target && groups.len() + 1 < nchunks && left >= nchunks - groups.len() - 1) || i + 1 == starts.len() {
                groups.push((first, i + 1 - first));
                first = i + 1;
                taken = 0;
            }
        }
        crate::info!("prodigal: {} chunks over {} sequences", groups.len(), starts.len());

        let tmp = |j: usize, what: &str| self.working_directory.join(format!("{}.temp.orf{j}.{what}", basename(&self.input_sequence)));
        let mut written: Vec<PathBuf> = Vec::new();
        for (j, &(first, count)) in groups.iter().enumerate() {
            let from = starts[first];
            let to = starts.get(first + count).copied().unwrap_or(bytes.len());
            let p = tmp(j, "fna");
            std::fs::write(&p, &bytes[from..to]).with_context(|| format!("cannot write {}", p.display()))?;
            written.push(p);
        }
        drop(bytes);

        let run = |j: usize| -> Result<()> {
            let mut a: Vec<String> = Vec::with_capacity(args.len());
            let mut it = args.iter();
            while let Some(x) = it.next() {
                match x.as_str() {
                    "-a" => { it.next(); a.push("-a".into()); a.push(crate::settings::ps(&tmp(j, "faa"))); }
                    "-d" => { it.next(); a.push("-d".into()); a.push(crate::settings::ps(&tmp(j, "nuc"))); }
                    "-o" => { it.next(); a.push("-o".into()); a.push(crate::settings::ps(&tmp(j, "draft"))); }
                    "-s" => { it.next(); a.push("-s".into()); a.push(crate::settings::ps(&tmp(j, "scores"))); }
                    "-i" => { it.next(); a.push("-i".into()); a.push(crate::settings::ps(&tmp(j, "fna"))); }
                    other => a.push(other.to_string()),
                }
            }
            let argv: Vec<&str> = a.iter().map(|s| s.as_str()).collect();
            run_tool("prodigal", &argv, false, true)?;
            Ok(())
        };
        std::thread::scope(|sc| -> Result<()> {
            let handles: Vec<_> = (0..groups.len()).map(|j| sc.spawn(move || run(j))).collect();
            for h in handles {
                h.join().map_err(|_| anyhow!("prodigal worker panicked"))??;
            }
            Ok(())
        })?;

        // reassemble, restoring the sequence ordinal each chunk restarted at 1
        let mut offset = 0usize;
        let mut out = [
            (trans.to_path_buf(), String::new()),
            (nuc.to_path_buf(), String::new()),
            (draft.to_path_buf(), String::new()),
            (potential.to_path_buf(), String::new()),
        ];
        for (j, &(_, count)) in groups.iter().enumerate() {
            for (slot, what) in [(0, "faa"), (1, "nuc"), (2, "draft"), (3, "scores")] {
                let p = tmp(j, what);
                let text = std::fs::read_to_string(&p)
                    .with_context(|| format!("prodigal wrote no {} for chunk {j} ({})", what, p.display()))?;
                out[slot].1.push_str(&renumber(&text, offset));
            }
            offset += count;
        }
        for (p, text) in &out {
            std::fs::write(p, text).with_context(|| format!("cannot write {}", p.display()))?;
        }
        for j in 0..groups.len() {
            for what in ["fna", "faa", "nuc", "draft", "scores"] {
                let _ = std::fs::remove_file(tmp(j, what));
            }
        }
        for p in written {
            let _ = std::fs::remove_file(p);
        }
        Ok(())
    }

    fn filter_process(&self, xml: Option<PathBuf>) -> Result<()> {
        crate::info!("run filter");
        let xml = xml.unwrap_or_default();
        if !xml.as_os_str().is_empty() && xml.exists() {
            self.process_xml_file(&xml)
        } else {
            crate::error!(
                "missing blast xml file({}). Please check if input_type: '{}' correspond with input file: '{}' or use '--low_quality' flag for short contigs to predicts partial genes.",
                xml.display(),
                self.input_type,
                self.input_sequence.display()
            );
            Ok(())
        }
    }

    fn predicted_genes(&self, suffix: &str, json_suffix: &str) -> Result<IndexMap<String, String>> {
        let filename = basename(&self.input_sequence);
        let fasta = self.working_directory.join(format!("{filename}{suffix}"));
        let d = fasta_dict(&fasta)?;
        let json: crate::py::Dict = d.iter().map(|(k, v)| (k.clone(), crate::py::Val::s(v))).collect();
        pyjson::dump_file_dict(&self.working_directory.join(format!("{filename}{json_suffix}")), &json)?;
        Ok(d)
    }

    fn process_xml_file(&self, xml: &Path) -> Result<()> {
        let file_name = basename(&self.input_sequence);
        let wd = &self.working_directory;
        let temp_json = |model: &str| wd.join(format!("{file_name}.temp.{model}.json"));

        // Inputs shared by the three protein models (each RGI worker computes them itself).
        let empty = IndexMap::new();
        let shared: Result<Shared> =
            (|| {
                let (dna, prot) = if self.input_type == "contig" {
                    (
                        self.predicted_genes(".temp.contigToORF.fsa", ".temp.predictedGenes.json")?,
                        self.predicted_genes(".temp.contig.fsa", ".temp.predictedGenes.protein.json")?,
                    )
                } else {
                    (empty.clone(), empty.clone())
                };
                let submitted = if self.input_type == "protein" { fasta_dict(&self.input_sequence)? } else { empty.clone() };
                let _t = crate::settings::Timed::new("card.json parse");
                let card = pyjson::load_file(&self.dp.join("card.json"))?;
                Ok((dna, prot, submitted, card))
            })();

        let ctx = shared.as_ref().ok().map(|(dna, prot, submitted, card)| Ctx {
            input_type: &self.input_type,
            loose: self.loose,
            include_nudge: self.include_nudge,
            input_sequence: &self.input_sequence,
            card,
            predicted_dna: dna,
            predicted_prot: prot,
            submitted,
        });
        type Runner = fn(&Ctx, &Path) -> Result<Results>;
        let runners: [(&str, Runner); 3] = [
            ("homolog", models::run_homolog),
            ("variant", models::run_variant),
            ("overexpression", models::run_overexpression),
        ];
        // Each part is kept so the combined report and the TSV can be built from memory: for a
        // loose-hit-heavy genome these reach hundreds of MB, and RGI reads them back twice.
        let mut parts: Vec<crate::py::Val> = Vec::new();
        std::thread::scope(|s| -> Result<()> {
            let card_for_rrna = ctx.as_ref().map(|c| c.card);
            let rrna = s.spawn(move || self.process_rrna(card_for_rrna));
            match (&ctx, &shared) {
                (Some(ctx), _) => {
                    let handles: Vec<_> = runners
                        .iter()
                        .map(|(name, f)| {
                            crate::info!("{}_worker started...", name);
                            (*name, s.spawn(move || {
                                let _t = crate::settings::Timed::new(&format!("{name} model"));
                                f(ctx, xml)
                            }))
                        })
                        .collect();
                    for (name, h) in handles {
                        match h.join().map_err(|_| anyhow!("{name} worker panicked"))? {
                            Ok(res) => {
                                crate::info!("save {} results...", name);
                                let _t = crate::settings::Timed::new(&format!("{name} json write"));
                                let val = models::results_to_val(res);
                                pyjson::dump_file(&temp_json(name), &val)?;
                                parts.push(val);
                            }
                            Err(e) => crate::warning!("Exception: {} -> model_type: {}", e, name),
                        }
                    }
                }
                (None, Err(e)) => {
                    for (name, _) in &runners {
                        crate::warning!("Exception: {} -> model_type: {}", e, name);
                    }
                }
                (None, Ok(_)) => unreachable!(),
            }
            match rrna.join().map_err(|_| anyhow!("rrna worker panicked"))? {
                Ok(Some(val)) => parts.push(val),
                Ok(None) => {}
                Err(e) => crate::error!("rRNA process failed: {}", e),
            }
            Ok(())
        })?;

        crate::info!("prepare output(s) for input: {}", self.input_sequence.display());
        let data = {
            let _t = crate::settings::Timed::new("combine");
            let data = tsv::merge_parts(parts)?;
            pyjson::dump_file_dict(&tsv::json_path_for(&self.output_file), &data)?;
            data
        };
        self.meta_models()?;
        {
            let _t = crate::settings::Timed::new("tsv");
            tsv::run_with(&tsv::json_path_for(&self.output_file), data)?;
        }
        self.clean_files()
    }

    /// Meta-model annotation, before the TSV is written so the column can be added.
    fn meta_models(&self) -> Result<()> {
        let json = crate::tsv::json_path_for(&self.output_file);
        if !self.include_meta_models {
            // a stale sidecar would otherwise add the column to a run that did not ask for it
            let _ = std::fs::remove_file(crate::metamodel::sidecar_for(&json));
            return Ok(());
        }
        if !json.is_file() {
            return Ok(());
        }
        let card = pyjson::load_file(&self.dp.join("card.json"))?;
        crate::metamodel::run(&json, &card)?;
        Ok(())
    }

    /// Returns the rRNA results so the caller can merge them without re-reading the file it
    /// just wrote; None when there are none (protein input, or no output).
    fn process_rrna(&self, shared_card: Option<&crate::py::Val>) -> Result<Option<crate::py::Val>> {
        crate::info!("rRNA process: {}", self.input_type);
        if self.input_type == "protein" {
            crate::info!("Skip rRNA...");
            return Ok(None);
        }
        let f_name = basename(&self.input_sequence);
        let temp_file = self.working_directory.join(format!("{f_name}.temp"));
        {
            // streamed: the whole genome need not be held as records and again as one string
            use std::io::Write;
            let mut w = std::io::BufWriter::with_capacity(1 << 20, std::fs::File::create(&temp_file)?);
            crate::seqio::for_each_fasta(&self.input_sequence, |r| {
                write!(w, ">{}\n{}\n", r.id, r.seq)?;
                Ok(())
            })?;
            w.flush()?;
        }
        let t_name = basename(&temp_file);
        let out_db = self.working_directory.join(format!("{t_name}.db"));
        let xml = self.working_directory.join(format!("{t_name}.blastRes.rrna.xml"));
        Database::make_custom_db(&temp_file, &out_db)?;
        let rrna_db_fasta = self.db.join("rnadb.fsa");
        run_tool(
            "blastn",
            &[
                "-query",
                &rrna_db_fasta.to_string_lossy(),
                "-db",
                &out_db.to_string_lossy(),
                "-num_threads",
                &self.threads.to_string(),
                "-outfmt",
                "5",
                "-out",
                &xml.to_string_lossy(),
                "-perc_identity",
                "95.0",
                "-strand",
                "both",
            ],
            false,
            false,
        )?;
        let owned;
        let card = match shared_card {
            Some(c) => c,
            None => {
                owned = pyjson::load_file(&self.dp.join("card.json"))?;
                &owned
            }
        };
        let res = models::run_rrna(card, &xml, self.loose, self.include_nudge, &temp_file)?;
        let val = models::results_to_val(res);
        pyjson::dump_file(&self.working_directory.join(format!("{t_name}.rrna.json")), &val)?;
        crate::info!("rRNA process Done.");
        Ok(Some(val))
    }

    fn clean_files(&self) -> Result<()> {
        if !self.clean {
            crate::info!("Clean up skipped.");
            return Ok(());
        }
        if let Some(u) = &self.uncompressed_file {
            self.remove_file(u)?;
        }
        self.clean_directory(&self.working_directory)?;
        if let Some(d) = self.output_file.parent() {
            self.clean_directory(d)?;
        }
        Ok(())
    }

    fn clean_directory(&self, dir: &Path) -> Result<()> {
        let base = basename(&self.input_sequence);
        let temp_pat = format!("{base}.temp");
        let fai_pat = format!("{base}.fai");
        let mut entries: Vec<PathBuf> = match std::fs::read_dir(dir) {
            Ok(rd) => rd
                .filter_map(|e| e.ok())
                .filter(|e| !e.file_name().to_string_lossy().starts_with('.'))
                .map(|e| e.path())
                .collect(),
            Err(_) => return Ok(()),
        };
        entries.sort();
        for f in entries {
            let fs = f.to_string_lossy().into_owned();
            if fs.contains(&temp_pat) && f.is_file() {
                self.remove_file(&f)?;
            }
            if fs.contains(&fai_pat) && f.is_file() {
                self.remove_file(&f)?;
            }
        }
        Ok(())
    }

    fn remove_file(&self, f: &Path) -> Result<()> {
        if f.exists() {
            let fs = f.to_string_lossy();
            let ext = tsv::splitext(&basename(f)).1;
            let ext = ext.trim_start_matches('.').trim();
            if self.keep && (fs.contains("temp.contig.fsa") || fs.contains("temp.contigToORF.fsa")) && ext == "fsa" {
                return Ok(());
            }
            crate::info!("Removed file: {}", f.display());
            std::fs::remove_file(f)?;
        } else {
            crate::warning!("Missing file: {}", f.display());
        }
        Ok(())
    }
}

#[cfg(test)]
mod prodigal_tests {
    use super::{bump, renumber};

    #[test]
    fn renumbers_the_four_places_the_ordinal_appears() {
        let chunk = concat!(
            ">NODE_7_length_900_cov_3 # 607 # 1998 # 1 # ID=1_1;partial=00;start_type=ATG\n",
            "MKLV\n",
            "DEFINITION  seqnum=1;seqlen=900;seqhdr=\"NODE_7_length_900_cov_3\";version=Prodigal.v2.6.3\n",
            "                     /note=\"ID=1_2;partial=11;start_type=Edge\"\n",
            "# Sequence Data: seqnum=2;seqlen=900;seqhdr=\"NODE_8\"\n",
            "# Run Data: version=Prodigal.v2.6.3;run_type=Metagenomic\n",
            "1\t99\t+\t5.1\t3.2\n",
        );
        let got = renumber(chunk, 73);
        assert!(got.contains(" # ID=74_1;partial=00;"), "{got}");
        assert!(got.contains("DEFINITION  seqnum=74;seqlen=900;"), "{got}");
        assert!(got.contains("/note=\"ID=74_2;partial=11;"), "{got}");
        assert!(got.contains("# Sequence Data: seqnum=75;seqlen=900;"), "{got}");
        // untouched lines, including the run-data line and the score rows
        assert!(got.contains("# Run Data: version=Prodigal.v2.6.3;run_type=Metagenomic\n"));
        assert!(got.contains("\n1\t99\t+\t5.1\t3.2\n"));
        assert!(got.contains("\nMKLV\n"));
    }

    #[test]
    fn leaves_everything_alone_at_offset_zero() {
        let chunk = ">x # 1 # 9 # 1 # ID=1_1;partial=00\nDEFINITION  seqnum=1;\n";
        assert_eq!(renumber(chunk, 0), chunk);
    }

    #[test]
    fn a_contig_named_like_the_field_is_not_renumbered() {
        // the real field is the last one, introduced by " # "
        let line = ">weird_ID=5_contig # 1 # 9 # 1 # ID=3_1;partial=00\n";
        let got = renumber(line, 10);
        assert!(got.starts_with(">weird_ID=5_contig # 1 # 9 # 1 # ID=13_1;"), "{got}");
    }

    #[test]
    fn bump_handles_absent_and_malformed_markers() {
        assert_eq!(bump("no marker here", " # ID=", 5), None);
        assert_eq!(bump("x # ID=;y", " # ID=", 5), None);
        assert_eq!(bump("x # ID=7_1", " # ID=", 0), Some("x # ID=7_1".to_string()));
    }

    #[test]
    fn renumbering_is_additive_across_chunks() {
        let a = "DEFINITION  seqnum=1;\nDEFINITION  seqnum=2;\n";
        let joined = format!("{}{}", renumber(a, 0), renumber(a, 2));
        assert_eq!(joined, "DEFINITION  seqnum=1;\nDEFINITION  seqnum=2;\nDEFINITION  seqnum=3;\nDEFINITION  seqnum=4;\n");
    }
}
