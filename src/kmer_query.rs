//! `rgi kmer_query`: pathogen-of-origin prediction with CARD*kmers (port of `app/kmer_query.py`).
//!
//! RGI loads the whole k-mer database into memory; this port first collects the k-mers that
//! occur in the query sequences and then streams the database keeping only those entries.
//! Query results are merged in input order (RGI merges worker results in completion order,
//! which only matters with more than one thread).

use crate::py::{as_str_req, py_int_i64, py_split_ws, Dict, Val};
use crate::pycsv::{Cell, CsvReader, CsvWriter};
use crate::seqio::{parse_fasta_str, Record};
use crate::settings::locations;
use crate::{error, info};
use anyhow::{anyhow, bail, Context, Result};
use clap::Args;
use indexmap::IndexMap;

/// One worker chunk's results: a hit (or None) per query, plus its printed messages.
type ChunkResult = Result<(Vec<Option<Hit>>, Vec<String>)>;
use serde::de::{DeserializeSeed, IgnoredAny, MapAccess, SeqAccess, Visitor};
use crate::fasthash::{FxMap, FxSet};
use std::collections::HashSet;
use std::fmt;
use std::io::{BufRead, BufWriter, Write};
use std::path::Path;

#[derive(Args)]
pub struct KmerQueryArgs {
    /// Input file (bam file from RGI*BWT, json file of RGI results, fasta file of sequences)
    #[arg(short = 'i', long = "input", required = true)]
    pub input: String,
    /// Specify if the input file for analysis is a bam file generated from RGI*BWT
    #[arg(long = "bwt")]
    pub bwt: bool,
    /// Specify if the input file is a RGI results json file
    #[arg(long = "rgi")]
    pub rgi: bool,
    /// Specify if the input file is a fasta file of sequences
    #[arg(long = "fasta")]
    pub fasta: bool,
    /// length of k
    #[arg(short = 'k', long = "kmer_size", required = true)]
    pub k: String,
    /// Minimum number of kmers in the called category for the classification to be made (default=10).
    #[arg(short = 'm', long = "minimum", default_value = "10")]
    pub min: String,
    /// number of threads (CPUs) to use (default=1)
    #[arg(short = 'n', long = "threads", default_value_t = 1)]
    pub threads: usize,
    /// Output file name.
    #[arg(short = 'o', long = "output", required = true)]
    pub output: String,
    /// use local database (default: uses database in executable directory)
    #[arg(long = "local")]
    pub local_database: bool,
    /// debug mode
    #[arg(long)]
    pub debug: bool,
}

#[derive(Clone, Copy, PartialEq)]
enum Mode {
    Rgi,
    Bwt,
    Fasta,
}

// ------------------------------------------------------------------ k-mer keys

/// A k-mer as a hashable key: 2-bit packed when it is pure ACGT and k <= 64, else the text.
#[derive(Hash, PartialEq, Eq, Clone)]
enum Key {
    Packed(u128),
    Text(Box<str>),
}

fn key_of(kmer: &str) -> Key {
    let b = kmer.as_bytes();
    if b.len() <= 64 {
        let mut v: u128 = 0;
        let mut ok = true;
        for &c in b {
            let x = match c {
                b'A' => 0,
                b'C' => 1,
                b'G' => 2,
                b'T' => 3,
                _ => {
                    ok = false;
                    break;
                }
            };
            v = (v << 2) | x;
        }
        if ok {
            // the length is fixed per run except for DB keys of other lengths; fold it in
            return Key::Packed(v | ((b.len() as u128) << 121));
        }
    }
    Key::Text(kmer.into())
}

/// The k-mers of `dna` as Python's `dna[i:i+k]` for `i in range(len(dna) - k + 1)`.
fn kmers(dna: &str, k: usize) -> Vec<&str> {
    if dna.is_ascii() {
        if dna.len() < k {
            return Vec::new();
        }
        (0..=dna.len() - k).map(|i| &dna[i..i + k]).collect()
    } else {
        let idx: Vec<usize> = dna.char_indices().map(|(i, _)| i).chain(std::iter::once(dna.len())).collect();
        let n = idx.len() - 1;
        if n < k {
            return Vec::new();
        }
        (0..=n - k).map(|i| &dna[idx[i]..idx[i + k]]).collect()
    }
}

fn char_count(s: &str) -> i64 {
    if s.is_ascii() {
        s.len() as i64
    } else {
        s.chars().count() as i64
    }
}

// ------------------------------------------------------------------ filtered database

/// The parts of the CARD*kmer database (and AMR k-mer list) the queries can touch.
#[derive(Default)]
struct KmerDb {
    /// j["s"]: species list per k-mer (RGI uses element 0)
    s: FxMap<Key, Vec<Val>>,
    /// j["g"]: taxon names per k-mer (RGI uses the first word of each)
    g: FxMap<Key, Vec<Val>>,
    p: FxSet<Key>,
    b: FxSet<Key>,
    c: FxSet<Key>,
    amr: FxSet<Key>,
    seen: HashSet<&'static str>,
}

struct TopSeed<'a> {
    needed: &'a FxSet<Key>,
    db: &'a mut KmerDb,
}

impl<'de> DeserializeSeed<'de> for TopSeed<'_> {
    type Value = ();
    fn deserialize<D: serde::Deserializer<'de>>(self, d: D) -> std::result::Result<(), D::Error> {
        d.deserialize_map(self)
    }
}

impl<'de> Visitor<'de> for TopSeed<'_> {
    type Value = ();
    fn expecting(&self, f: &mut fmt::Formatter) -> fmt::Result {
        f.write_str("a CARD*kmer database object")
    }
    fn visit_map<A: MapAccess<'de>>(self, mut map: A) -> std::result::Result<(), A::Error> {
        while let Some(key) = map.next_key::<String>()? {
            match key.as_str() {
                // json.load keeps the last of duplicate keys
                "s" => {
                    self.db.s.clear();
                    self.db.seen.insert("s");
                    map.next_value_seed(TableSeed { needed: self.needed, out: &mut self.db.s })?;
                }
                "g" => {
                    self.db.g.clear();
                    self.db.seen.insert("g");
                    map.next_value_seed(TableSeed { needed: self.needed, out: &mut self.db.g })?;
                }
                "p" | "b" | "c" => {
                    let set = match key.as_str() {
                        "p" => &mut self.db.p,
                        "b" => &mut self.db.b,
                        _ => &mut self.db.c,
                    };
                    set.clear();
                    self.db.seen.insert(match key.as_str() {
                        "p" => "p",
                        "b" => "b",
                        _ => "c",
                    });
                    map.next_value_seed(KeySetSeed { needed: self.needed, out: set })?;
                }
                _ => {
                    map.next_value::<IgnoredAny>()?;
                }
            }
        }
        Ok(())
    }
}

/// Packs a map key straight from the parser's buffer. The database holds millions of k-mer
/// keys, so deserialising each into a `String` first would be millions of allocations.
struct KeySeed;

impl<'de> DeserializeSeed<'de> for KeySeed {
    type Value = Key;
    fn deserialize<D: serde::Deserializer<'de>>(self, d: D) -> std::result::Result<Key, D::Error> {
        d.deserialize_str(self)
    }
}

impl<'de> Visitor<'de> for KeySeed {
    type Value = Key;
    fn expecting(&self, f: &mut fmt::Formatter) -> fmt::Result {
        f.write_str("a k-mer")
    }
    fn visit_str<E: serde::de::Error>(self, v: &str) -> std::result::Result<Key, E> {
        Ok(key_of(v))
    }
}

/// `{kmer: [names...]}` keeping needed k-mers.
struct TableSeed<'a> {
    needed: &'a FxSet<Key>,
    out: &'a mut FxMap<Key, Vec<Val>>,
}

impl<'de> DeserializeSeed<'de> for TableSeed<'_> {
    type Value = ();
    fn deserialize<D: serde::Deserializer<'de>>(self, d: D) -> std::result::Result<(), D::Error> {
        d.deserialize_map(self)
    }
}

impl<'de> Visitor<'de> for TableSeed<'_> {
    type Value = ();
    fn expecting(&self, f: &mut fmt::Formatter) -> fmt::Result {
        f.write_str("an object of k-mers")
    }
    fn visit_map<A: MapAccess<'de>>(self, mut map: A) -> std::result::Result<(), A::Error> {
        while let Some(key) = map.next_key_seed(KeySeed)? {
            if self.needed.contains(&key) {
                let v: Val = map.next_value()?;
                let list = match v {
                    Val::List(l) => l,
                    other => vec![other],
                };
                self.out.insert(key, list);
            } else {
                map.next_value::<IgnoredAny>()?;
            }
        }
        Ok(())
    }
}

/// `{k for k in j["p"]}`: a list of k-mers (or the keys of an object).
struct KeySetSeed<'a> {
    needed: &'a FxSet<Key>,
    out: &'a mut FxSet<Key>,
}

impl<'de> DeserializeSeed<'de> for KeySetSeed<'_> {
    type Value = ();
    fn deserialize<D: serde::Deserializer<'de>>(self, d: D) -> std::result::Result<(), D::Error> {
        d.deserialize_any(self)
    }
}

impl<'de> Visitor<'de> for KeySetSeed<'_> {
    type Value = ();
    fn expecting(&self, f: &mut fmt::Formatter) -> fmt::Result {
        f.write_str("a list of k-mers")
    }
    fn visit_seq<A: SeqAccess<'de>>(self, mut seq: A) -> std::result::Result<(), A::Error> {
        while let Some(key) = seq.next_element_seed(KeySeed)? {
            if self.needed.contains(&key) {
                self.out.insert(key);
            }
        }
        Ok(())
    }
    fn visit_map<A: MapAccess<'de>>(self, mut map: A) -> std::result::Result<(), A::Error> {
        while let Some(key) = map.next_key_seed(KeySeed)? {
            map.next_value::<IgnoredAny>()?;
            if self.needed.contains(&key) {
                self.out.insert(key);
            }
        }
        Ok(())
    }
}

fn load_kmers(db_path: &Path, amr_path: &Path, needed: &FxSet<Key>) -> Result<KmerDb> {
    info!("start loading CARD*kmer db {}", db_path.display());
    let mut db = KmerDb::default();
    // The two files are independent, and together they are the whole cost of a k-mer query, so
    // they are scanned at the same time. Messages and errors still come out in RGI's order:
    // the database is reported, and faulted, before the AMR list.
    let amr_scan = |set: &mut FxSet<Key>| -> Result<()> {
        let _t = crate::settings::Timed::new("  amr kmer list");
        // {row[0] for row in csv.reader(amr, delimiter='\t')}
        let f = std::fs::File::open(amr_path).with_context(|| format!("cannot read {}", amr_path.display()))?;
        let mut rd = std::io::BufReader::with_capacity(1 << 22, f);
        let mut line = String::new();
        let mut quoted;
        loop {
            line.clear();
            if rd.read_line(&mut line)? == 0 {
                break;
            }
            let l = line.trim_end_matches(['\n', '\r']);
            // the first field, without copying it: this file holds millions of lines
            let first: &str = if l.contains('"') {
                let row = CsvReader::new(l, '\t', '"').next().transpose()?.unwrap_or_default();
                quoted = row.into_iter().next().ok_or_else(|| anyhow!("IndexError: list index out of range"))?;
                &quoted
            } else if l.is_empty() {
                bail!("IndexError: list index out of range ({})", amr_path.display());
            } else {
                l.split('\t').next().unwrap_or("")
            };
            let key = key_of(first);
            if needed.contains(&key) {
                set.insert(key);
            }
        }
        Ok(())
    };

    let (db_res, amr_res) = std::thread::scope(|sc| {
        let amr_handle = sc.spawn(|| -> Result<FxSet<Key>> {
            let mut set = FxSet::default();
            amr_scan(&mut set)?;
            Ok(set)
        });
        let db_res = (|| -> Result<()> {
            let _t = crate::settings::Timed::new("  kmer db json");
            let f = std::fs::File::open(db_path).with_context(|| format!("cannot read {}", db_path.display()))?;
            let rd = std::io::BufReader::with_capacity(1 << 22, f);
            let mut de = serde_json::Deserializer::from_reader(rd);
            TopSeed { needed, db: &mut db }
                .deserialize(&mut de)
                .with_context(|| format!("cannot parse {}", db_path.display()))?;
            de.end().with_context(|| format!("cannot parse {}", db_path.display()))?;
            for k in ["p", "b", "c"] {
                if !db.seen.contains(k) {
                    bail!("KeyError: '{}' ({})", k, db_path.display());
                }
            }
            Ok(())
        })();
        let amr_res = match amr_handle.join() {
            Ok(r) => r,
            Err(_) => Err(anyhow!("AMR k-mer scan panicked")),
        };
        (db_res, amr_res)
    });

    db_res?;
    info!("loaded CARD*kmer db successfully");
    db.amr = amr_res?;
    info!("loaded all AMR k-mer set successfully");
    Ok(db)
}

// ------------------------------------------------------------------ query

struct Hit {
    num_kmers: i64,
    amr: i64,
    species: IndexMap<String, i64>,
    genus: IndexMap<String, i64>,
    /// chr + plasmid, plasmid, chr
    both: i64,
    plasmid: i64,
    chr: i64,
}

impl Hit {
    fn all_zero(&self) -> bool {
        self.both == 0 && self.plasmid == 0 && self.chr == 0
    }
}

/// Header-derived fields per query sequence.
enum Meta {
    Rgi { orf: String, hsp: String, model: String, type_hit: String },
    Bwt { read: String, model: String, flag: String, mapq: String },
    Fasta { read: String },
}

impl Meta {
    fn key(&self) -> &str {
        match self {
            Meta::Rgi { orf, .. } => orf,
            Meta::Bwt { read, .. } => read,
            Meta::Fasta { read } => read,
        }
    }
}

/// `query_sequences` for one sequence; `None` = no taxonomic/genomic k-mers or too short.
fn query_one(dna: &str, k: usize, db: &KmerDb, out: &mut Vec<String>) -> Result<Option<Hit>> {
    let num_kmers = char_count(dna) - k as i64 + 1;
    if num_kmers <= 1 {
        return Ok(None);
    }
    let mut h = Hit {
        num_kmers,
        amr: 0,
        species: IndexMap::new(),
        genus: IndexMap::new(),
        both: 0,
        plasmid: 0,
        chr: 0,
    };
    for kmer in kmers(dna, k) {
        let key = key_of(kmer);
        if db.amr.contains(&key) {
            h.amr += 1;
        }
        if let Some(sp) = db.s.get(&key) {
            let first = sp.first().ok_or_else(|| anyhow!("IndexError: list index out of range"))?;
            *h.species.entry(first.py_str()).or_insert(0) += 1;
        } else if let Some(names) = db.g.get(&key) {
            let mut gs: IndexMap<String, ()> = IndexMap::new();
            for p in names {
                let p = as_str_req(p)?;
                let g = py_split_ws(p).into_iter().next().ok_or_else(|| anyhow!("IndexError: list index out of range"))?;
                gs.insert(g.to_string(), ());
            }
            if gs.len() == 1 {
                *h.genus.entry(gs.keys().next().cloned().unwrap_or_default()).or_insert(0) += 1;
            } else if gs.len() > 1 {
                let set = gs.keys().map(|g| crate::py::str_repr(g)).collect::<Vec<_>>().join(", ");
                out.push(format!("Multiple genuses for this kmer {kmer} {{{set}}}"));
            } else {
                out.push("Error, empty taxonomic data.".to_string());
            }
        }
        if db.b.contains(&key) {
            h.both += 1;
        } else if db.p.contains(&key) {
            h.plasmid += 1;
        } else if db.c.contains(&key) {
            h.chr += 1;
        }
    }
    if h.species.is_empty() && h.genus.is_empty() && h.all_zero() {
        return Ok(None);
    }
    Ok(Some(h))
}

fn hit_to_val(meta: &Meta, h: &Hit) -> Result<Val> {
    let mut d = Dict::new();
    let mut tax = Dict::new();
    tax.insert("species".into(), Val::Dict(h.species.iter().map(|(k, v)| (k.clone(), Val::Int(*v))).collect()));
    tax.insert("genus".into(), Val::Dict(h.genus.iter().map(|(k, v)| (k.clone(), Val::Int(*v))).collect()));
    let mut gen = Dict::new();
    gen.insert("chr + plasmid".into(), Val::Int(h.both));
    gen.insert("plasmid".into(), Val::Int(h.plasmid));
    gen.insert("chr".into(), Val::Int(h.chr));
    match meta {
        Meta::Rgi { orf, hsp, model, type_hit } => {
            d.insert("ORF".into(), Val::s(orf.clone()));
            d.insert("contig".into(), Val::s(py_split_ws(orf).first().copied().unwrap_or("")));
            d.insert("HSP".into(), Val::s(hsp.clone()));
            d.insert("ARO_model".into(), Val::s(model.replace('_', " ")));
            d.insert("type_hit".into(), Val::s(type_hit.clone()));
            d.insert("#_of_kmers_in_sequence".into(), Val::Int(h.num_kmers));
            d.insert("#_of_AMR_kmers".into(), Val::Int(h.amr));
            d.insert("taxonomic_info".into(), Val::Dict(tax));
            d.insert("genomic_info".into(), Val::Dict(gen));
        }
        Meta::Bwt { model, flag, mapq, .. } => {
            d.insert("reference".into(), Val::s(model.clone()));
            d.insert("#_of_kmers_in_sequence".into(), Val::Int(h.num_kmers));
            d.insert("#_of_AMR_kmers".into(), Val::Int(h.amr));
            d.insert("SAM_flag".into(), Val::Int(pyint(flag)?));
            d.insert("MAPQ".into(), Val::Int(pyint(mapq)?));
            d.insert("taxonomic_info".into(), Val::Dict(tax));
            d.insert("genomic_info".into(), Val::Dict(gen));
        }
        Meta::Fasta { .. } => {
            d.insert("#_of_kmers_in_sequence".into(), Val::Int(h.num_kmers));
            d.insert("#_of_AMR_kmers".into(), Val::Int(h.amr));
            d.insert("taxonomic_info".into(), Val::Dict(tax));
            d.insert("genomic_info".into(), Val::Dict(gen));
        }
    }
    Ok(Val::Dict(d))
}

fn pyint(x: &str) -> Result<i64> {
    py_int_i64(x).ok_or_else(|| anyhow!("ValueError: invalid literal for int() with base 10: '{x}'"))
}

// ------------------------------------------------------------------ inputs

/// `get_rgi_sequences`: writes `{cwd}/{basename}.fasta` and returns the ORF ids.
fn get_rgi_sequences(input: &Path, fasta: &Path) -> Result<Vec<String>> {
    let mut data = crate::pyjson::load_file(input)?;
    if let Val::Dict(d) = &mut data {
        d.shift_remove("_metadata");
    }
    let mut w = BufWriter::new(std::fs::File::create(fasta)?);
    let mut orfs = Vec::new();
    let res: std::result::Result<(), String> = (|| {
        let d = match &data {
            Val::Dict(d) => d,
            Val::List(_) => return Err("'list' object has no attribute 'items'".into()),
            _ => return Err("object has no attribute 'items'".into()),
        };
        for (key, value) in d {
            let Val::Dict(hsps) = value else { continue };
            orfs.push(key.clone());
            let contig = py_split_ws(key).first().copied().ok_or("list index out of range")?.to_string();
            let hsp = best_hsp(hsps)?;
            let h = &hsps[&hsp];
            let field = |name: &str| -> std::result::Result<&Val, String> {
                match h {
                    Val::Dict(hd) => hd.get(name).ok_or_else(|| format!("'{name}'")),
                    Val::List(_) => Err("list indices must be integers or slices, not str".into()),
                    _ => Err("object is not subscriptable".into()),
                }
            };
            let model = match field("model_name")? {
                Val::Str(s) => s.replace(' ', "_"),
                _ => return Err("object has no attribute 'replace'".into()),
            };
            let type_hit = field("type_match")?.py_str();
            let dna = field("orf_dna_sequence")?.py_str();
            write!(w, ">{contig}__{hsp}__{model}__{type_hit}\n{dna}\n").map_err(|e| e.to_string())?;
        }
        Ok(())
    })();
    if let Err(e) = res {
        println!("{e}");
    }
    w.flush()?;
    Ok(orfs)
}

/// `max(value.keys(), key=lambda key: value[key]["bit_score"])` (first maximum wins).
fn best_hsp(hsps: &Dict) -> std::result::Result<String, String> {
    let mut best: Option<(&String, &Val)> = None;
    for (k, v) in hsps {
        let score = match v {
            Val::Dict(d) => d.get("bit_score").ok_or("'bit_score'")?,
            Val::List(_) => return Err("list indices must be integers or slices, not str".into()),
            _ => return Err("object is not subscriptable".into()),
        };
        match best {
            None => best = Some((k, score)),
            Some((_, b)) => {
                let gt = match (score, b) {
                    (Val::Str(x), Val::Str(y)) => x > y,
                    (x, y) => match (x.as_f64(), y.as_f64()) {
                        (Some(x), Some(y)) => x > y,
                        _ => return Err("'>' not supported between instances".into()),
                    },
                };
                if gt {
                    best = Some((k, score));
                }
            }
        }
    }
    best.map(|(k, _)| k.clone()).ok_or_else(|| "max() arg is an empty sequence".into())
}

/// `get_bwt_sequences`: index the BAM, then write mapped primary/secondary alignments as FASTA.
fn get_bwt_sequences(bam: &str, fasta: &Path) -> Result<()> {
    crate::debug!("sh: samtools index {}", bam);
    std::process::Command::new("sh").arg("-c").arg(format!("samtools index {bam}")).status()?;
    let mut child = std::process::Command::new("samtools")
        .args(["view", bam])
        .stdout(std::process::Stdio::piped())
        .spawn()
        .context("failed to run `samtools` (is it installed and on PATH?)")?;
    let stdout = child.stdout.take().ok_or_else(|| anyhow!("no samtools output"))?;
    let mut w = BufWriter::new(std::fs::File::create(fasta)?);
    for line in std::io::BufReader::new(stdout).lines() {
        let line = line?;
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 11 {
            bail!("malformed SAM record from {bam}: {line}");
        }
        let flag: i64 = f[1].parse().with_context(|| format!("bad SAM flag in {bam}"))?;
        if flag & (4 | 2048) != 0 {
            continue;
        }
        let rname = if f[2] == "*" { "None" } else { f[2] };
        let seq = if f[9] == "*" { "None" } else { f[9] };
        write!(w, ">{}__{}__{}__{}\n{}\n", f[0].replace(' ', "_"), rname, flag, f[4], seq)?;
    }
    let status = child.wait()?;
    if !status.success() {
        bail!("failed to read {bam} with samtools view");
    }
    w.flush()?;
    Ok(())
}

fn read_records(path: &Path) -> Result<Vec<Record>> {
    let bytes = std::fs::read(path).with_context(|| format!("cannot read {}", path.display()))?;
    let text = String::from_utf8(bytes).map_err(|e| anyhow!("{}: {}", path.display(), e))?;
    Ok(parse_fasta_str(&crate::pycsv::universal_newlines(&text)))
}

fn meta_for(mode: Mode, rec: &Record, orfs: &[String], last_orf: &mut Option<String>) -> Result<Meta> {
    match mode {
        Mode::Rgi => {
            let parts: Vec<&str> = rec.id.split("__").collect();
            if parts.len() != 4 {
                bail!("ValueError: cannot unpack '{}' into contig, hsp, model, type_hit", rec.id);
            }
            for x in orfs {
                if py_split_ws(x).first().copied() == Some(parts[0]) {
                    *last_orf = Some(x.clone());
                }
            }
            let orf = last_orf
                .clone()
                .ok_or_else(|| anyhow!("UnboundLocalError: local variable 'orf_id' referenced before assignment"))?;
            Ok(Meta::Rgi { orf, hsp: parts[1].into(), model: parts[2].into(), type_hit: parts[3].into() })
        }
        Mode::Bwt => {
            let parts: Vec<&str> = rec.id.split("__").collect();
            if parts.len() != 4 {
                bail!("ValueError: cannot unpack '{}' into qname, model, flag, mapq", rec.id);
            }
            let (qname, model, flag, mapq) = (parts[0], parts[1], parts[2], parts[3]);
            if !crate::py::py_isdigit(flag) {
                bail!("failed to parse BAM file, please check which aligner software was used to produce the BAM file in the RGI BWT step.");
            }
            let fl = pyint(flag)?;
            let read = if fl & 64 != 0 {
                format!("{qname}/1")
            } else if fl & 128 != 0 {
                format!("{qname}/2")
            } else {
                qname.to_string()
            };
            Ok(Meta::Bwt { read, model: model.into(), flag: flag.into(), mapq: mapq.into() })
        }
        Mode::Fasta => Ok(Meta::Fasta { read: rec.id.clone() }),
    }
}

// ------------------------------------------------------------------ classification

enum Kind {
    Species(String),
    Genus(String),
    Ambiguous(bool),
    /// `ambiguous_*(read, False)` whose rgi/fasta result RGI discards
    AmbiguousDiscarded,
    Nothing,
}

/// The decision tree of `parse_kmer_json` for one read. `genus` is RGI's function-level
/// variable, which one branch reads without assigning it first.
fn classify(h: &Hit, key: &str, min: i64, genus: &mut Option<String>, prints: &mut Vec<String>) -> Result<Kind> {
    let ge = |x: i64| x > min - 1;
    let lt = |x: i64| x < min;
    let first_word = |s: &str| py_split_ws(s).first().map(|w| w.to_string()).unwrap_or_default();
    let max_key = |d: &IndexMap<String, i64>| -> String {
        let mut best: Option<(&String, i64)> = None;
        for (k, v) in d {
            if best.map(|b| *v > b.1).unwrap_or(true) {
                best = Some((k, *v));
            }
        }
        best.map(|b| b.0.clone()).unwrap_or_default()
    };
    let n_pass = |d: &IndexMap<String, i64>| d.values().filter(|v| ge(**v)).count();
    let (s, g) = (&h.species, &h.genus);
    use Kind::*;
    if s.len() == 1 {
        let path = s.keys().next().cloned().unwrap_or_default();
        let sp = s[&path];
        if g.is_empty() {
            return Ok(if ge(sp) { Species(path) } else { Ambiguous(false) });
        }
        if g.len() == 1 {
            let gn = g.keys().next().cloned().unwrap_or_default();
            *genus = Some(gn.clone());
            let gv = g[&gn];
            if gn == first_word(&path) {
                return Ok(if ge(sp + gv) { Species(path) } else { Ambiguous(false) });
            }
            return Ok(if ge(gv) && ge(sp) {
                Ambiguous(true)
            } else if lt(gv) && ge(sp) {
                Species(path)
            } else if ge(gv) && lt(sp) {
                Genus(gn)
            } else {
                Ambiguous(false)
            });
        }
        let max_genus = max_key(g);
        let mg = g[&max_genus];
        if n_pass(g) > 1 {
            return Ok(Ambiguous(true));
        }
        if ge(mg) {
            if max_genus == first_word(&path) {
                if ge(sp + mg) {
                    return Ok(Species(path));
                }
                prints.push("this should never be called".into());
                return Ok(Ambiguous(false));
            }
            if ge(sp) {
                return Ok(Ambiguous(true));
            }
            // RGI passes `genus` here, left over from an earlier read
            let gn = genus
                .clone()
                .ok_or_else(|| anyhow!("UnboundLocalError: local variable 'genus' referenced before assignment"))?;
            return Ok(Genus(gn));
        }
        if max_genus == first_word(&path) && ge(sp + mg) {
            return Ok(Species(path));
        }
        return Ok(Ambiguous(false));
    }
    if s.len() > 1 {
        let max_species = max_key(s);
        let ms = s[&max_species];
        if n_pass(s) > 1 {
            let passing: Vec<&String> = s.iter().filter(|(_, v)| ge(**v)).map(|(k, _)| k).collect();
            let mut genera: Vec<String> = Vec::new();
            for p in passing {
                let w = first_word(p);
                if !genera.contains(&w) {
                    genera.push(w);
                }
            }
            if genera.len() != 1 {
                return Ok(Ambiguous(true));
            }
            let gn = genera[0].clone();
            *genus = Some(gn.clone());
            if g.is_empty() {
                return Ok(Genus(gn));
            }
            if g.len() == 1 {
                return Ok(if Some(&gn) == g.keys().next() { Genus(gn) } else { Ambiguous(true) });
            }
            let max_genus = max_key(g);
            if n_pass(g) > 1 {
                return Ok(Ambiguous(true));
            }
            if ge(g[&max_genus]) {
                return Ok(if max_genus == gn { Genus(gn) } else { Ambiguous(true) });
            }
            return Ok(Genus(gn));
        }
        if ge(ms) {
            if g.is_empty() {
                return Ok(Species(max_species));
            }
            if g.len() == 1 {
                let gn = g.keys().next().cloned().unwrap_or_default();
                *genus = Some(gn.clone());
                if gn == first_word(&max_species) {
                    return Ok(Species(max_species));
                }
                let gv = g[&gn];
                return Ok(if ge(gv) {
                    Ambiguous(true)
                } else if lt(gv) {
                    Species(max_species)
                } else {
                    Nothing
                });
            }
            let max_genus = max_key(g);
            if n_pass(g) > 1 {
                return Ok(Ambiguous(true));
            }
            let mg = g[&max_genus];
            if ge(mg) {
                return Ok(if max_genus == first_word(&max_species) { Species(max_species) } else { Ambiguous(true) });
            }
            return Ok(if lt(mg) { Species(max_species) } else { Nothing });
        }
        if g.is_empty() {
            return Ok(Ambiguous(false));
        }
        if g.len() == 1 {
            let gn = g.keys().next().cloned().unwrap_or_default();
            *genus = Some(gn.clone());
            return Ok(if ge(g[&gn]) { Genus(gn) } else { AmbiguousDiscarded });
        }
        let max_genus = max_key(g);
        if n_pass(g) > 1 {
            return Ok(Ambiguous(true));
        }
        return Ok(if ge(g[&max_genus]) { Genus(max_genus) } else { Ambiguous(false) });
    }
    // no species k-mers
    if g.len() == 1 {
        let gn = g.keys().next().cloned().unwrap_or_default();
        *genus = Some(gn.clone());
        return Ok(if ge(g[&gn]) { Genus(gn) } else { Ambiguous(false) });
    }
    if g.len() > 1 {
        let max_genus = max_key(g);
        if n_pass(g) > 1 {
            return Ok(Ambiguous(true));
        }
        return Ok(if ge(g[&max_genus]) { Genus(max_genus) } else { Ambiguous(false) });
    }
    let _ = key;
    Ok(Ambiguous(false))
}

/// Genomic context class: 0 chromosome, 1 chromosome or plasmid, 2 plasmid, 3 none.
fn context(h: &Hit, min: i64) -> usize {
    let ge = |x: i64| x > min - 1;
    if h.all_zero() {
        return 3;
    }
    if ge(h.chr) {
        return if ge(h.plasmid + h.both) { 1 } else { 0 };
    }
    if ge(h.plasmid) {
        return if ge(h.both) { 1 } else { 2 };
    }
    if ge(h.both) {
        1
    } else {
        3
    }
}

/// `ambiguous_*`: 0 chromosome, 1 chromosome or plasmid, 2 plasmid (mobile), 3 unknown, None.
fn ambiguous_context(h: &Hit, min: i64, taxon: bool) -> Option<usize> {
    let ge = |x: i64| x > min - 1;
    if !h.all_zero() {
        if ge(h.chr) {
            return Some(if ge(h.plasmid + h.both) { 1 } else { 0 });
        }
        if ge(h.plasmid) {
            return Some(if ge(h.both) { 1 } else { 2 });
        }
        if ge(h.both) {
            return Some(1);
        }
    }
    if taxon {
        Some(3)
    } else {
        None
    }
}

fn rgi_prediction(kind: &Kind, h: &Hit, min: i64) -> Option<String> {
    let label = ["chromosome", "chromosome or plasmid", "plasmid", "no genomic info"];
    match kind {
        Kind::Species(p) | Kind::Genus(p) => Some(format!("{} ({})", p, label[context(h, min)])),
        Kind::Ambiguous(t) => Some(match ambiguous_context(h, min, *t) {
            Some(3) => "Unknown taxonomy and genomic context".to_string(),
            Some(c) => format!("Unknown taxonomy ({})", label[c]),
            None => "N/A".to_string(),
        }),
        Kind::AmbiguousDiscarded | Kind::Nothing => None,
    }
}

// ------------------------------------------------------------------ bwt summaries

type TaxCounts = IndexMap<String, IndexMap<String, i64>>;

/// Allele-level tallies; index: 0 ssc, 1 sscp, 2 ssp, 3 ssu, 4 sgc, 5 sgcp, 6 sgp, 7 sgu.
#[derive(Default)]
struct BwtTally {
    all_alleles: Vec<String>,
    tax: [TaxCounts; 8],
    /// c (chromosome), m (promiscuous plasmid), cp (chromosome or plasmid), a (ambiguous)
    c: IndexMap<String, i64>,
    m: IndexMap<String, i64>,
    cp: IndexMap<String, i64>,
    a: IndexMap<String, i64>,
}

impl BwtTally {
    fn apply(&mut self, kind: &Kind, h: &Hit, allele: &str, min: i64) {
        let bump = |d: &mut TaxCounts, name: &str| {
            *d.entry(allele.to_string()).or_default().entry(name.to_string()).or_insert(0) += 1;
        };
        match kind {
            Kind::Species(p) => {
                let slot = [0, 1, 2, 3][context(h, min)];
                bump(&mut self.tax[slot], p);
            }
            Kind::Genus(g) => {
                let slot = [4, 5, 6, 7][context(h, min)];
                bump(&mut self.tax[slot], g);
            }
            Kind::Ambiguous(t) => self.ambiguous(h, allele, min, *t),
            Kind::AmbiguousDiscarded => self.ambiguous(h, allele, min, false),
            Kind::Nothing => {}
        }
    }

    fn ambiguous(&mut self, h: &Hit, allele: &str, min: i64, taxon: bool) {
        let d = match ambiguous_context(h, min, taxon) {
            Some(0) => &mut self.c,
            Some(1) => &mut self.cp,
            Some(2) => &mut self.m,
            Some(_) => &mut self.a,
            None => return,
        };
        *d.entry(allele.to_string()).or_insert(0) += 1;
    }
}

fn gene_of(allele: &str) -> Result<String> {
    let f = allele.split('|').nth(2).ok_or_else(|| anyhow!("IndexError: list index out of range ({allele})"))?;
    let n = f.split(':').nth(1).ok_or_else(|| anyhow!("IndexError: list index out of range ({allele})"))?;
    Ok(n.replace('_', " "))
}

/// `parse_taxonomy_alleles_to_genes`: the gene entry *is* the first allele's dict, so later
/// alleles of the same gene are added into that allele's counts as well.
fn taxonomy_to_genes(ad: &mut TaxCounts) -> Result<TaxCounts> {
    let mut owner: IndexMap<String, String> = IndexMap::new();
    let alleles: Vec<String> = ad.keys().cloned().collect();
    for allele in alleles {
        let gene = gene_of(&allele)?;
        match owner.get(&gene) {
            None => {
                owner.insert(gene, allele);
            }
            Some(first) => {
                let add: Vec<(String, i64)> = ad[&allele].iter().map(|(k, v)| (k.clone(), *v)).collect();
                let target = ad.get_mut(first).expect("owner allele present");
                for (tax, n) in add {
                    *target.entry(tax).or_insert(0) += n;
                }
            }
        }
    }
    Ok(owner.into_iter().map(|(g, a)| (g, ad[&a].clone())).collect())
}

fn non_taxonomy_to_genes(ad: &IndexMap<String, i64>) -> Result<IndexMap<String, i64>> {
    let mut gd: IndexMap<String, i64> = IndexMap::new();
    for (allele, n) in ad {
        *gd.entry(gene_of(allele)?).or_insert(0) += n;
    }
    Ok(gd)
}

/// `organize_summary_data`: ("p: c; ...", hits, "p (class): c; ...").
fn organize(d: &IndexMap<String, i64>, class: usize) -> (String, i64, String) {
    let class_list = ["chromosome", "chromosome or plasmid", "plasmid", "no genomic information"];
    let mut ss: Vec<(&String, i64)> = d.iter().map(|(k, v)| (k, *v)).collect();
    let hits = ss.iter().map(|x| x.1).sum();
    ss.sort_by(|a, b| b.1.cmp(&a.1));
    let (mut s, mut p) = (String::new(), String::new());
    for (path, c) in ss {
        s.push_str(&format!("{path}: {c}; "));
        p.push_str(&format!("{} ({}): {}; ", path, class_list[class], c));
    }
    (s, hits, p)
}

/// `make_summaries` rows: id, hits, prediction, ssc, sscp, ssp, ssu, sgc, sgcp, sgp, sgu, m, c, cp, a.
fn make_summaries(
    ids: &[String],
    tax: [&TaxCounts; 8],
    c: &IndexMap<String, i64>,
    m: &IndexMap<String, i64>,
    cp: &IndexMap<String, i64>,
    a: &IndexMap<String, i64>,
) -> Vec<Vec<Cell>> {
    let classes = [0, 1, 2, 3, 0, 1, 2, 3];
    let mut rows = Vec::new();
    for id in ids {
        let mut strs = Vec::new();
        let mut total = 0i64;
        let mut prediction = String::new();
        for (i, t) in tax.iter().enumerate() {
            match t.get(id) {
                Some(d) => {
                    let (s, hits, p) = organize(d, classes[i]);
                    strs.push(s);
                    total += hits;
                    prediction.push_str(&p);
                }
                None => strs.push(String::new()),
            }
        }
        let get = |d: &IndexMap<String, i64>| d.get(id).copied().unwrap_or(0);
        let (cc, mc, cpc, ac) = (get(c), get(m), get(cp), get(a));
        total += mc + cpc + ac + cc;
        let mut row: Vec<Cell> = vec![Cell::from(id.as_str()), Cell::from(total), Cell::from(prediction)];
        row.extend(strs.into_iter().map(Cell::from));
        row.extend([Cell::from(mc), Cell::from(cc), Cell::from(cpc), Cell::from(ac)]);
        rows.push(row);
    }
    rows
}

const SUMMARY_COLUMNS: [&str; 14] = [
    "Mapped reads with kmer DB hits",
    "CARD*kmer Prediction",
    "Single species (chromosome) reads",
    "Single species (chromosome or plasmid) reads",
    "Single species (plasmid) reads",
    "Single species (no genomic info) reads",
    "Single genus (chromosome) reads",
    "Single genus (chromosome or plasmid) reads",
    "Single genus (plasmid) reads",
    "Single genus (no genomic info) reads",
    "Promiscuous plasmid reads",
    "Unknown taxonomy (chromosome) reads",
    "Unknown taxonomy (chromosome or plasmid) reads",
    "Unknown taxonomy (no genomic info) reads",
];

fn write_table(path: &Path, header: Vec<&str>, rows: Vec<Vec<Cell>>) -> Result<()> {
    let mut w = CsvWriter::new(BufWriter::new(std::fs::File::create(path)?), '\t');
    w.writerow(header.into_iter().map(Cell::from).collect())?;
    for r in rows {
        w.writerow(r)?;
    }
    w.into_inner().flush()?;
    Ok(())
}

fn i64_cell(v: i64) -> Cell {
    Cell::from(v)
}

// ------------------------------------------------------------------ run

pub fn run(a: KmerQueryArgs) -> Result<()> {
    let k: usize = match py_int_i64(&a.k) {
        Some(k) if k >= 1 => k as usize,
        Some(k) => bail!("k-mer size must be positive, got {k}"),
        None => bail!("ValueError: invalid literal for int() with base 10: '{}'", a.k),
    };
    let min = py_int_i64(&a.min).ok_or_else(|| anyhow!("ValueError: invalid literal for int() with base 10: '{}'", a.min))?;
    let (_db, data) = locations(a.local_database);
    let kmer_db = data.join(format!("{}mer_database.json", a.k));
    let amr_kmers = data.join(format!("amr_{}mer.txt", a.k));
    let wd = std::env::current_dir()?;
    let base = Path::new(&a.input).file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
    let fasta_file = wd.join(format!("{base}.fasta"));
    let out_json = wd.join(format!("{}_{}mer_analysis.json", a.output, k));

    for f in [&kmer_db, &amr_kmers] {
        if !f.exists() {
            error!("Missing {}.", f.display());
            bail!("Missing {}.", f.display());
        }
    }
    if [a.bwt, a.rgi, a.fasta].iter().filter(|x| **x).count() > 1 {
        error!("Only specify one input type.");
        bail!("Only specify one input type.");
    }
    let mode = if a.rgi {
        Mode::Rgi
    } else if a.bwt {
        Mode::Bwt
    } else if a.fasta {
        Mode::Fasta
    } else {
        error!("please specify an input file type");
        bail!("please specify an input file type");
    };

    let mut orfs: Vec<String> = Vec::new();
    let records = match mode {
        Mode::Rgi => {
            orfs = get_rgi_sequences(Path::new(&a.input), &fasta_file)?;
            read_records(&fasta_file)?
        }
        Mode::Bwt => {
            get_bwt_sequences(&a.input, &fasta_file)?;
            read_records(&fasta_file)?
        }
        Mode::Fasta => read_records(Path::new(&a.input))?,
    };
    info!("Using {} threads to query {} sequences", a.threads, records.len());

    let _tk = crate::settings::Timed::new("collect query kmers");
    let mut needed: FxSet<Key> = FxSet::default();
    for r in &records {
        if char_count(&r.seq) - k as i64 + 1 > 1 {
            for km in kmers(&r.seq, k) {
                needed.insert(key_of(km));
            }
        }
    }
    let db = {
        let _t = crate::settings::Timed::new("load_kmers (database scan)");
        load_kmers(&kmer_db, &amr_kmers, &needed)?
    };
    drop(needed);

    // headers first (the rgi mode ORF lookup carries state from one record to the next)
    let mut metas = Vec::with_capacity(records.len());
    let mut last_orf = None;
    for r in &records {
        metas.push(meta_for(mode, r, &orfs, &mut last_orf)?);
    }
    let threads = if mode == Mode::Rgi { 1 } else { a.threads.max(1) };
    let chunk = records.len().div_ceil(threads).max(1);
    let _tq = crate::settings::Timed::new("query");
    let results: Vec<ChunkResult> = std::thread::scope(|sc| {
        let handles: Vec<_> = records
            .chunks(chunk)
            .map(|part| {
                let db = &db;
                sc.spawn(move || -> Result<(Vec<Option<Hit>>, Vec<String>)> {
                    let mut prints = Vec::new();
                    let mut hits = Vec::with_capacity(part.len());
                    for r in part {
                        hits.push(query_one(&r.seq, k, db, &mut prints)?);
                    }
                    Ok((hits, prints))
                })
            })
            .collect();
        handles.into_iter().map(|h| h.join().unwrap_or_else(|_| Err(anyhow!("query thread panicked")))).collect()
    });
    let mut hits: Vec<Option<Hit>> = Vec::with_capacity(records.len());
    for r in results {
        let (h, prints) = r?;
        for p in prints {
            println!("{p}");
        }
        hits.extend(h);
    }

    // o_total: key -> (meta, hit), insertion ordered, later duplicates replace earlier values
    let mut o: IndexMap<String, usize> = IndexMap::new();
    let mut kept: Vec<(&Meta, &Hit)> = Vec::new();
    for (meta, hit) in metas.iter().zip(hits.iter()) {
        if let Some(h) = hit {
            kept.push((meta, h));
            let idx = kept.len() - 1;
            o.insert(meta.key().to_string(), idx);
        }
    }
    let mut json = Dict::new();
    for (key, idx) in &o {
        let (meta, h) = kept[*idx];
        json.insert(key.clone(), hit_to_val(meta, h)?);
    }
    crate::pyjson::dump_file(&out_json, &Val::Dict(json))?;

    println!("creating kmer summaries");
    let mut genus_state: Option<String> = None;
    let mut prediction: Option<String> = None;
    match mode {
        Mode::Bwt => {
            let mut t = BwtTally::default();
            for (key, idx) in &o {
                let (meta, h) = kept[*idx];
                let Meta::Bwt { model: allele, .. } = meta else { unreachable!() };
                if !t.all_alleles.contains(allele) {
                    t.all_alleles.push(allele.clone());
                }
                let mut prints = Vec::new();
                let kind = classify(h, key, min, &mut genus_state, &mut prints)?;
                for p in prints {
                    println!("{p}");
                }
                t.apply(&kind, h, allele, min);
            }
            let mut all_genes: Vec<String> = Vec::new();
            for al in &t.all_alleles {
                let g = gene_of(al)?;
                if !all_genes.contains(&g) {
                    all_genes.push(g);
                }
            }
            // gene tallies (mutating the first allele of each gene, as RGI does)
            let [ssc, sscp, ssp, ssu, sgc, sgcp, sgp, sgu] = &mut t.tax;
            let ssc_g = taxonomy_to_genes(ssc)?;
            let ssp_g = taxonomy_to_genes(ssp)?;
            let sscp_g = taxonomy_to_genes(sscp)?;
            let _ssu_g = taxonomy_to_genes(ssu)?;
            let sgc_g = taxonomy_to_genes(sgc)?;
            let sgp_g = taxonomy_to_genes(sgp)?;
            let sgcp_g = taxonomy_to_genes(sgcp)?;
            let sgu_g = taxonomy_to_genes(sgu)?;
            let c_g = non_taxonomy_to_genes(&t.c)?;
            let m_g = non_taxonomy_to_genes(&t.m)?;
            let cp_g = non_taxonomy_to_genes(&t.cp)?;
            let a_g = non_taxonomy_to_genes(&t.a)?;
            let allele_rows = make_summaries(
                &t.all_alleles,
                [&t.tax[0], &t.tax[1], &t.tax[2], &t.tax[3], &t.tax[4], &t.tax[5], &t.tax[6], &t.tax[7]],
                &t.c,
                &t.m,
                &t.cp,
                &t.a,
            );
            // RGI passes the allele-level "no genomic info" table for genes
            let gene_rows = make_summaries(
                &all_genes,
                [&ssc_g, &sscp_g, &ssp_g, &t.tax[3], &sgc_g, &sgcp_g, &sgp_g, &sgu_g],
                &c_g,
                &m_g,
                &cp_g,
                &a_g,
            );
            let mut h1 = vec!["Reference Sequence"];
            h1.extend(SUMMARY_COLUMNS);
            let mut h2 = vec!["ARO term"];
            h2.extend(SUMMARY_COLUMNS);
            write_table(&wd.join(format!("{}_{}mer_analysis.allele.txt", a.output, k)), h1, allele_rows)?;
            write_table(&wd.join(format!("{}_{}mer_analysis.gene.txt", a.output, k)), h2, gene_rows)?;
        }
        Mode::Rgi | Mode::Fasta => {
            let mut rows = Vec::new();
            for (key, idx) in &o {
                let (meta, h) = kept[*idx];
                let mut prints = Vec::new();
                let kind = classify(h, key, min, &mut genus_state, &mut prints)?;
                for p in prints {
                    println!("{p}");
                }
                if let Some(p) = rgi_prediction(&kind, h, min) {
                    prediction = Some(p);
                }
                let pred = prediction.clone().ok_or_else(|| {
                    anyhow!("UnboundLocalError: local variable 'prediction' referenced before assignment")
                })?;
                let mut tax_str = String::new();
                for d in [&h.species, &h.genus] {
                    for (k2, v2) in d {
                        tax_str.push_str(&format!("{k2}: {v2}; "));
                    }
                }
                let gen_str = format!("chr + plasmid: {}; plasmid: {}; chr: {}; ", h.both, h.plasmid, h.chr);
                rows.push(match meta {
                    Meta::Rgi { orf, model, type_hit, .. } => vec![
                        Cell::from(orf.as_str()),
                        Cell::from(py_split_ws(orf).first().copied().unwrap_or("")),
                        Cell::from(type_hit.as_str()),
                        Cell::from(model.replace('_', " ")),
                        Cell::from(pred),
                        Cell::from(tax_str),
                        Cell::from(gen_str),
                    ],
                    _ => vec![
                        Cell::from(key.as_str()),
                        i64_cell(h.num_kmers),
                        i64_cell(h.amr),
                        Cell::from(pred),
                        Cell::from(tax_str),
                        Cell::from(gen_str),
                    ],
                });
            }
            if mode == Mode::Rgi {
                write_table(
                    &wd.join(format!("{}_{}mer_analysis_rgi_summary.txt", a.output, k)),
                    vec!["ORF_ID", "Contig", "Cut_Off", "Best_Hit_ARO", "CARD*kmer Prediction", "Taxonomic kmers", "Genomic kmers"],
                    rows,
                )?;
            } else {
                write_table(
                    &wd.join(format!("{}_{}mer_analysis_fasta_summary.txt", a.output, k)),
                    vec!["Sequence", "Total # kmers", "# of AMR kmers", "CARD*kmer Prediction", "Taxonomic kmers", "Genomic kmers"],
                    rows,
                )?;
            }
        }
    }
    println!("done creating kmer summaries");
    Ok(())
}
