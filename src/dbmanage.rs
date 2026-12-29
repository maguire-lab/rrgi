//! Database management: `load`, `clean`, `database`, `card_annotation`,
//! `wildcard_annotation`, `auto_load` (app/load.py, clean.py, MainBase.database_run,
//! card_annotation.py, wildcard_annotation.py, auto_load.py).

use crate::py::{item, path, py_isdigit, Dict, Val};
use crate::pycsv::{for_each_row, read_text};
use crate::pyjson;
use crate::settings::{data_path, db_path, ensure_dir, local_database};
use anyhow::{anyhow, bail, Context, Result};
use std::collections::{HashMap, HashSet};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

/// `glob.glob(os.path.join(dir, "*"))`: readdir order, hidden entries skipped.
pub fn glob_star(dir: &Path) -> Vec<PathBuf> {
    match std::fs::read_dir(dir) {
        Ok(rd) => rd
            .filter_map(|e| e.ok())
            .filter(|e| !e.file_name().to_string_lossy().starts_with('.'))
            .map(|e| dir.join(e.file_name()))
            .collect(),
        Err(_) => Vec::new(),
    }
}

// --------------------------------------------------------------------- load

/// `load.get_location`
pub fn get_location(local: bool) -> Result<PathBuf> {
    if local {
        let l = local_database();
        ensure_dir(&l)?;
        Ok(l)
    } else {
        Ok(data_path())
    }
}

#[derive(Default)]
pub struct LoadArgs {
    pub card_json: PathBuf,
    pub card_annotation: Option<PathBuf>,
    pub card_annotation_all_models: Option<PathBuf>,
    pub wildcard_annotation: Option<PathBuf>,
    pub wildcard_annotation_all_models: Option<PathBuf>,
    pub wildcard_index: Option<PathBuf>,
    pub wildcard_version: Option<String>,
    pub baits_annotation: Option<PathBuf>,
    pub baits_index: Option<PathBuf>,
    pub kmer_database: Option<PathBuf>,
    pub amr_kmers: Option<PathBuf>,
    pub kmer_size: Option<String>,
    pub local_database: bool,
}

fn load_file(local: bool, src: &Path, filename: &str) -> Result<()> {
    let db = get_location(local)?;
    match std::fs::copy(src, db.join(filename)) {
        Ok(_) => crate::info!("file {} loaded ok", filename),
        Err(e) => crate::warning!("failed to copy json file: {}", e),
    }
    Ok(())
}

/// `fileinput` concatenation in text mode.
fn concat_files(out: &Path, inputs: &[&Path]) -> Result<()> {
    let mut f = BufWriter::new(std::fs::File::create(out)?);
    for p in inputs {
        f.write_all(read_text(p)?.as_bytes())?;
    }
    f.flush()?;
    Ok(())
}

fn card_json_version(p: &Path) -> Result<Val> {
    if !p.is_file() {
        return Ok(Val::s(""));
    }
    let j = pyjson::load_file(p)?;
    Ok(j.get("_version").cloned().unwrap_or_else(|| Val::s("")))
}

fn default_loaded() -> Dict {
    let entry = |with_mt: bool| {
        let mut d = Dict::new();
        if with_mt {
            d.insert("data_version".into(), Val::s("N/A"));
            d.insert("model_type_used".into(), Val::List(vec![]));
        } else {
            d.insert("kmer_sizes".into(), Val::List(vec![]));
        }
        Val::Dict(d)
    };
    let mut d = Dict::new();
    d.insert("card_json".into(), entry(true));
    d.insert("card_canonical".into(), entry(true));
    d.insert("card_variants".into(), entry(true));
    d.insert("card_kmers".into(), entry(false));
    d
}

fn set_in(d: &mut Dict, outer: &str, key: &str, v: Val) -> Result<()> {
    match d.get_mut(outer) {
        Some(Val::Dict(inner)) => {
            inner.insert(key.into(), v);
            Ok(())
        }
        _ => bail!("KeyError: '{outer}'"),
    }
}

fn strs(v: &[&str]) -> Val {
    Val::List(v.iter().map(|s| Val::s(*s)).collect())
}

pub fn load(a: &LoadArgs) -> Result<()> {
    let (db, data) = crate::settings::locations(a.local_database);
    crate::settings::ensure_dir(&db)?;
    crate::settings::ensure_dir(&data)?;
    let version_file = get_location(a.local_database)?.join("loaded_databases.json");
    let mut loaded = if version_file.is_file() {
        match pyjson::load_file(&version_file)? {
            Val::Dict(d) => d,
            _ => bail!("invalid {}", version_file.display()),
        }
    } else {
        default_loaded()
    };
    // validate_file(): only a JSON syntax error is tolerated (and then ignored)
    match std::fs::read(&a.card_json) {
        Err(e) => bail!("[Errno 2] No such file or directory: {}: {}", a.card_json.display(), e),
        Ok(bytes) => {
            if let Err(e) = std::str::from_utf8(&bytes).map_err(anyhow::Error::from).and_then(pyjson::loads) {
                crate::error!("Invalid json: {}", e);
            }
        }
    }
    load_file(a.local_database, &a.card_json, "card.json")?;
    let ver = card_json_version(&get_location(a.local_database)?.join("card.json"))?;
    set_in(&mut loaded, "card_json", "data_version", ver)?;
    set_in(&mut loaded, "card_json", "model_type_used", strs(&["homolog", "variant", "rRNA", "overexpression", "knockout"]))?;
    let card_json_version_val = |loaded: &Dict| -> Result<Val> {
        Ok(path(&Val::Dict(loaded.clone()), &["card_json", "data_version"])?.clone())
    };

    let existing = |name: &str| -> Result<Option<PathBuf>> {
        let p = get_location(a.local_database)?.join(name);
        Ok(if p.is_file() { Some(p) } else { None })
    };
    let card_annotation: Option<PathBuf>;
    if let Some(ca) = &a.card_annotation {
        load_file(a.local_database, ca, "card_reference.fasta")?;
        let v = card_json_version_val(&loaded)?;
        set_in(&mut loaded, "card_canonical", "model_type_used", strs(&["homolog"]))?;
        set_in(&mut loaded, "card_canonical", "data_version", v)?;
        card_annotation = Some(ca.clone());
    } else {
        card_annotation = existing("card_reference.fasta")?;
    }
    let card_annotation_all: Option<PathBuf>;
    if let Some(ca) = &a.card_annotation_all_models {
        load_file(a.local_database, ca, "card_reference_all.fasta")?;
        let v = card_json_version_val(&loaded)?;
        set_in(&mut loaded, "card_canonical", "model_type_used", strs(&["homolog", "variant", "rRNA", "overexpression", "knockout"]))?;
        set_in(&mut loaded, "card_canonical", "data_version", v)?;
        card_annotation_all = Some(ca.clone());
    } else {
        card_annotation_all = existing("card_reference_all.fasta")?;
    }
    if let Some(wi) = &a.wildcard_index {
        load_file(a.local_database, wi, "index-for-model-sequences.txt")?;
    }
    let wv = a.wildcard_version.clone().map(Val::Str).unwrap_or(Val::None);
    let card_and_wildcard = |card: &Option<PathBuf>, wc: &Path, name: &str| -> Result<()> {
        let db = get_location(a.local_database)?;
        let card = card.as_ref().ok_or_else(|| anyhow!("missing card reference file"))?;
        if !crate::rgi_main::abspath(wc).is_file() {
            bail!("missing wildcard reference file");
        }
        concat_files(&db.join(name), &[card, wc])?;
        crate::info!("loaded the following files: {},{} annotations for 'rgi bwt'.", card.display(), wc.display());
        Ok(())
    };
    if let (Some(wa), Some(_)) = (&a.wildcard_annotation, &a.card_annotation) {
        card_and_wildcard(&card_annotation, wa, "card_wildcard_reference.fasta")?;
        set_in(&mut loaded, "card_variants", "data_version", wv.clone())?;
        set_in(&mut loaded, "card_variants", "model_type_used", strs(&["homolog"]))?;
    }
    if let (Some(wa), Some(_)) = (&a.wildcard_annotation_all_models, &a.card_annotation_all_models) {
        card_and_wildcard(&card_annotation_all, wa, "card_wildcard_reference_all.fasta")?;
        set_in(&mut loaded, "card_variants", "data_version", wv.clone())?;
        set_in(&mut loaded, "card_variants", "model_type_used", strs(&["homolog", "variant", "rRNA", "overexpression", "knockout"]))?;
    }
    let add_kmer_size = |loaded: &mut Dict, k: &str| -> Result<()> {
        match loaded.get_mut("card_kmers").and_then(|v| v.as_dict_mut()).and_then(|d| d.get_mut("kmer_sizes")) {
            Some(Val::List(l)) => {
                if !l.iter().any(|x| x.as_str() == Some(k)) {
                    l.push(Val::s(k));
                }
                Ok(())
            }
            _ => bail!("KeyError: 'card_kmers'"),
        }
    };
    if let Some(kdb) = &a.kmer_database {
        match &a.kmer_size {
            Some(k) => {
                load_file(a.local_database, kdb, &format!("{k}mer_database.json"))?;
                add_kmer_size(&mut loaded, k)?;
            }
            None => crate::error!("Need to specify kmer size when loading kmer files."),
        }
    }
    if let Some(ak) = &a.amr_kmers {
        match &a.kmer_size {
            Some(k) => {
                load_file(a.local_database, ak, &format!("amr_{k}mer.txt"))?;
                add_kmer_size(&mut loaded, k)?;
            }
            None => crate::error!("Need to specify kmer size when loading kmer files."),
        }
    }
    if let (Some(bi), Some(ba)) = (&a.baits_index, &a.baits_annotation) {
        crate::info!("adding index and fasta for baits");
        load_file(a.local_database, bi, "baits-probes-with-sequence-info.txt")?;
        let db = get_location(a.local_database)?;
        let card = card_annotation.as_ref().ok_or_else(|| anyhow!("TypeError: missing card annotation"))?;
        concat_files(&db.join("card_baits_reference.fasta"), &[card, ba])?;
        load_file(a.local_database, ba, "baits_reference.fasta")?;
    }
    if let (Some(_), Some(wa), Some(_), Some(ba)) =
        (&a.wildcard_index, &a.wildcard_annotation, &a.baits_index, &a.baits_annotation)
    {
        let db = get_location(a.local_database)?;
        let card = card_annotation.as_ref().ok_or_else(|| anyhow!("TypeError: missing card annotation"))?;
        concat_files(&db.join("card_wildcard_baits_reference.fasta"), &[card, wa, ba])?;
        set_in(&mut loaded, "card_variants", "data_version", wv)?;
    }
    std::fs::write(&version_file, pyjson::dumps_dict(&loaded))?;
    Ok(())
}

// -------------------------------------------------------------------- clean

fn ext_of(p: &Path) -> String {
    let name = p.file_name().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default();
    crate::tsv::splitext(&name).1.trim_start_matches('.').trim().to_string()
}

fn remove_bwt_dir(p: &Path) {
    if p.file_name().map(|n| n == "bwt").unwrap_or(false) && p.is_dir() {
        crate::info!("Remove dir: {}", p.display());
        if let Err(e) = std::fs::remove_dir_all(p) {
            crate::error!("{}", e);
        }
    }
}

fn listdir(dir: &Path) -> Result<Vec<PathBuf>> {
    Ok(std::fs::read_dir(dir)
        .with_context(|| format!("cannot list {}", dir.display()))?
        .filter_map(|e| e.ok())
        .map(|e| dir.join(e.file_name()))
        .collect())
}

pub fn clean(local: bool) -> Result<()> {
    if local {
        let l = local_database();
        if l.exists() {
            crate::info!("clean: {}", l.display());
            for f in listdir(&l)? {
                if f.is_file() && f.file_name().map(|n| n != "card.json").unwrap_or(true) {
                    crate::info!("Remove: {}", f.display());
                    std::fs::remove_file(&f)?;
                }
                remove_bwt_dir(&f);
            }
        } else {
            crate::warning!("Local database not found at {}, nothing to clean.", l.display());
        }
        return Ok(());
    }
    let db = db_path();
    let data = data_path();
    // RGI's Python package ships these directories; a freshly installed rrgi does not have them
    crate::settings::ensure_dir(&db)?;
    crate::settings::ensure_dir(&data)?;
    for f in listdir(&db)? {
        remove_bwt_dir(&f);
        if f.is_file() && ["adraft", "xml", "fsa", "draft", "pyc", "log"].contains(&ext_of(&f).as_str()) {
            std::fs::remove_file(&f)?;
        }
        if !f.is_dir() {
            if f.is_file() && ["py", "md"].contains(&ext_of(&f).as_str()) {
            } else if f.is_file() && f.file_name().map(|n| n != ".gitignore").unwrap_or(true) {
                crate::info!("Remove: {}", f.display());
                std::fs::remove_file(&f)?;
            }
        }
    }
    for f in listdir(&data)? {
        let n = f.file_name().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default();
        if f.is_file() && !["card.json", ".gitignore", "__init__.py"].contains(&n.as_str()) {
            crate::info!("Remove: {}", f.display());
            std::fs::remove_file(&f)?;
        }
    }
    crate::info!("Cleaned directory: {}", data.display());
    for f in listdir(&db)? {
        let n = f.file_name().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default();
        if f.is_file() && ![".gitignore", "__init__.py"].contains(&n.as_str()) {
            crate::info!("Remove: {}", f.display());
            std::fs::remove_file(&f)?;
        }
    }
    crate::info!("Cleaned directory: {}", db.display());
    Ok(())
}

// ----------------------------------------------------------------- database

/// `MainBase.database`: returns exactly what RGI prints to stdout.
pub fn database(local: bool, all: bool) -> Result<String> {
    let db = if local {
        let l = local_database();
        if !l.exists() {
            return Ok(format!(
                "Error: missing local directory: {}\nPlease run `rgi load --local -i <path to card.json>` to create local database.\nSee `rgi load --help` to upload the card.json to rgi application.\n\n",
                l.display()
            ));
        }
        l
    } else {
        data_path()
    };
    let f = db.join("loaded_databases.json");
    let abs = crate::rgi_main::abspath(&db);
    let missing = format!("\nError: no databases found in data path: {}. \nSee `rgi load --help`\n", abs.display());
    if !f.is_file() {
        return Ok(format!("{missing}\n"));
    }
    let j = pyjson::load_file(&f)?;
    let s = |v: &Val| v.py_str();
    let data_version;
    if all {
        let sizes = path(&j, &["card_kmers", "kmer_sizes"])?.as_list().ok_or_else(|| anyhow!("kmer_sizes"))?;
        let mut parts = Vec::new();
        for x in sizes {
            parts.push(x.as_str().ok_or_else(|| anyhow!("TypeError: sequence item: expected str instance"))?.to_string());
        }
        let mut kmers = parts.join(",");
        if kmers.is_empty() {
            kmers = "N/A".into();
        }
        let canon = item(&j, "card_canonical")?;
        let var = item(&j, "card_variants")?;
        let mut dv = format!(
            "card_canonical: {} | card_variants: {} | kmer_sizes: {}",
            s(item(canon, "data_version")?),
            s(item(var, "data_version")?),
            kmers
        );
        let has_mt = |v: &Val| v.as_dict().map(|d| d.contains_key("model_type_used")).unwrap_or(false);
        if has_mt(canon) || has_mt(var) {
            let join = |v: &Val| -> Result<String> {
                let l = item(v, "model_type_used")?.as_list().ok_or_else(|| anyhow!("model_type_used"))?;
                if l.is_empty() {
                    return Ok("N/A".into());
                }
                Ok(l.iter().map(|x| x.py_str()).collect::<Vec<_>>().join(";"))
            };
            dv = format!(
                "card_canonical: {} | card_canonical_model_type_used: {} | card_variants: {} | card_variants_model_type_used: {} | kmer_sizes: {}",
                s(item(canon, "data_version")?),
                join(canon)?,
                s(item(var, "data_version")?),
                join(var)?,
                kmers
            );
        }
        data_version = Val::Str(dv);
    } else {
        data_version = path(&j, &["card_json", "data_version"])?.clone();
    }
    let mut out = String::new();
    if data_version.as_str() == Some("") {
        out.push_str(&missing);
        out.push('\n');
    }
    out.push_str(&data_version.py_str());
    out.push('\n');
    Ok(out)
}

// ---------------------------------------------------------- card_annotation

pub fn card_annotation(input: &Path, ncbi: bool) -> Result<()> {
    card_annotation_to(input, ncbi, &std::env::current_dir()?).map(|_| ())
}

/// `card_annotation` writing `card_database_v{version}[_all].fasta` into `out_dir`;
/// returns the CARD version.
pub fn card_annotation_to(input: &Path, ncbi: bool, out_dir: &Path) -> Result<String> {
    let data = pyjson::load_file(input)?;
    let version = match data.get("_version") {
        Some(v) => v.py_str(),
        None => bail!("missing version number"),
    };
    write_card_annotation(&data, &version, ncbi, false, out_dir)?;
    write_card_annotation(&data, &version, ncbi, true, out_dir)?;
    Ok(version)
}

fn write_card_annotation(data: &Val, version: &str, ncbi: bool, all: bool, cwd: &Path) -> Result<()> {
    let (types, out): (&[&str], PathBuf) = if all {
        (
            &["40292", "40293", "40295", "41091", "40354"],
            cwd.join(format!("card_database_v{version}_all.fasta")),
        )
    } else {
        (&["40292"], cwd.join(format!("card_database_v{version}.fasta")))
    };
    let mut f = BufWriter::new(std::fs::File::create(&out)?);
    let d = data.as_dict().ok_or_else(|| anyhow!("card.json is not an object"))?;
    for (i, m) in d {
        if !py_isdigit(i) {
            continue;
        }
        let mt = item(m, "model_type_id")?;
        if !mt.as_str().map(|s| types.contains(&s)).unwrap_or(false) {
            continue;
        }
        let r: Result<()> = (|| {
            let seqs = path(m, &["model_sequences", "sequence"])?.as_dict().ok_or_else(|| anyhow!("sequence"))?;
            for (seq, sv) in seqs {
                let aro_name = item(m, "ARO_name")?.as_str().ok_or_else(|| anyhow!("AttributeError: replace"))?.replace(' ', "_");
                let acc = path(sv, &["dna_sequence", "accession"])?.py_str();
                let header = if ncbi {
                    format!(
                        "gb|{}|ARO:{}|ID:{}|Name:{}",
                        acc,
                        item(m, "ARO_accession")?.py_str(),
                        item(m, "model_id")?.py_str(),
                        aro_name
                    )
                } else {
                    format!(
                        "ARO:{}|ID:{}|Name:{}|NCBI:{}",
                        item(m, "ARO_accession")?.py_str(),
                        item(m, "model_id")?.py_str(),
                        aro_name,
                        acc
                    )
                };
                let _ = seq;
                let sequence = path(sv, &["dna_sequence", "sequence"])?.py_str();
                write!(f, ">{header}\n{sequence}\n")?;
            }
            Ok(())
        })();
        if let Err(e) = r {
            crate::debug!("{}", e);
            crate::warning!(
                "No model sequences for model ({}, {}). Omitting this model and keep running.",
                item(m, "model_id")?.py_str(),
                item(m, "model_name")?.py_str()
            );
        }
    }
    f.flush()?;
    crate::info!("Done writing {}", out.display());
    Ok(())
}

// ------------------------------------------------------ wildcard_annotation

pub fn wildcard_annotation(input_directory: &Path, version: &str) -> Result<()> {
    wildcard_annotation_to(input_directory, version, &std::env::current_dir()?)
}

/// `wildcard_annotation` writing `wildcard_database_v{version}[_all].fasta` into `out_dir`.
pub fn wildcard_annotation_to(input_directory: &Path, version: &str, out_dir: &Path) -> Result<()> {
    let files = glob_star(input_directory);
    // prevalence id -> (model_id, aro_term, aro_accession); last row wins like dict assignment
    let mut annotations: HashMap<String, [String; 3]> = HashMap::new();
    for f in &files {
        if !f.to_string_lossy().contains("index") {
            continue;
        }
        for_each_row(f, '\t', '"', |row| {
            let first = row.first().ok_or_else(|| anyhow!("IndexError: list index out of range"))?;
            if first != "prevalence_sequence_id" {
                if row.len() < 14 {
                    bail!("IndexError: list index out of range");
                }
                annotations.insert(row[0].clone(), [row[1].clone(), row[2].clone(), row[3].clone()]);
            }
            Ok(())
        })?;
    }
    let prev_models = get_prev_models(input_directory)?;
    write_wildcard(&files, &prev_models, &annotations, version, false, out_dir)?;
    write_wildcard(&files, &prev_models, &annotations, version, true, out_dir)
}

fn get_prev_models(dir: &Path) -> Result<HashSet<String>> {
    let mut out = HashSet::new();
    for_each_row(&dir.join("index-for-model-sequences.txt"), '\t', '"', |row| {
        let first = row.first().ok_or_else(|| anyhow!("IndexError: list index out of range"))?;
        if first != "prevalence_sequence_id" {
            if row.len() < 2 {
                bail!("IndexError: list index out of range");
            }
            out.insert(format!("Prevalence_Sequence_ID:{}", row[0]));
        }
        Ok(())
    })?;
    Ok(out)
}

fn write_wildcard(
    files: &[PathBuf],
    prev_models: &HashSet<String>,
    annotations: &HashMap<String, [String; 3]>,
    version: &str,
    all: bool,
    cwd: &Path,
) -> Result<()> {
    let (out, selected): (PathBuf, &[&str]) = if all {
        (
            cwd.join(format!("wildcard_database_v{version}_all.fasta")),
            &[
                "nucleotide_fasta_rRNA_gene_variant_model_variants.fasta",
                "nucleotide_fasta_protein_overexpression_model_variants.fasta",
                "nucleotide_fasta_protein_homolog_model_variants.fasta",
                "nucleotide_fasta_protein_variant_model_variants.fasta",
            ],
        )
    } else {
        (
            cwd.join(format!("wildcard_database_v{version}.fasta")),
            &["nucleotide_fasta_protein_homolog_model_variants.fasta"],
        )
    };
    let mut fastas: indexmap::IndexMap<String, String> = indexmap::IndexMap::new();
    for f in files {
        let base = f.file_name().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default();
        if !selected.contains(&base.as_str()) {
            continue;
        }
        // streamed: these variant FASTAs reach hundreds of MB
        crate::seqio::for_each_fasta(f, |rec| {
            let desc = rec.description.replace(' ', "_");
            let arr: Vec<&str> = desc.split('|').collect();
            if !prev_models.contains(arr[0]) {
                bail!("KeyError: '{}'", arr[0]);
            }
            let pid = arr[0].rsplit(':').next().unwrap_or("").to_string();
            let a = annotations.get(&pid).ok_or_else(|| anyhow!("KeyError: '{pid}'"))?;
            let header = format!(
                "Prevalence_Sequence_ID:{}|ID:{}|Name:{}|{}",
                pid,
                a[0],
                a[1].replace(' ', "_"),
                a[2]
            );
            fastas.insert(header, rec.seq);
            Ok(())
        })?;
    }
    let mut w = BufWriter::new(std::fs::File::create(&out)?);
    for (h, s) in &fastas {
        write!(w, ">{h}\n{s}\n")?;
    }
    w.flush()?;
    crate::info!("Done writing {}", out.display());
    Ok(())
}

// ---------------------------------------------------------------- auto_load

/// `os.system`, as `auto_load` uses it.
fn sh(cmd: &str) {
    let _ = crate::settings::run_shell_ignored(cmd);
}

fn valid_version(s: &str) -> Result<String> {
    let re = regex::Regex::new(r"^\s*([\d.]).([\d.]).([\d.])$").expect("static regex");
    if re.is_match(s) {
        Ok(s.to_string())
    } else {
        bail!("Not a version: '{s}'.")
    }
}

pub(crate) fn get_versions() -> Result<(String, String)> {
    let out = std::process::Command::new("wget")
        .args(["-q", "-O", "-", "https://card.mcmaster.ca/download"])
        .output()
        .context("failed to run wget")?;
    let html = String::from_utf8_lossy(&out.stdout);
    let href = regex::Regex::new(r#"(?i)\b(?:href|src)\s*=\s*["']([^"']*)["']"#).expect("static regex");
    let first_with = |prefix: &str| -> Option<String> {
        href.captures_iter(&html).map(|c| c[1].to_string()).find(|h| h.starts_with(prefix))
    };
    let ver = regex::Regex::new(r"\s*([\d.].([\d.]).([\d.]))").expect("static regex");
    let extract = |prefix: &str| -> Result<String> {
        let h = first_with(prefix).ok_or_else(|| anyhow!("IndexError: list index out of range"))?;
        let m = ver.captures(&h).ok_or_else(|| anyhow!("AttributeError: no version in {h}"))?;
        valid_version(&m[1])
    };
    Ok((extract("/download/0")?, extract("/download/6")?))
}

pub fn auto_load(local: bool, clean_after: bool, debug: bool, canonical: bool) -> Result<()> {
    let exe = std::env::current_exe()?.to_string_lossy().into_owned();
    let dbg = if debug { "--debug" } else { "" };
    let loc = if local { "--local" } else { "" };
    let (cv, vv) = get_versions()?;
    crate::info!("card canonical version: {}", cv);
    crate::info!("card variants version: {}", vv);
    let cwd = std::env::current_dir()?;
    let directory = {
        let mut n = 0u32;
        loop {
            let pid = std::process::id();
            let p = cwd.join(format!("rgi_autoload_{pid:x}{n:04x}"));
            if std::fs::create_dir(&p).is_ok() {
                break p;
            }
            n += 1;
        }
    };
    let d = directory.to_string_lossy().into_owned();
    let verbose = if debug { "--quiet" } else { "" };
    let data = format!("{d}/data");
    let card_data = format!("{d}/card_data");
    sh(&format!(
        "wget {verbose} -O {data} --no-check-certificate https://card.mcmaster.ca/download/0/broadstreet-v{cv}.tar.bz2"
    ));
    sh(&format!("mkdir -p {card_data}"));
    sh(&format!("tar xf {data} -C {card_data}"));
    let variants = format!("{d}/variants");
    let card_variants = format!("{d}/card_variants");
    if !canonical {
        sh(&format!(
            "wget {verbose} -O {variants} --no-check-certificate https://card.mcmaster.ca/download/6/prevalence-v{vv}.tar.bz2"
        ));
        sh(&format!("mkdir -p {card_variants}"));
        sh(&format!("tar xf {variants} -C {card_variants}"));
        sh(&format!("gunzip {verbose} {card_variants}/*.gz"));
    }
    sh(&format!("{exe} card_annotation --input {card_data}/card.json"));
    if !canonical {
        sh(&format!(
            "{exe} wildcard_annotation --input_directory {card_variants} --version {vv} --card_json {card_data}/card.json"
        ));
    }
    sh(&format!("{exe} clean {dbg} {loc}"));
    if !canonical {
        sh(&format!(
            "{exe} load --card_json {card_data}/card.json --card_annotation card_database_v{cv}.fasta --card_annotation_all_models card_database_v{cv}_all.fasta --wildcard_index {card_variants}/index-for-model-sequences.txt --wildcard_version {vv} --wildcard_annotation wildcard_database_v{vv}.fasta --wildcard_annotation_all_models wildcard_database_v{vv}_all.fasta --kmer_database {card_variants}/61_kmer_db.json --amr_kmers {card_variants}/all_amr_61mers.txt --kmer_size 61 {loc} {dbg}"
        ));
    } else {
        sh(&format!(
            "{exe} load --card_json {card_data}/card.json --card_annotation card_database_v{cv}.fasta --card_annotation_all_models card_database_v{cv}_all.fasta {loc} {dbg}"
        ));
    }
    sh(&format!("{exe} database -v --all {loc}"));
    if clean_after {
        sh(&format!("rm {data}"));
        if !canonical {
            sh(&format!("rm {variants}"));
        }
        sh(&format!("rm -r {d}"));
        sh(&format!("rm card_database_v{cv}.fasta card_database_v{cv}_all.fasta"));
        if !canonical {
            sh(&format!("rm wildcard_database_v{vv}.fasta wildcard_database_v{vv}_all.fasta"));
        }
    }
    crate::info!("=================================== DONE ===================================");
    Ok(())
}

#[allow(dead_code)]
fn _paths() -> (PathBuf, PathBuf) {
    (db_path(), data_path())
}
