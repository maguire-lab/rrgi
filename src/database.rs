//! BLAST/DIAMOND database construction from card.json (app/Database.py).

use crate::py::{item, path, py_isdigit, Val};
use crate::pyjson;
use crate::settings::{locations, run_tool};
use anyhow::{anyhow, bail, Context, Result};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

pub struct Database {
    pub db: PathBuf,
    pub data: PathBuf,
}

fn join_strs(v: &[Val]) -> Result<String> {
    let mut parts = Vec::with_capacity(v.len());
    for x in v {
        match x {
            Val::Str(s) => parts.push(s.as_str()),
            other => bail!("TypeError: sequence item: expected str instance, {} found", other.py_repr()),
        }
    }
    Ok(parts.join(","))
}

/// `[d[k] for k in d]` for the SNP param_value dict.
fn snp_values(model: &Val) -> Result<Vec<Val>> {
    let pv = path(model, &["model_param", "snp", "param_value"])?;
    match pv {
        Val::Dict(d) => Ok(d.values().cloned().collect()),
        Val::List(l) => bail!("TypeError: list indices must be integers ({} items)", l.len()),
        other => bail!("TypeError: '{}' is not iterable", other.py_repr()),
    }
}

fn sequences(model: &Val) -> Result<Vec<(String, &Val)>> {
    let seqs = path(model, &["model_sequences", "sequence"])?;
    match seqs {
        Val::Dict(d) => Ok(d.iter().map(|(k, v)| (k.clone(), v)).collect()),
        other => bail!("TypeError: model_sequences.sequence is {}", other.py_repr()),
    }
}

fn warn_omit(model: &Val, what: &str) {
    let id = model.get("model_id").map(|v| v.py_str()).unwrap_or_default();
    let name = model.get("model_name").map(|v| v.py_str()).unwrap_or_default();
    crate::warning!("No {} for model ({}, {}). RGI will omit this model and keep running.", what, id, name);
    crate::info!("Please let the CARD Admins know! Email: card@mcmaster.ca");
}

impl Database {
    pub fn new(local: bool) -> Self {
        let (db, data) = locations(local);
        Database { db, data }
    }

    pub fn build_databases(&self) -> Result<()> {
        self.write_fasta_from_json()?;
        // No protein BLAST database: DIAMOND does all protein alignment. `.ncbirc` is still
        // written, because the rRNA gene variant models are still called with blastn.
        self.make_diamond_database()?;
        self.create_blast_config()?;
        self.write_fasta_from_json_rna()?;
        Ok(())
    }

    fn load_card(&self) -> Result<Val> {
        pyjson::load_file(&self.data.join("card.json"))
    }

    fn create_blast_config(&self) -> Result<()> {
        let config = self.db.join(".ncbirc");
        if !config.exists() {
            crate::info!("create config_file: {}", config.display());
            std::fs::write(&config, "export BLAST_USAGE_REPORT=false\n")?;
        } else {
            crate::info!("blast config file exists");
        }
        Ok(())
    }

    pub fn make_diamond_database(&self) -> Result<()> {
        let fsa = self.db.join("proteindb.fsa");
        if fsa.is_file() && self.db.join("protein.db.dmnd").exists() {
            crate::info!("diamond DB exists");
            return Ok(());
        }
        crate::info!("create diamond DB.");
        let out = self.db.join("protein.db");
        run_tool(
            "diamond",
            &["makedb", "--quiet", "--in", &fsa.to_string_lossy(), "--db", &out.to_string_lossy()],
            true,
            false,
        )?;
        Ok(())
    }

    /// `Database.make_custom_db` (nucleotide BLAST database of the query contigs).
    pub fn make_custom_db(in_file: &Path, out_file: &Path) -> Result<()> {
        run_tool(
            "makeblastdb",
            &["-in", &in_file.to_string_lossy(), "-dbtype", "nucl", "-out", &out_file.to_string_lossy()],
            true,
            false,
        )?;
        Ok(())
    }

    pub fn write_fasta_from_json(&self) -> Result<()> {
        let fsa = self.db.join("proteindb.fsa");
        if fsa.is_file() {
            return Ok(());
        }
        let j = self.load_card().map_err(|e| {
            crate::error!("{}", e);
            e
        })?;
        let jd = j.as_dict().ok_or_else(|| anyhow!("card.json is not an object"))?;
        let mut fout = BufWriter::new(std::fs::File::create(&fsa).with_context(|| format!("cannot write {}", fsa.display()))?);
        for (i, m) in jd {
            if !py_isdigit(i) {
                continue;
            }
            let mt = item(m, "model_type_id")?;
            let mt = mt.as_str();
            if mt == Some("40292") {
                let pass = match path(m, &["model_param", "blastp_bit_score", "param_value"]) {
                    Ok(v) => v.py_str(),
                    Err(_) => {
                        warn_omit(m, "bitscore");
                        continue;
                    }
                };
                let r: Result<()> = (|| {
                    for (seq, s) in sequences(m)? {
                        writeln!(fout, ">{}_{} | model_type_id: 40292 | pass_bitscore: {} | {}", i, seq, pass, item(m, "ARO_name")?.py_str())?;
                        writeln!(fout, "{}", path(s, &["protein_sequence", "sequence"])?.py_str())?;
                    }
                    Ok(())
                })();
                if r.is_err() {
                    warn_omit(m, "model sequences");
                }
            } else if mt == Some("40293") || mt == Some("41091") {
                let mtid = mt.unwrap_or_default();
                let pass = match path(m, &["model_param", "blastp_bit_score", "param_value"]) {
                    Ok(v) => v.py_str(),
                    Err(_) => {
                        warn_omit(m, "bitscore");
                        continue;
                    }
                };
                let snp_list = match snp_values(m) {
                    Ok(v) => v,
                    Err(_) => {
                        warn_omit(m, "snp");
                        Vec::new()
                    }
                };
                let r: Result<()> = (|| {
                    for (seq, s) in sequences(m)? {
                        if !snp_list.is_empty() {
                            let header = format!(
                                ">{}_{} | model_type_id: {} | pass_bit_score: {} | SNP: {} | {}\n",
                                i,
                                seq,
                                mtid,
                                pass,
                                join_strs(&snp_list)?,
                                item(m, "ARO_name")?.py_str()
                            );
                            fout.write_all(header.as_bytes())?;
                            writeln!(fout, "{}", path(s, &["protein_sequence", "sequence"])?.py_str())?;
                        }
                    }
                    Ok(())
                })();
                if r.is_err() {
                    warn_omit(m, "model sequences");
                }
            }
        }
        fout.flush()?;
        Ok(())
    }

    /// RGI's `complementary_strand`: complement *without* reversing; unknown bases are a KeyError.
    fn complementary_strand(s: &str) -> Result<String> {
        s.chars()
            .map(|c| {
                Ok(match c {
                    'T' => 'A',
                    'A' => 'T',
                    'G' => 'C',
                    'C' => 'G',
                    'N' => 'N',
                    'M' => 'K',
                    'K' => 'M',
                    'R' => 'Y',
                    'Y' => 'R',
                    'S' => 'S',
                    'W' => 'W',
                    'B' => 'V',
                    'V' => 'B',
                    'H' => 'D',
                    'D' => 'H',
                    other => bail!("KeyError: '{other}'"),
                })
            })
            .collect()
    }

    pub fn write_fasta_from_json_rna(&self) -> Result<()> {
        let fsa = self.db.join("rnadb.fsa");
        if fsa.is_file() {
            return Ok(());
        }
        let j = self.load_card()?;
        let jd = j.as_dict().ok_or_else(|| anyhow!("card.json is not an object"))?;
        let mut snp16: Vec<String> = Vec::new();
        let mut snp23: Vec<String> = Vec::new();
        let mut fout = BufWriter::new(std::fs::File::create(&fsa)?);
        // `snpList` is unbound until the end of the first loop iteration.
        let mut snp_list: Option<Vec<Val>> = None;
        for (i, m) in jd {
            if py_isdigit(i) && item(m, "model_type_id")?.as_str() == Some("40295") {
                match path(m, &["model_param", "blastn_bit_score", "param_value"]) {
                    Err(_) => warn_omit(m, "bitscore"),
                    Ok(pass) => {
                        let pass = pass.py_str();
                        let mp = item(m, "model_param")?.as_dict().ok_or_else(|| anyhow!("model_param"))?;
                        if mp.contains_key("snp") {
                            let list = snp_values(m)?;
                            let aro = item(m, "ARO_name")?.as_str().ok_or_else(|| anyhow!("ARO_name"))?.to_string();
                            for s in &list {
                                let s = s.as_str().ok_or_else(|| anyhow!("TypeError: snp"))?.to_string();
                                if aro.contains("16S") && !snp16.contains(&s) {
                                    snp16.push(s.clone());
                                }
                                if aro.contains("23S") && !snp23.contains(&s) {
                                    snp23.push(s.clone());
                                }
                            }
                            snp_list = Some(list);
                        }
                        let current = snp_list.as_ref().ok_or_else(|| anyhow!("NameError: name 'snpList' is not defined"))?;
                        if !current.is_empty() {
                            for (seq, s) in sequences(m)? {
                                let dna = item(s, "dna_sequence")?;
                                let header = format!(
                                    ">{}_{} | model_type_id: 40295 | pass_bit_score: {} | SNP: {} | {}\n",
                                    i,
                                    seq,
                                    pass,
                                    join_strs(current)?,
                                    item(m, "ARO_name")?.py_str()
                                );
                                if item(dna, "strand")?.as_str() == Some("-") {
                                    let comp = Self::complementary_strand(item(dna, "sequence")?.as_str().unwrap_or(""))?;
                                    fout.write_all(header.as_bytes())?;
                                    writeln!(fout, "{comp}")?;
                                } else {
                                    fout.write_all(header.as_bytes())?;
                                    writeln!(fout, "{}", item(dna, "sequence")?.py_str())?;
                                }
                            }
                        }
                    }
                }
            }
            snp_list = Some(Vec::new());
        }
        fout.flush()?;
        drop(fout);
        snp16.sort();
        snp23.sort();
        std::fs::write(self.db.join("16s_rRNA.txt"), snp16.join(",\n"))?;
        std::fs::write(self.db.join("23s_rRNA.txt"), snp23.join(",\n"))?;
        Ok(())
    }
}
