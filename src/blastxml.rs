//! Streaming BLAST XML (`-outfmt 5`) reader with Biopython `NCBIXML.parse` semantics.

use crate::pycsv::universal_newlines;
use anyhow::{anyhow, bail, Context, Result};
use quick_xml::events::Event;
use quick_xml::reader::Reader;
use std::io::BufReader;
use std::path::Path;

#[derive(Clone, Debug, Default)]
pub struct Hsp {
    pub bits: f64,
    pub expect: f64,
    pub identities: i64,
    pub query_start: i64,
    pub query_end: i64,
    pub sbjct_start: i64,
    pub sbjct_end: i64,
    pub query: String,
    pub sbjct: String,
    pub mtch: String,
}

#[derive(Clone, Debug, Default)]
pub struct Alignment {
    /// `hit_id + " " + hit_def`
    pub title: String,
    pub hit_id: String,
    pub hit_def: String,
    pub hsps: Vec<Hsp>,
}

#[derive(Clone, Debug, Default)]
pub struct BlastRecord {
    /// `Iteration_query-def` (falls back to `BlastOutput_query-def` when empty)
    pub query: String,
    pub alignments: Vec<Alignment>,
}

fn py_float(s: &str, what: &str) -> Result<f64> {
    crate::py::py_float(s).ok_or_else(|| anyhow!("could not convert {what} '{s}' to float"))
}
fn py_int(s: &str, what: &str) -> Result<i64> {
    crate::py::py_int_i64(s).ok_or_else(|| anyhow!("invalid literal for int() for {what}: '{s}'"))
}

/// Parse `path`, calling `on_record` for every `<Iteration>` in document order.
pub fn parse<F: FnMut(BlastRecord) -> Result<()>>(path: &Path, mut on_record: F) -> Result<()> {
    let file = std::fs::File::open(path).with_context(|| format!("cannot open {}", path.display()))?;
    let mut reader = Reader::from_reader(BufReader::with_capacity(1 << 20, file));
    reader.config_mut().trim_text(false);
    let mut buf = Vec::new();
    let mut text = String::new();
    let mut header_query = String::new();
    let mut rec: Option<BlastRecord> = None;
    let mut saw_root = false;

    let end = |name: &[u8], text: &str, rec: &mut Option<BlastRecord>, header_query: &mut String| -> Result<Option<BlastRecord>> {
        match name {
            b"BlastOutput_query-def" => *header_query = text.to_string(),
            b"Iteration" => {
                if let Some(mut r) = rec.take() {
                    if r.query.is_empty() {
                        r.query = header_query.clone();
                    }
                    return Ok(Some(r));
                }
            }
            _ => {
                let r = match rec.as_mut() {
                    Some(r) => r,
                    None => return Ok(None),
                };
                match name {
                    b"Iteration_query-def" => r.query = text.to_string(),
                    b"Hit_id" => {
                        let a = r.alignments.last_mut().ok_or_else(|| anyhow!("Hit_id outside Hit"))?;
                        a.hit_id = text.to_string();
                        a.title = format!("{text} ");
                    }
                    b"Hit_def" => {
                        let a = r.alignments.last_mut().ok_or_else(|| anyhow!("Hit_def outside Hit"))?;
                        a.hit_def = text.to_string();
                        a.title.push_str(text);
                    }
                    _ => {
                        let hsp = match r.alignments.last_mut().and_then(|a| a.hsps.last_mut()) {
                            Some(h) => h,
                            None => return Ok(None),
                        };
                        match name {
                            b"Hsp_bit-score" => hsp.bits = py_float(text, "Hsp_bit-score")?,
                            b"Hsp_evalue" => hsp.expect = py_float(text, "Hsp_evalue")?,
                            b"Hsp_query-from" => hsp.query_start = py_int(text, "Hsp_query-from")?,
                            b"Hsp_query-to" => hsp.query_end = py_int(text, "Hsp_query-to")?,
                            b"Hsp_hit-from" => hsp.sbjct_start = py_int(text, "Hsp_hit-from")?,
                            b"Hsp_hit-to" => hsp.sbjct_end = py_int(text, "Hsp_hit-to")?,
                            b"Hsp_identity" => hsp.identities = py_int(text, "Hsp_identity")?,
                            b"Hsp_qseq" => hsp.query = text.to_string(),
                            b"Hsp_hseq" => hsp.sbjct = text.to_string(),
                            b"Hsp_midline" => {
                                hsp.mtch = text.to_string();
                                let n = hsp.mtch.chars().count();
                                if n != hsp.query.chars().count() || n != hsp.sbjct.chars().count() {
                                    bail!("AssertionError: midline length differs from alignment length");
                                }
                            }
                            _ => {}
                        }
                    }
                }
            }
        }
        Ok(None)
    };

    let start = |name: &[u8], rec: &mut Option<BlastRecord>| -> Result<()> {
        match name {
            b"Iteration" => *rec = Some(BlastRecord::default()),
            b"Hit" => {
                if let Some(r) = rec.as_mut() {
                    r.alignments.push(Alignment::default());
                }
            }
            b"Hsp" => {
                if let Some(a) = rec.as_mut().and_then(|r| r.alignments.last_mut()) {
                    a.hsps.push(Hsp::default());
                }
            }
            _ => {}
        }
        Ok(())
    };

    loop {
        match reader.read_event_into(&mut buf) {
            Ok(Event::Start(e)) => {
                if !saw_root {
                    saw_root = true;
                    if e.name().as_ref() != b"BlastOutput" {
                        bail!("Invalid root node name: {}. Root node should be either BlastOutput or BlastXML2",
                            String::from_utf8_lossy(e.name().as_ref()));
                    }
                }
                text.clear();
                start(e.name().as_ref(), &mut rec)?;
            }
            Ok(Event::Empty(e)) => {
                text.clear();
                let name = e.name().as_ref().to_vec();
                start(&name, &mut rec)?;
                if let Some(r) = end(&name, "", &mut rec, &mut header_query)? {
                    on_record(r)?;
                }
            }
            Ok(Event::Text(t)) => {
                let s = t.unescape().map_err(|e| anyhow!("xml text error: {e}"))?;
                text.push_str(&s);
            }
            Ok(Event::CData(t)) => {
                text.push_str(&String::from_utf8_lossy(&t.into_inner()));
            }
            Ok(Event::End(e)) => {
                let value = universal_newlines(&text).into_owned();
                text.clear();
                if let Some(r) = end(e.name().as_ref(), &value, &mut rec, &mut header_query)? {
                    on_record(r)?;
                }
            }
            Ok(Event::Eof) => break,
            Ok(_) => {}
            Err(e) => bail!("error parsing {} at position {}: {}", path.display(), reader.buffer_position(), e),
        }
        buf.clear();
    }
    if !saw_root {
        bail!("Your XML file was empty");
    }
    Ok(())
}

#[cfg(test)]
mod bench {
    /// `RRGI_BENCH_XML=/path/to.xml cargo test --release bench_parse -- --nocapture`
    #[test]
    fn bench_parse() {
        let Ok(p) = std::env::var("RRGI_BENCH_XML") else { return };
        let t = std::time::Instant::now();
        let (mut recs, mut hsps) = (0u64, 0u64);
        super::parse(std::path::Path::new(&p), |r| {
            recs += 1;
            hsps += r.alignments.iter().map(|a| a.hsps.len() as u64).sum::<u64>();
            Ok(())
        })
        .unwrap();
        println!("parsed {recs} records / {hsps} hsps in {:.2}s", t.elapsed().as_secs_f64());
    }
}
