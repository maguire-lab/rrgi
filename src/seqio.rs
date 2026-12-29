//! Sequence I/O mirroring the Python libraries RGI uses:
//! Biopython `SeqIO.parse(..., "fasta")`, pyfaidx `Fasta(...).get_spliced_seq`
//! and Biopython translation with NCBI table 11.

use crate::codon_table::TABLE11;
use crate::py::{py_rstrip, py_split_ws};
use crate::pycsv::{py_lines, universal_newlines};
use anyhow::{anyhow, bail, Context, Result};
use indexmap::IndexMap;
use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::sync::OnceLock;

#[derive(Clone, Debug)]
pub struct Record {
    pub id: String,
    pub description: String,
    pub seq: String,
}

/// Biopython `SeqIO.parse(text, "fasta")` (SimpleFastaParser + first-word id).
pub fn parse_fasta_str(text: &str) -> Vec<Record> {
    let text = universal_newlines(text);
    let mut out = Vec::new();
    let mut title: Option<String> = None;
    let mut lines: Vec<&str> = Vec::new();
    let finish = |title: &str, lines: &[&str], out: &mut Vec<Record>| {
        let seq: String = lines.concat().replace([' ', '\r'], "");
        let id = py_split_ws(title).first().map(|s| s.to_string()).unwrap_or_default();
        out.push(Record { id, description: title.to_string(), seq });
    };
    for line in py_lines(&text) {
        if line.starts_with('>') {
            if let Some(t) = title.take() {
                finish(&t, &lines, &mut out);
            }
            lines.clear();
            let body = line.strip_prefix('>').unwrap_or(line);
            title = Some(py_rstrip(body).to_string());
        } else if title.is_some() {
            lines.push(py_rstrip(line));
        }
    }
    if let Some(t) = title {
        finish(&t, &lines, &mut out);
    }
    out
}

pub fn read_fasta(path: &Path) -> Result<Vec<Record>> {
    let mut out = Vec::new();
    for_each_fasta(path, |r| {
        out.push(r);
        Ok(())
    })?;
    Ok(out)
}

/// `SeqIO.parse`, one record at a time, holding only the record in hand.
///
/// Identical to `parse_fasta_str` on the same file: universal-newline translation is local, since
/// a `\r\n` pair cannot straddle a `\n`-terminated read, so translating each read segment and
/// splitting it is the same as translating the whole file and splitting that. The wildcard variant
/// FASTAs run to hundreds of MB, where `read_fasta` would hold the text and every record at once.
pub fn for_each_fasta<F: FnMut(Record) -> Result<()>>(path: &Path, mut on_record: F) -> Result<()> {
    let file = std::fs::File::open(path).with_context(|| format!("cannot read {}", path.display()))?;
    let mut rd = std::io::BufReader::with_capacity(1 << 20, file);
    let mut raw: Vec<u8> = Vec::new();
    let mut title: Option<String> = None;
    let mut seq = String::new();
    loop {
        raw.clear();
        if std::io::BufRead::read_until(&mut rd, b'\n', &mut raw)? == 0 {
            break;
        }
        let chunk = std::str::from_utf8(&raw).map_err(|e| anyhow!("{}: {}", path.display(), e))?;
        let translated = universal_newlines(chunk);
        for line in translated.split_inclusive('\n') {
            if line.starts_with('>') {
                if let Some(t) = title.take() {
                    on_record(finish_record(&t, std::mem::take(&mut seq)))?;
                }
                seq.clear();
                let body = line.strip_prefix('>').unwrap_or(line);
                title = Some(py_rstrip(body).to_string());
            } else if title.is_some() {
                seq.push_str(py_rstrip(line));
            }
        }
    }
    if let Some(t) = title {
        on_record(finish_record(&t, seq))?;
    }
    Ok(())
}

fn finish_record(title: &str, seq: String) -> Record {
    let seq = if seq.contains([' ', '\r']) { seq.replace([' ', '\r'], "") } else { seq };
    let id = py_split_ws(title).first().map(|s| s.to_string()).unwrap_or_default();
    Record { id, description: title.to_string(), seq }
}

/// `{record.id: str(record.seq)}` (later duplicates overwrite, first position kept).
pub fn fasta_dict(path: &Path) -> Result<IndexMap<String, String>> {
    let mut d = IndexMap::new();
    if std::fs::metadata(path)?.len() != 0 {
        for_each_fasta(path, |r| {
            d.insert(r.id, r.seq);
            Ok(())
        })?;
    }
    Ok(d)
}

// ------------------------------------------------------------------ pyfaidx

#[derive(Clone, Debug)]
struct FaiRec {
    rlen: i64,
    offset: i64,
    lenc: i64,
    lenb: i64,
    bend: i64,
}

/// Emulation of `pyfaidx.Fasta(path, sequence_always_upper=False,
/// read_long_names=False, one_based_attributes=True)` restricted to what RGI uses.
pub struct Faidx {
    data: Vec<u8>,
    index: HashMap<String, FaiRec>,
}

impl Faidx {
    pub fn open(path: &Path) -> Result<Faidx> {
        let name = path.to_string_lossy().to_lowercase();
        if name.ends_with(".bz2") || name.ends_with(".zip") || name.ends_with(".gz") {
            bail!("Compressed FASTA is only supported in BGZF format.");
        }
        let data = std::fs::read(path)?;
        let fai = PathBuf::from(format!("{}.fai", path.display()));
        let stale_or_missing = match (std::fs::metadata(&fai), std::fs::metadata(path)) {
            (Ok(i), Ok(f)) => match (i.modified(), f.modified()) {
                (Ok(im), Ok(fm)) => fm > im,
                _ => false,
            },
            _ => true,
        };
        if stale_or_missing {
            let text = build_fai(&data, path)?;
            std::fs::write(&fai, text).map_err(|_| {
                anyhow!(
                    "{} may not be writable. Please use Fasta(rebuild=False), Faidx(rebuild=False) or faidx --no-rebuild.",
                    fai.display()
                )
            })?;
        }
        let fai_text = std::fs::read_to_string(&fai)?;
        let mut index = HashMap::new();
        for line in fai_text.lines() {
            let line = line.trim_end();
            let parts: Vec<&str> = line.split('\t').collect();
            if parts.len() != 5 {
                bail!("invalid fai line: {line}");
            }
            let p = |s: &str| s.trim().parse::<i64>().map_err(|e| anyhow!("{e}"));
            let (rlen, offset, lenc, lenb) = (p(parts[1])?, p(parts[2])?, p(parts[3])?, p(parts[4])?);
            let newlines = if lenc != 0 {
                ((rlen as f64 / lenc as f64).ceil() as i64) * (lenb - lenc)
            } else {
                0
            };
            let bend = offset + newlines + rlen;
            let key = parts[0].to_string();
            if index.contains_key(&key) {
                bail!("Duplicate key \"{key}\"");
            }
            index.insert(key, FaiRec { rlen, offset, lenc, lenb, bend });
        }
        Ok(Faidx { data, index })
    }

    /// `len(Fasta)`: the cumulative length of all records (drives `if genes:`).
    pub fn total_len(&self) -> i64 {
        self.index.values().map(|r| r.rlen).sum()
    }

    /// `str(get_spliced_seq(name, [[start, end]]))` -- 1-based inclusive, non-strict bounds.
    pub fn fetch(&self, name: &str, start: i64, end: i64) -> Result<String> {
        let i = self
            .index
            .get(name)
            .ok_or_else(|| anyhow!("Requested rname {name} does not exist! Please check your FASTA file."))?;
        let start0 = start - 1;
        if start0 < 0 {
            bail!("Requested start coordinate must be greater than 1.");
        }
        let seq_len = end - start0;
        let newlines_before = if start0 > 0 && i.lenc != 0 {
            ((start0 - 1) as f64 / i.lenc as f64) as i64
        } else {
            0
        };
        let newlines_to_end = if i.lenc != 0 { (end as f64 / i.lenc as f64) as i64 } else { 0 };
        let newlines_inside = newlines_to_end - newlines_before;
        let newline_blen = i.lenb - i.lenc;
        let mut seq_blen = newlines_inside * newline_blen + seq_len;
        let bstart = i.offset + newlines_before * newline_blen + start0;
        if bstart + seq_blen > i.bend {
            seq_blen = i.bend - bstart;
        }
        let raw = if seq_blen > 0 {
            let s = bstart.max(0) as usize;
            let e = ((bstart + seq_blen) as usize).min(self.data.len());
            if s >= e {
                String::new()
            } else {
                String::from_utf8_lossy(&self.data[s..e]).into_owned()
            }
        } else {
            String::new()
        };
        Ok(raw.replace(['\n', '\r'], ""))
    }
}

fn check_bad_lines(bad_lines: &[(i64, i64)], i: i64, blen: i64) -> bool {
    for &(_, lb) in bad_lines {
        if lb > blen {
            return false;
        }
    }
    match bad_lines.len() {
        0 => true,
        1 => bad_lines[0].0 == i,
        2 => {
            if bad_lines[0].0 == i {
                false
            } else {
                // a short last line followed by a blank last line
                bad_lines[1].0 == i
                    && (bad_lines[1].1 == 1 || bad_lines[1].1 == 2)
                    && bad_lines[0].0 + 1 == i
                    && 1 < bad_lines[0].1
                    && bad_lines[0].1 < blen
            }
        }
        _ => false,
    }
}

/// pyfaidx `Faidx.build_index` producing the .fai text.
fn build_fai(data: &[u8], path: &Path) -> Result<String> {
    let mut out = String::new();
    let mut rname: Option<String> = None;
    let mut offset: i64 = 0;
    let mut rlen: i64 = 0;
    let mut blen: i64 = 0;
    let mut clen: i64 = 0;
    let mut bad_lines: Vec<(i64, i64)> = Vec::new();
    let mut thisoffset = offset;
    let mut valid_entry = false;
    let mut lastline: Option<i64> = None;
    for (i, raw) in data.split_inclusive(|b| *b == b'\n').enumerate() {
        let i = i as i64;
        let line_blen = raw.len() as i64;
        let line = String::from_utf8(raw.to_vec()).map_err(|e| anyhow!("{e}"))?;
        let line_clen = line.trim_end_matches(['\n', '\r']).chars().count() as i64;
        lastline = Some(i);
        let first = line.chars().next().unwrap_or('\n');
        if rname.is_none() && first != '>' {
            if first == ';' || crate::py::py_strip(&line).is_empty() {
                offset += line_blen;
                continue;
            }
            bail!(
                "Unexpected text before the first sequence definition line in {} at line {}.",
                path.display(),
                i + 1
            );
        }
        if first == '>' {
            valid_entry = check_bad_lines(&bad_lines, i - 1, blen);
            if valid_entry {
                if let Some(r) = &rname {
                    out.push_str(&format!("{r}\t{rlen}\t{thisoffset}\t{clen}\t{blen}\n"));
                }
            } else {
                bail!(
                    "Line length of fasta file is not consistent! Inconsistent line found in >{} at line {}.",
                    rname.clone().unwrap_or_default(),
                    bad_lines[0].0 + 1
                );
            }
            blen = 0;
            rlen = 0;
            clen = 0;
            bad_lines.clear();
            let header = line.trim_end_matches(['\n', '\r']);
            rname = match py_split_ws(&header[1..]).first() {
                Some(s) => Some(s.to_string()),
                None => bail!("Bad sequence name {header} at line {i}."),
            };
            offset += line_blen;
            thisoffset = offset;
        } else {
            if blen == 0 {
                blen = line_blen;
            }
            if clen == 0 {
                clen = line_clen;
            }
            if line_blen != blen || line_blen == 1 {
                let recorded = if line_clen == 0 && line_blen == 2 { 1 } else { line_blen };
                bad_lines.push((i, recorded));
            }
            offset += line_blen;
            rlen += line_clen;
        }
    }
    if !valid_entry {
        bail!(
            "The FASTA file {} does not contain a valid sequence. Check that sequence definition lines start with '>'.",
            path.display()
        );
    }
    if let Some(last) = lastline {
        if check_bad_lines(&bad_lines, last, blen) {
            out.push_str(&format!(
                "{}\t{}\t{}\t{}\t{}\n",
                rname.clone().unwrap_or_default(),
                rlen,
                thisoffset,
                clen,
                blen
            ));
        } else {
            bail!(
                "Line length of fasta file is not consistent! Inconsistent line found in >{} at line {}.",
                rname.clone().unwrap_or_default(),
                bad_lines[0].0 + 1
            );
        }
    }
    Ok(out)
}

// -------------------------------------------------------------- translation

struct CodonInfo {
    aa: u8,
    start: bool,
    stop: bool,
}

fn codon_map() -> &'static HashMap<[u8; 3], CodonInfo> {
    static MAP: OnceLock<HashMap<[u8; 3], CodonInfo>> = OnceLock::new();
    MAP.get_or_init(|| {
        TABLE11
            .iter()
            .map(|(c, aa, start, stop)| (**c, CodonInfo { aa: *aa, start: *start, stop: *stop }))
            .collect()
    })
}

fn codon_key(c: &[char]) -> Option<[u8; 3]> {
    if c.len() != 3 || !c.iter().all(|x| x.is_ascii()) {
        return None;
    }
    Some([c[0] as u8, c[1] as u8, c[2] as u8])
}

/// Biopython `Seq(seq).translate(table=11, cds=cds)` (gap "-"); `Err` = TranslationError.
pub fn translate11(seq: &str, cds: bool) -> Result<String> {
    translate11_gap(seq, cds, true)
}

/// Biopython module function `Bio.Seq.translate(str, table=11, cds=cds)`: on a plain string
/// the gap character is None, so "---" is an invalid codon.
pub fn translate11_str(seq: &str, cds: bool) -> Result<String> {
    translate11_gap(seq, cds, false)
}

fn translate11_gap(seq: &str, cds: bool, gap: bool) -> Result<String> {
    let upper: Vec<char> = seq.to_uppercase().chars().collect();
    let map = codon_map();
    let mut n = upper.len();
    let mut body: &[char] = &upper;
    let mut aas = String::with_capacity(n / 3 + 1);
    if cds {
        let first = codon_key(&upper[..upper.len().min(3)]);
        if !first.and_then(|k| map.get(&k)).map(|c| c.start).unwrap_or(false) {
            bail!("First codon is not a start codon");
        }
        if n % 3 != 0 {
            bail!("Sequence length {n} is not a multiple of three");
        }
        let last = codon_key(&upper[n - 3..]);
        if !last.and_then(|k| map.get(&k)).map(|c| c.stop).unwrap_or(false) {
            bail!("Final codon is not a stop codon");
        }
        if n < 6 {
            body = &[];
            n = 0;
        } else {
            body = &upper[3..n - 3];
            n -= 6;
        }
        aas.push('M');
    }
    let mut i = 0;
    while i + 3 <= n - n % 3 {
        let info = codon_key(&body[i..i + 3]).and_then(|k| map.get(&k)).filter(|_| gap || body[i..i + 3] != ['-'; 3]);
        match info {
            Some(ci) if cds && ci.stop => bail!("Extra in frame stop codon found."),
            Some(ci) if ci.aa != 0 => aas.push(ci.aa as char),
            _ => bail!("Codon '{}' is invalid", body[i..i + 3].iter().collect::<String>()),
        }
        i += 3;
    }
    Ok(aas)
}

/// Biopython `Seq(s).reverse_complement()` (IUPAC aware, case preserving).
pub fn reverse_complement(s: &str) -> String {
    s.chars()
        .rev()
        .map(|c| match c {
            'A' => 'T',
            'C' => 'G',
            'G' => 'C',
            'T' => 'A',
            'U' => 'A',
            'M' => 'K',
            'R' => 'Y',
            'W' => 'W',
            'S' => 'S',
            'Y' => 'R',
            'K' => 'M',
            'V' => 'B',
            'H' => 'D',
            'D' => 'H',
            'B' => 'V',
            'X' => 'X',
            'N' => 'N',
            'a' => 't',
            'c' => 'g',
            'g' => 'c',
            't' => 'a',
            'u' => 'a',
            'm' => 'k',
            'r' => 'y',
            'w' => 'w',
            's' => 's',
            'y' => 'r',
            'k' => 'm',
            'v' => 'b',
            'h' => 'd',
            'd' => 'h',
            'b' => 'v',
            'x' => 'x',
            'n' => 'n',
            other => other,
        })
        .collect()
}

#[cfg(test)]
mod stream_tests {
    use super::*;

    /// The streaming reader must agree with the whole-file parser on every shape of input,
    /// since both feed byte-exact output.
    #[test]
    fn streaming_matches_the_whole_file_parser() {
        let cases: &[&str] = &[
            "",
            ">a\nACGT\n",
            ">a\nACGT",
            ">a\r\nACGT\r\n>b\r\nTTTT\r\n",
            ">a\rACGT\r>b\rTTTT\r",
            ">a desc here\nAC GT\nAC\n>b\n\n>c\nTT\n",
            "junk before the first header\n>a\nACGT\n",
            ">a\n\n\nACGT\n\n>b\nTT\n",
            ">only a header\n",
            ">a   \t \nACGT\n",
            ">a\nacgt\r\nACGT\r\n",
            ">dup\nAAAA\n>dup\nCCCC\n",
            "\n\n>a\nACGT\n",
            ">a\nACGT\n>b\r\nGGGG\rTTTT\n",
        ];
        let dir = std::env::temp_dir().join(format!("rrgi_fasta_stream_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        for (i, text) in cases.iter().enumerate() {
            let path = dir.join(format!("case{i}.fa"));
            std::fs::write(&path, text).unwrap();
            let want = parse_fasta_str(text);
            let mut got = Vec::new();
            for_each_fasta(&path, |r| {
                got.push(r);
                Ok(())
            })
            .unwrap();
            assert_eq!(got.len(), want.len(), "record count, case {i}: {text:?}");
            for (g, w) in got.iter().zip(want.iter()) {
                assert_eq!((&g.id, &g.description, &g.seq), (&w.id, &w.description, &w.seq), "case {i}: {text:?}");
            }
        }
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn streaming_stops_at_a_callback_error() {
        let dir = std::env::temp_dir().join(format!("rrgi_fasta_stop_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("x.fa");
        std::fs::write(&path, ">a\nAC\n>b\nGT\n>c\nTT\n").unwrap();
        let mut seen = 0;
        let err = for_each_fasta(&path, |_| {
            seen += 1;
            if seen == 2 {
                anyhow::bail!("stop here");
            }
            Ok(())
        });
        assert!(err.is_err());
        assert_eq!(seen, 2);
        std::fs::remove_dir_all(&dir).ok();
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn translate_like_biopython() {
        assert_eq!(translate11("ATGGCACGGAAGTGA", false).unwrap(), "MARK*");
        assert_eq!(translate11("GTGGCACGGAAGTGA", true).unwrap(), "MARK");
        assert_eq!(translate11("atgnnngcn", false).unwrap(), "MXA");
        assert_eq!(translate11("ATGCC", false).unwrap(), "M");
        assert!(translate11("AT-GCC", false).is_err());
        assert!(translate11("ATGTAAGCCTGA", true).is_err());
    }

    #[test]
    fn fasta_like_biopython() {
        let recs = parse_fasta_str("junk\n>a desc here \nAC GT\r\nNN\n>\nAA\n>b\n");
        assert_eq!(recs.len(), 3);
        assert_eq!(recs[0].id, "a");
        assert_eq!(recs[0].description, "a desc here");
        assert_eq!(recs[0].seq, "ACGTNN");
        assert_eq!(recs[1].id, "");
        assert_eq!(recs[2].seq, "");
    }
}
