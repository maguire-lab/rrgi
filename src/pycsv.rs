//! CPython `csv` module emulation (reader state machine and excel-dialect writer).

use crate::py::Val;
use anyhow::{bail, Result};
use std::io::Write;

/// A cell written by `csv.writer`: Python converts with `str()`, except `None` -> "".
pub enum Cell {
    S(String),
    V(Val),
}

impl Cell {
    fn text(&self) -> String {
        match self {
            Cell::S(s) => s.clone(),
            Cell::V(Val::None) => String::new(),
            Cell::V(v) => v.py_str(),
        }
    }
}

impl From<&str> for Cell {
    fn from(s: &str) -> Cell {
        Cell::S(s.to_string())
    }
}
impl From<String> for Cell {
    fn from(s: String) -> Cell {
        Cell::S(s)
    }
}
impl From<&String> for Cell {
    fn from(s: &String) -> Cell {
        Cell::S(s.clone())
    }
}
impl From<Val> for Cell {
    fn from(v: Val) -> Cell {
        Cell::V(v)
    }
}
impl From<&Val> for Cell {
    fn from(v: &Val) -> Cell {
        Cell::V(v.clone())
    }
}
impl From<i64> for Cell {
    fn from(i: i64) -> Cell {
        Cell::S(i.to_string())
    }
}
impl From<usize> for Cell {
    fn from(i: usize) -> Cell {
        Cell::S(i.to_string())
    }
}

/// `csv.writer(f, delimiter=..., dialect='excel')`: QUOTE_MINIMAL, doublequote, "\r\n".
pub struct CsvWriter<W: Write> {
    w: W,
    delim: char,
}

impl<W: Write> CsvWriter<W> {
    pub fn new(w: W, delim: char) -> Self {
        CsvWriter { w, delim }
    }

    pub fn writerow(&mut self, row: Vec<Cell>) -> Result<()> {
        let n = row.len();
        let mut line = String::new();
        for (i, cell) in row.into_iter().enumerate() {
            if i > 0 {
                line.push(self.delim);
            }
            let text = cell.text();
            let needs_quote = text
                .chars()
                .any(|c| c == self.delim || c == '"' || c == '\r' || c == '\n')
                // a row consisting of a single empty field is written as ""
                || (n == 1 && text.is_empty());
            if needs_quote {
                line.push('"');
                for c in text.chars() {
                    if c == '"' {
                        line.push('"');
                    }
                    line.push(c);
                }
                line.push('"');
            } else {
                line.push_str(&text);
            }
        }
        line.push_str("\r\n");
        self.w.write_all(line.as_bytes())?;
        Ok(())
    }

    pub fn into_inner(self) -> W {
        self.w
    }
}

/// Translate text the way Python's universal-newline text mode does.
pub fn universal_newlines(s: &str) -> std::borrow::Cow<'_, str> {
    if !s.contains('\r') {
        return std::borrow::Cow::Borrowed(s);
    }
    std::borrow::Cow::Owned(s.replace("\r\n", "\n").replace('\r', "\n"))
}

/// Split text into lines keeping the trailing '\n' (Python file iteration).
pub fn py_lines(s: &str) -> Vec<&str> {
    s.split_inclusive('\n').collect()
}

#[derive(Clone, Copy, PartialEq)]
enum St {
    StartRecord,
    StartField,
    InField,
    InQuotedField,
    QuoteInQuotedField,
    EatCrnl,
}

/// `csv.reader(lines, delimiter=d, quotechar=q)` with the excel dialect defaults
/// (doublequote=True, skipinitialspace=False, strict=False).
pub struct CsvReader<'a> {
    lines: std::vec::IntoIter<&'a str>,
    delim: char,
    quote: char,
}

impl<'a> CsvReader<'a> {
    /// `text` must already be universal-newline translated.
    pub fn new(text: &'a str, delim: char, quote: char) -> Self {
        CsvReader { lines: py_lines(text).into_iter(), delim, quote }
    }

    fn next_row(&mut self) -> Result<Option<Vec<String>>> {
        let mut fields: Vec<String> = Vec::new();
        let mut field = String::new();
        let mut field_len = 0usize;
        let mut state = St::StartRecord;
        let mut started = false;
        loop {
            let line = match self.lines.next() {
                Some(l) => l,
                None => {
                    // CPython: a partial record is only returned if a field is in progress.
                    if started && (field_len != 0 || state == St::InQuotedField) {
                        fields.push(std::mem::take(&mut field));
                        return Ok(Some(fields));
                    }
                    return Ok(None);
                }
            };
            started = true;
            // process each char then EOL (None)
            let chars = line.chars().map(Some).chain(std::iter::once(None));
            for c in chars {
                match state {
                    St::StartRecord => match c {
                        None => {}
                        Some('\n') | Some('\r') => state = St::EatCrnl,
                        Some(ch) => {
                            state = St::StartField;
                            self.start_field(ch, &mut state, &mut fields, &mut field, &mut field_len);
                        }
                    },
                    St::StartField => match c {
                        None => {
                            fields.push(std::mem::take(&mut field));
                            field_len = 0;
                            state = St::StartRecord;
                        }
                        Some('\n') | Some('\r') => {
                            fields.push(std::mem::take(&mut field));
                            field_len = 0;
                            state = St::EatCrnl;
                        }
                        Some(ch) => self.start_field(ch, &mut state, &mut fields, &mut field, &mut field_len),
                    },
                    St::InField => match c {
                        None => {
                            fields.push(std::mem::take(&mut field));
                            field_len = 0;
                            state = St::StartRecord;
                        }
                        Some('\n') | Some('\r') => {
                            fields.push(std::mem::take(&mut field));
                            field_len = 0;
                            state = St::EatCrnl;
                        }
                        Some(ch) if ch == self.delim => {
                            fields.push(std::mem::take(&mut field));
                            field_len = 0;
                            state = St::StartField;
                        }
                        Some(ch) => {
                            field.push(ch);
                            field_len += 1;
                        }
                    },
                    St::InQuotedField => match c {
                        None => {}
                        Some(ch) if ch == self.quote => state = St::QuoteInQuotedField,
                        Some(ch) => {
                            field.push(ch);
                            field_len += 1;
                        }
                    },
                    St::QuoteInQuotedField => match c {
                        Some(ch) if ch == self.quote => {
                            field.push(ch);
                            field_len += 1;
                            state = St::InQuotedField;
                        }
                        Some(ch) if ch == self.delim => {
                            fields.push(std::mem::take(&mut field));
                            field_len = 0;
                            state = St::StartField;
                        }
                        None => {
                            fields.push(std::mem::take(&mut field));
                            field_len = 0;
                            state = St::StartRecord;
                        }
                        Some('\n') | Some('\r') => {
                            fields.push(std::mem::take(&mut field));
                            field_len = 0;
                            state = St::EatCrnl;
                        }
                        Some(ch) => {
                            field.push(ch);
                            field_len += 1;
                            state = St::InField;
                        }
                    },
                    St::EatCrnl => match c {
                        Some('\n') | Some('\r') => {}
                        None => state = St::StartRecord,
                        Some(_) => bail!("new-line character seen in unquoted field"),
                    },
                }
            }
            if state == St::StartRecord {
                return Ok(Some(fields));
            }
        }
    }

    fn start_field(
        &self,
        ch: char,
        state: &mut St,
        fields: &mut Vec<String>,
        field: &mut String,
        field_len: &mut usize,
    ) {
        if ch == self.quote {
            *state = St::InQuotedField;
        } else if ch == self.delim {
            fields.push(std::mem::take(field));
            *field_len = 0;
        } else {
            field.push(ch);
            *field_len += 1;
            *state = St::InField;
        }
    }
}

impl<'a> Iterator for CsvReader<'a> {
    type Item = Result<Vec<String>>;
    fn next(&mut self) -> Option<Self::Item> {
        self.next_row().transpose()
    }
}

/// Stream `csv.reader(open(path), delimiter=d, quotechar=q)` (excel dialect, no escapechar) row by row without holding the
/// file in memory. Lines are batched until their quote count is even, so quoted fields that
/// span lines are still parsed by the full state machine.
pub fn for_each_row(
    path: &std::path::Path,
    delim: char,
    quote: char,
    mut f: impl FnMut(Vec<String>) -> Result<()>,
) -> Result<()> {
    use std::io::BufRead;
    let file = std::fs::File::open(path).map_err(|e| anyhow::anyhow!("{}: {}", path.display(), e))?;
    let mut rd = std::io::BufReader::with_capacity(1 << 20, file);
    let mut buf: Vec<u8> = Vec::new();
    let mut pending = String::new();
    let mut quotes = 0usize;
    loop {
        buf.clear();
        let n = rd.read_until(b'\n', &mut buf)?;
        if n > 0 {
            let line = std::str::from_utf8(&buf)
                .map_err(|e| anyhow::anyhow!("{}: not valid UTF-8: {}", path.display(), e))?;
            quotes += line.matches(quote).count();
            pending.push_str(line);
            if quotes % 2 == 1 {
                continue;
            }
            // fast path: one line without quote characters or stray carriage returns is just
            // split on the delimiter (an empty line is the empty row)
            if quotes == 0 {
                let body = pending.strip_suffix('\n').unwrap_or(&pending);
                let body = body.strip_suffix('\r').unwrap_or(body);
                if !body.contains('\r') {
                    let row: Vec<String> =
                        if body.is_empty() { Vec::new() } else { body.split(delim).map(|x| x.to_string()).collect() };
                    f(row)?;
                    pending.clear();
                    continue;
                }
            }
        }
        if !pending.is_empty() {
            let text = universal_newlines(&pending);
            for row in CsvReader::new(&text, delim, quote) {
                f(row?)?;
            }
            pending.clear();
            quotes = 0;
        }
        if n == 0 {
            return Ok(());
        }
    }
}

/// Read a whole text file as Python would (UTF-8, universal newlines).
pub fn read_text(path: &std::path::Path) -> Result<String> {
    let bytes = std::fs::read(path)?;
    let s = String::from_utf8(bytes)
        .map_err(|e| anyhow::anyhow!("{}: not valid UTF-8: {}", path.display(), e))?;
    Ok(universal_newlines(&s).into_owned())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rows(text: &str, d: char, q: char) -> Vec<Vec<String>> {
        CsvReader::new(text, d, q).map(|r| r.unwrap()).collect()
    }

    #[test]
    fn reader_matches_python() {
        assert_eq!(rows("a\tb\n\nc\t\n", '\t', '"'), vec![vec!["a", "b"], vec![], vec!["c", ""]]);
        assert_eq!(rows("\"x\ty\"\tz\n", '\t', '"'), vec![vec!["x\ty", "z"]]);
        assert_eq!(rows("a\"b\tc", '\t', '"'), vec![vec!["a\"b", "c"]]);
        assert_eq!(rows("\"multi\nline\"\tq\n", '\t', '"'), vec![vec!["multi\nline", "q"]]);
        assert_eq!(rows("x|y\t|z|\n", '\t', '|'), vec![vec!["x|y", "z"]]);
    }

    #[test]
    fn writer_matches_python() {
        let mut w = CsvWriter::new(Vec::new(), '\t');
        w.writerow(vec!["a".into(), "b\tc".into(), "q\"".into(), Val::Float(100.0).into(), Val::Bool(true).into()])
            .unwrap();
        w.writerow(vec!["".into()]).unwrap();
        let s = String::from_utf8(w.into_inner()).unwrap();
        assert_eq!(s, "a\t\"b\tc\"\t\"q\"\"\"\t100.0\tTrue\r\n\"\"\r\n");
    }

    #[test]
    fn streaming_rows_match_whole_text_reader() {
        let text = "a\tb\tc\r\n\nplain\tline\n\"quoted\tfield\"\tx\n\"multi\nline\"\ty\nmid\"quote\tz\nlast\tno-newline";
        let dir = std::env::temp_dir().join(format!("rrgi-csv-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join("t.tsv");
        std::fs::write(&p, text).unwrap();
        let mut streamed = Vec::new();
        for_each_row(&p, '\t', '"', |r| {
            streamed.push(r);
            Ok(())
        })
        .unwrap();
        let whole = rows(&universal_newlines(text), '\t', '"');
        std::fs::remove_dir_all(&dir).unwrap();
        assert_eq!(streamed, whole);
    }
}
