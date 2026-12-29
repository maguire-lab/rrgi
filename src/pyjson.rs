//! `json.dumps` / `json.load` with CPython's exact text conventions.
//!
//! * default separators `", "` and `": "`
//! * `ensure_ascii=True` escaping (lowercase `\uXXXX`, surrogate pairs)
//! * floats via `float.__repr__`, `NaN` / `Infinity` literals
//! * insertion-ordered dicts, optional recursive `sort_keys`

use crate::py::{float_repr, Dict, Val};
use anyhow::{Context, Result};
use serde::de::{self, Deserialize, Deserializer, MapAccess, SeqAccess, Visitor};
use std::fmt;
use std::path::Path;

/// `push`/`push_str` for any `fmt::Write`. Writing to a `String` cannot fail; writing to the
/// file adapter below stores the io error and reports it when the adapter is finished.
trait W2: fmt::Write {
    fn write_str_unwrap(&mut self, s: &str) {
        let _ = self.write_str(s);
    }
    fn write_char_unwrap(&mut self, c: char) {
        let _ = self.write_char(c);
    }
}
impl<T: fmt::Write + ?Sized> W2 for T {}

/// Serialises straight into a writer, so a large document never exists as one `String`.
struct IoAdapter<W: std::io::Write> {
    inner: W,
    err: Option<std::io::Error>,
}

impl<W: std::io::Write> fmt::Write for IoAdapter<W> {
    fn write_str(&mut self, s: &str) -> fmt::Result {
        if self.err.is_some() {
            return Err(fmt::Error);
        }
        match self.inner.write_all(s.as_bytes()) {
            Ok(()) => Ok(()),
            Err(e) => {
                self.err = Some(e);
                Err(fmt::Error)
            }
        }
    }
}

/// `json.dump(obj, open(path, "w"))`: identical bytes to `dumps`, without building the string.
pub fn dump_file(path: &Path, v: &Val) -> Result<()> {
    dump_with(path, |a| write_val(a, v, false))
}

pub fn dump_file_sorted(path: &Path, v: &Val) -> Result<()> {
    dump_with(path, |a| write_val(a, v, true))
}

pub fn dump_file_dict(path: &Path, d: &Dict) -> Result<()> {
    dump_with(path, |a| write_dict(a, d, false))
}

fn dump_with<F>(path: &Path, f: F) -> Result<()>
where
    F: FnOnce(&mut IoAdapter<std::io::BufWriter<std::fs::File>>),
{
    let file = std::fs::File::create(path).with_context(|| format!("cannot write {}", path.display()))?;
    let mut a = IoAdapter { inner: std::io::BufWriter::with_capacity(1 << 20, file), err: None };
    f(&mut a);
    if let Some(e) = a.err {
        return Err(e).with_context(|| format!("cannot write {}", path.display()));
    }
    std::io::Write::flush(&mut a.inner).with_context(|| format!("cannot write {}", path.display()))?;
    Ok(())
}

pub fn dumps(v: &Val) -> String {
    let mut out = String::new();
    write_val(&mut out, v, false);
    out
}

pub fn dumps_sorted(v: &Val) -> String {
    let mut out = String::new();
    write_val(&mut out, v, true);
    out
}

pub fn dumps_dict(d: &Dict) -> String {
    let mut out = String::new();
    write_dict(&mut out, d, false);
    out
}

fn write_val<W: fmt::Write>(out: &mut W, v: &Val, sort: bool) {
    match v {
        Val::None => out.write_str_unwrap("null"),
        Val::Bool(true) => out.write_str_unwrap("true"),
        Val::Bool(false) => out.write_str_unwrap("false"),
        Val::Int(i) => out.write_str_unwrap(&i.to_string()),
        Val::BigInt(s) => out.write_str_unwrap(s),
        Val::Float(f) => {
            if f.is_nan() {
                out.write_str_unwrap("NaN")
            } else if f.is_infinite() {
                out.write_str_unwrap(if *f > 0.0 { "Infinity" } else { "-Infinity" })
            } else {
                out.write_str_unwrap(&float_repr(*f))
            }
        }
        Val::Str(s) => write_str(out, s),
        Val::List(l) => {
            out.write_char_unwrap('[');
            for (i, item) in l.iter().enumerate() {
                if i > 0 {
                    out.write_str_unwrap(", ");
                }
                write_val(out, item, sort);
            }
            out.write_char_unwrap(']');
        }
        Val::Dict(d) => write_dict(out, d, sort),
    }
}

fn write_dict<W: fmt::Write>(out: &mut W, d: &Dict, sort: bool) {
    out.write_char_unwrap('{');
    let mut keys: Vec<&String> = d.keys().collect();
    if sort {
        keys.sort();
    }
    for (i, k) in keys.into_iter().enumerate() {
        if i > 0 {
            out.write_str_unwrap(", ");
        }
        write_str(out, k);
        out.write_str_unwrap(": ");
        write_val(out, &d[k.as_str()], sort);
    }
    out.write_char_unwrap('}');
}

pub fn write_str<W: fmt::Write>(out: &mut W, s: &str) {
    out.write_char_unwrap('"');
    for c in s.chars() {
        match c {
            '"' => out.write_str_unwrap("\\\""),
            '\\' => out.write_str_unwrap("\\\\"),
            '\n' => out.write_str_unwrap("\\n"),
            '\r' => out.write_str_unwrap("\\r"),
            '\t' => out.write_str_unwrap("\\t"),
            '\u{08}' => out.write_str_unwrap("\\b"),
            '\u{0c}' => out.write_str_unwrap("\\f"),
            ' '..='~' => out.write_char_unwrap(c),
            c => {
                let mut buf = [0u16; 2];
                for unit in c.encode_utf16(&mut buf) {
                    out.write_str_unwrap(&format!("\\u{unit:04x}"));
                }
            }
        }
    }
    out.write_char_unwrap('"');
}

// ---------------------------------------------------------------- loading

struct ValVisitor;

impl<'de> Visitor<'de> for ValVisitor {
    type Value = Val;
    fn expecting(&self, f: &mut fmt::Formatter) -> fmt::Result {
        f.write_str("any JSON value")
    }
    fn visit_bool<E: de::Error>(self, v: bool) -> Result<Val, E> {
        Ok(Val::Bool(v))
    }
    fn visit_i64<E: de::Error>(self, v: i64) -> Result<Val, E> {
        Ok(Val::Int(v))
    }
    fn visit_u64<E: de::Error>(self, v: u64) -> Result<Val, E> {
        Ok(match i64::try_from(v) {
            Ok(i) => Val::Int(i),
            Err(_) => Val::BigInt(v.to_string()),
        })
    }
    fn visit_f64<E: de::Error>(self, v: f64) -> Result<Val, E> {
        Ok(Val::Float(v))
    }
    fn visit_str<E: de::Error>(self, v: &str) -> Result<Val, E> {
        Ok(Val::Str(v.to_string()))
    }
    fn visit_string<E: de::Error>(self, v: String) -> Result<Val, E> {
        Ok(Val::Str(v))
    }
    fn visit_unit<E: de::Error>(self) -> Result<Val, E> {
        Ok(Val::None)
    }
    fn visit_none<E: de::Error>(self) -> Result<Val, E> {
        Ok(Val::None)
    }
    fn visit_seq<A: SeqAccess<'de>>(self, mut seq: A) -> Result<Val, A::Error> {
        let mut v = Vec::with_capacity(seq.size_hint().unwrap_or(0));
        while let Some(item) = seq.next_element::<Val>()? {
            v.push(item);
        }
        Ok(Val::List(v))
    }
    fn visit_map<A: MapAccess<'de>>(self, mut map: A) -> Result<Val, A::Error> {
        let mut d = Dict::new();
        while let Some((k, v)) = map.next_entry::<String, Val>()? {
            // Python dict semantics: last value wins, first position kept.
            d.insert(k, v);
        }
        Ok(Val::Dict(d))
    }
}

impl<'de> Deserialize<'de> for Val {
    fn deserialize<D: Deserializer<'de>>(d: D) -> Result<Val, D::Error> {
        d.deserialize_any(ValVisitor)
    }
}

/// `json.loads(text)` with CPython's grammar (NaN/Infinity accepted, big ints kept exact).
pub fn loads(text: &str) -> Result<Val> {
    let mut p = Parser { b: text.as_bytes(), i: 0 };
    p.ws();
    let v = p.value()?;
    p.ws();
    if p.i != p.b.len() {
        anyhow::bail!("Extra data: char {}", p.i);
    }
    Ok(v)
}

/// `json.load(open(path))`.
pub fn load_file(path: &Path) -> Result<Val> {
    let bytes = std::fs::read(path).with_context(|| format!("cannot read {}", path.display()))?;
    let text = String::from_utf8(bytes).with_context(|| format!("{} is not UTF-8", path.display()))?;
    loads(text.strip_prefix('\u{feff}').unwrap_or(&text)).with_context(|| format!("invalid json in {}", path.display()))
}

struct Parser<'a> {
    b: &'a [u8],
    i: usize,
}

impl<'a> Parser<'a> {
    fn ws(&mut self) {
        while self.i < self.b.len() && matches!(self.b[self.i], b' ' | b'\t' | b'\n' | b'\r') {
            self.i += 1;
        }
    }
    fn err<T>(&self, msg: &str) -> Result<T> {
        anyhow::bail!("{}: char {}", msg, self.i)
    }
    fn lit(&mut self, s: &str) -> bool {
        if self.b[self.i..].starts_with(s.as_bytes()) {
            self.i += s.len();
            true
        } else {
            false
        }
    }
    fn value(&mut self) -> Result<Val> {
        let c = match self.b.get(self.i) {
            Some(c) => *c,
            None => return self.err("Expecting value"),
        };
        match c {
            b'{' => self.object(),
            b'[' => self.array(),
            b'"' => Ok(Val::Str(self.string()?)),
            b'n' if self.lit("null") => Ok(Val::None),
            b't' if self.lit("true") => Ok(Val::Bool(true)),
            b'f' if self.lit("false") => Ok(Val::Bool(false)),
            b'N' if self.lit("NaN") => Ok(Val::Float(f64::NAN)),
            b'I' if self.lit("Infinity") => Ok(Val::Float(f64::INFINITY)),
            b'-' if self.b[self.i..].starts_with(b"-Infinity") => {
                self.i += 9;
                Ok(Val::Float(f64::NEG_INFINITY))
            }
            b'-' | b'0'..=b'9' => self.number(),
            _ => self.err("Expecting value"),
        }
    }
    fn number(&mut self) -> Result<Val> {
        let start = self.i;
        if self.b[self.i] == b'-' {
            self.i += 1;
        }
        let int_start = self.i;
        match self.b.get(self.i) {
            Some(b'0') => self.i += 1,
            Some(b'1'..=b'9') => {
                while matches!(self.b.get(self.i), Some(b'0'..=b'9')) {
                    self.i += 1;
                }
            }
            _ => {
                self.i = start;
                return self.err("Expecting value");
            }
        }
        let _ = int_start;
        let mut is_float = false;
        if self.b.get(self.i) == Some(&b'.') && matches!(self.b.get(self.i + 1), Some(b'0'..=b'9')) {
            is_float = true;
            self.i += 1;
            while matches!(self.b.get(self.i), Some(b'0'..=b'9')) {
                self.i += 1;
            }
        }
        if matches!(self.b.get(self.i), Some(b'e' | b'E')) {
            let save = self.i;
            self.i += 1;
            if matches!(self.b.get(self.i), Some(b'+' | b'-')) {
                self.i += 1;
            }
            if matches!(self.b.get(self.i), Some(b'0'..=b'9')) {
                is_float = true;
                while matches!(self.b.get(self.i), Some(b'0'..=b'9')) {
                    self.i += 1;
                }
            } else {
                self.i = save;
            }
        }
        let text = std::str::from_utf8(&self.b[start..self.i]).expect("ascii");
        if is_float {
            Ok(Val::Float(text.parse::<f64>().map_err(|e| anyhow::anyhow!("{e}"))?))
        } else {
            Ok(crate::py::py_int(text).unwrap_or(Val::Int(0)))
        }
    }
    fn hex4(&mut self) -> Result<u32> {
        if self.i + 4 > self.b.len() {
            return self.err("Invalid \\uXXXX escape");
        }
        let s = std::str::from_utf8(&self.b[self.i..self.i + 4]).map_err(|e| anyhow::anyhow!("{e}"))?;
        let v = u32::from_str_radix(s, 16).map_err(|_| anyhow::anyhow!("Invalid \\uXXXX escape"))?;
        self.i += 4;
        Ok(v)
    }
    fn string(&mut self) -> Result<String> {
        self.i += 1; // opening quote
        let mut out = String::new();
        loop {
            let start = self.i;
            while self.i < self.b.len() && !matches!(self.b[self.i], b'"' | b'\\') && self.b[self.i] >= 0x20 {
                self.i += 1;
            }
            out.write_str_unwrap(std::str::from_utf8(&self.b[start..self.i]).map_err(|e| anyhow::anyhow!("{e}"))?);
            match self.b.get(self.i) {
                Some(b'"') => {
                    self.i += 1;
                    return Ok(out);
                }
                Some(b'\\') => {
                    self.i += 1;
                    let c = match self.b.get(self.i) {
                        Some(c) => *c,
                        None => return self.err("Unterminated string"),
                    };
                    self.i += 1;
                    match c {
                        b'"' => out.write_char_unwrap('"'),
                        b'\\' => out.write_char_unwrap('\\'),
                        b'/' => out.write_char_unwrap('/'),
                        b'b' => out.write_char_unwrap('\u{8}'),
                        b'f' => out.write_char_unwrap('\u{c}'),
                        b'n' => out.write_char_unwrap('\n'),
                        b'r' => out.write_char_unwrap('\r'),
                        b't' => out.write_char_unwrap('\t'),
                        b'u' => {
                            let mut cp = self.hex4()?;
                            if (0xd800..0xdc00).contains(&cp) && self.b[self.i..].starts_with(b"\\u") {
                                let save = self.i;
                                self.i += 2;
                                let lo = self.hex4()?;
                                if (0xdc00..0xe000).contains(&lo) {
                                    cp = 0x10000 + ((cp - 0xd800) << 10) + (lo - 0xdc00);
                                } else {
                                    self.i = save;
                                }
                            }
                            out.write_char_unwrap(char::from_u32(cp).unwrap_or('\u{fffd}'));
                        }
                        _ => return self.err("Invalid \\escape"),
                    }
                }
                Some(_) => return self.err("Invalid control character"),
                None => return self.err("Unterminated string"),
            }
        }
    }
    fn array(&mut self) -> Result<Val> {
        self.i += 1;
        let mut v = Vec::new();
        self.ws();
        if self.b.get(self.i) == Some(&b']') {
            self.i += 1;
            return Ok(Val::List(v));
        }
        loop {
            self.ws();
            v.push(self.value()?);
            self.ws();
            match self.b.get(self.i) {
                Some(b',') => self.i += 1,
                Some(b']') => {
                    self.i += 1;
                    return Ok(Val::List(v));
                }
                _ => return self.err("Expecting ',' delimiter"),
            }
        }
    }
    fn object(&mut self) -> Result<Val> {
        self.i += 1;
        let mut d = Dict::new();
        self.ws();
        if self.b.get(self.i) == Some(&b'}') {
            self.i += 1;
            return Ok(Val::Dict(d));
        }
        loop {
            self.ws();
            if self.b.get(self.i) != Some(&b'"') {
                return self.err("Expecting property name enclosed in double quotes");
            }
            let k = self.string()?;
            self.ws();
            if self.b.get(self.i) != Some(&b':') {
                return self.err("Expecting ':' delimiter");
            }
            self.i += 1;
            self.ws();
            let v = self.value()?;
            d.insert(k, v);
            self.ws();
            match self.b.get(self.i) {
                Some(b',') => self.i += 1,
                Some(b'}') => {
                    self.i += 1;
                    return Ok(Val::Dict(d));
                }
                _ => return self.err("Expecting ',' delimiter"),
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dumps_like_cpython() {
        let mut d = Dict::new();
        d.insert("b".into(), Val::Float(1e-50));
        d.insert("a".into(), Val::List(vec![Val::Int(1), Val::s("β\"x\u{7f}"), Val::None]));
        d.insert("c".into(), Val::Float(100.0));
        let v = Val::Dict(d);
        assert_eq!(dumps(&v), r#"{"b": 1e-50, "a": [1, "\u03b2\"x\u007f", null], "c": 100.0}"#);
        assert_eq!(dumps_sorted(&v), r#"{"a": [1, "\u03b2\"x\u007f", null], "b": 1e-50, "c": 100.0}"#);
        assert_eq!(dumps(&Val::s("😀")), r#""\ud83d\ude00""#);
    }

    #[test]
    fn loads_preserves_order_and_types() {
        let v = loads(r#"{"z": 1, "a": 2.0, "z": 3}"#).unwrap();
        assert_eq!(dumps(&v), r#"{"z": 3, "a": 2.0}"#);
        let v = loads(r#"[NaN, -Infinity, 1e400, 123456789012345678901234567890, -0, 1E2, "\ud83d\ude00"]"#).unwrap();
        assert_eq!(dumps(&v), r#"[NaN, -Infinity, Infinity, 123456789012345678901234567890, 0, 100.0, "\ud83d\ude00"]"#);
    }
}
