//! Python value model and the handful of CPython semantics RGI's output depends on.
//!
//! RGI builds its results as Python dicts/lists and serialises them with `json.dumps`,
//! `str()` and `format(x, '.2f')`.  To be output invariant we model those values
//! explicitly (insertion-ordered dicts, int vs float distinction) and reproduce the
//! exact text conversions CPython performs.

use indexmap::IndexMap;
use std::fmt::Write as _;

pub type Dict = IndexMap<String, Val>;

/// A Python value as it appears in RGI's result structures.
#[derive(Clone, Debug, PartialEq)]
pub enum Val {
    None,
    Bool(bool),
    Int(i64),
    /// An integer outside i64, stored as canonical decimal text.
    BigInt(String),
    Float(f64),
    Str(String),
    List(Vec<Val>),
    Dict(Dict),
}

impl Val {
    pub fn s(x: impl Into<String>) -> Val {
        Val::Str(x.into())
    }
    pub fn as_str(&self) -> Option<&str> {
        match self {
            Val::Str(s) => Some(s),
            _ => None,
        }
    }
    pub fn as_dict(&self) -> Option<&Dict> {
        match self {
            Val::Dict(d) => Some(d),
            _ => None,
        }
    }
    pub fn as_dict_mut(&mut self) -> Option<&mut Dict> {
        match self {
            Val::Dict(d) => Some(d),
            _ => None,
        }
    }
    pub fn as_list(&self) -> Option<&Vec<Val>> {
        match self {
            Val::List(l) => Some(l),
            _ => None,
        }
    }
    /// Integer value (Python ints and bools), used for `== 40292` style checks.
    pub fn as_i64(&self) -> Option<i64> {
        match self {
            Val::Int(i) => Some(*i),
            Val::Bool(b) => Some(*b as i64),
            _ => None,
        }
    }
    /// Numeric value as f64 (Python `float(x)` on int/float).
    pub fn as_f64(&self) -> Option<f64> {
        match self {
            Val::Int(i) => Some(*i as f64),
            Val::Bool(b) => Some(*b as i64 as f64),
            Val::Float(f) => Some(*f),
            Val::BigInt(s) => s.parse::<f64>().ok(),
            _ => None,
        }
    }
    /// `dict[key]` for a dict value.
    pub fn get(&self, key: &str) -> Option<&Val> {
        self.as_dict().and_then(|d| d.get(key))
    }
    /// Python `x == other` for the value kinds RGI compares (numbers vs ints).
    pub fn eq_int(&self, other: i64) -> bool {
        match self {
            Val::Int(i) => *i == other,
            Val::Bool(b) => (*b as i64) == other,
            Val::Float(f) => *f == other as f64,
            _ => false,
        }
    }
    /// Python `str(x)` / `"{}".format(x)`.
    pub fn py_str(&self) -> String {
        match self {
            Val::None => "None".to_string(),
            Val::Bool(true) => "True".to_string(),
            Val::Bool(false) => "False".to_string(),
            Val::Int(i) => i.to_string(),
            Val::BigInt(s) => s.clone(),
            Val::Float(f) => float_repr(*f),
            Val::Str(s) => s.clone(),
            Val::List(_) | Val::Dict(_) => self.py_repr(),
        }
    }
    /// Python `repr(x)` (only needed for containers in rare str() paths).
    pub fn py_repr(&self) -> String {
        match self {
            Val::Str(s) => str_repr(s),
            Val::List(l) => {
                let items: Vec<String> = l.iter().map(|v| v.py_repr()).collect();
                format!("[{}]", items.join(", "))
            }
            Val::Dict(d) => {
                let items: Vec<String> = d
                    .iter()
                    .map(|(k, v)| format!("{}: {}", str_repr(k), v.py_repr()))
                    .collect();
                format!("{{{}}}", items.join(", "))
            }
            other => other.py_str(),
        }
    }
    /// Python truthiness.
    pub fn truthy(&self) -> bool {
        match self {
            Val::None => false,
            Val::Bool(b) => *b,
            Val::Int(i) => *i != 0,
            Val::BigInt(_) => true,
            Val::Float(f) => *f != 0.0,
            Val::Str(s) => !s.is_empty(),
            Val::List(l) => !l.is_empty(),
            Val::Dict(d) => !d.is_empty(),
        }
    }
}

impl From<&str> for Val {
    fn from(s: &str) -> Val {
        Val::Str(s.to_string())
    }
}
impl From<String> for Val {
    fn from(s: String) -> Val {
        Val::Str(s)
    }
}
impl From<i64> for Val {
    fn from(i: i64) -> Val {
        Val::Int(i)
    }
}
impl From<f64> for Val {
    fn from(f: f64) -> Val {
        Val::Float(f)
    }
}
impl From<bool> for Val {
    fn from(b: bool) -> Val {
        Val::Bool(b)
    }
}

/// Python's `repr(str)` (single quotes unless the string contains one and no double quote).
pub fn str_repr(s: &str) -> String {
    let use_double = s.contains('\'') && !s.contains('"');
    let q = if use_double { '"' } else { '\'' };
    let mut out = String::new();
    out.push(q);
    for c in s.chars() {
        match c {
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if c == q => {
                out.push('\\');
                out.push(c);
            }
            c if (c as u32) < 0x20 || c as u32 == 0x7f => {
                let _ = write!(out, "\\x{:02x}", c as u32);
            }
            c => out.push(c),
        }
    }
    out.push(q);
    out
}

/// CPython `float.__repr__` (shortest round-trip, 'r' mode with repr's exponent rules).
pub fn float_repr(x: f64) -> String {
    if x.is_nan() {
        return "nan".to_string();
    }
    if x.is_infinite() {
        return if x > 0.0 { "inf" } else { "-inf" }.to_string();
    }
    if x == 0.0 {
        return if x.is_sign_negative() { "-0.0" } else { "0.0" }.to_string();
    }
    // Rust's LowerExp without precision yields the shortest round-trip digits.
    let s = format!("{x:e}");
    let (mant, exp) = s.split_once('e').expect("LowerExp always has an exponent");
    let exp: i32 = exp.parse().expect("exponent is an integer");
    let neg = mant.starts_with('-');
    let digits: String = mant.chars().filter(|c| c.is_ascii_digit()).collect();
    let decpt = exp + 1;
    let mut out = String::with_capacity(digits.len() + 8);
    if neg {
        out.push('-');
    }
    if decpt <= -4 || decpt > 16 {
        out.push_str(&digits[..1]);
        if digits.len() > 1 {
            out.push('.');
            out.push_str(&digits[1..]);
        }
        let e = decpt - 1;
        out.push('e');
        out.push(if e < 0 { '-' } else { '+' });
        let _ = write!(out, "{:02}", e.abs());
    } else if decpt <= 0 {
        out.push_str("0.");
        for _ in 0..(-decpt) {
            out.push('0');
        }
        out.push_str(&digits);
    } else {
        let d = decpt as usize;
        if digits.len() <= d {
            out.push_str(&digits);
            for _ in 0..(d - digits.len()) {
                out.push('0');
            }
            out.push_str(".0");
        } else {
            out.push_str(&digits[..d]);
            out.push('.');
            out.push_str(&digits[d..]);
        }
    }
    out
}

/// CPython `format(x, '.Nf')`.
pub fn format_fixed(x: f64, prec: usize) -> String {
    if x.is_nan() {
        return "nan".to_string();
    }
    if x.is_infinite() {
        return if x > 0.0 { "inf" } else { "-inf" }.to_string();
    }
    format!("{x:.prec$}")
}

/// `float(format(x, '.2f'))` -- RGI's way of rounding percentages.
pub fn round2(x: f64) -> f64 {
    format_fixed(x, 2).parse::<f64>().unwrap_or(x)
}

/// Python `str.isspace()` for a single character.
pub fn is_py_space(c: char) -> bool {
    c.is_whitespace() || ('\x1c'..='\x1f').contains(&c)
}

/// Python `str.strip()` (no arguments).
pub fn py_strip(s: &str) -> &str {
    s.trim_matches(is_py_space)
}
/// Python `str.rstrip()` (no arguments).
pub fn py_rstrip(s: &str) -> &str {
    s.trim_end_matches(is_py_space)
}

/// Python `str.split()` (no arguments).
pub fn py_split_ws(s: &str) -> Vec<&str> {
    s.split(is_py_space).filter(|t| !t.is_empty()).collect()
}

/// Python `str.isdigit()` restricted to ASCII digits.
pub fn py_isdigit(s: &str) -> bool {
    !s.is_empty() && s.chars().all(|c| c.is_ascii_digit())
}

/// Python `s.encode('ascii', 'replace').decode()`.
pub fn ascii_replace(s: &str) -> String {
    s.chars().map(|c| if c.is_ascii() { c } else { '?' }).collect()
}

/// Remove underscores the way Python's numeric parsers allow them (only between digits).
fn strip_digit_underscores(s: &str) -> Option<String> {
    if !s.contains('_') {
        return Some(s.to_string());
    }
    let b = s.as_bytes();
    let mut out = String::with_capacity(s.len());
    for (i, &c) in b.iter().enumerate() {
        if c == b'_' {
            let prev_ok = i > 0 && b[i - 1].is_ascii_digit();
            let next_ok = i + 1 < b.len() && b[i + 1].is_ascii_digit();
            if !(prev_ok && next_ok) {
                return None;
            }
        } else {
            out.push(c as char);
        }
    }
    Some(out)
}

/// Python `float(str)`; `None` where Python raises ValueError.
pub fn py_float(s: &str) -> Option<f64> {
    let t = py_strip(s);
    if t.is_empty() {
        return None;
    }
    let lower = t.to_ascii_lowercase();
    let body = lower.trim_start_matches(['+', '-']);
    if lower.len() - body.len() > 1 {
        return None;
    }
    let neg = lower.starts_with('-');
    match body {
        "inf" | "infinity" => return Some(if neg { f64::NEG_INFINITY } else { f64::INFINITY }),
        "nan" => return Some(f64::NAN),
        _ => {}
    }
    // Validate the Python float grammar before handing to Rust's parser.
    let cleaned = strip_digit_underscores(&lower)?;
    let b = cleaned.trim_start_matches(['+', '-']).as_bytes();
    let mut i = 0;
    let mut int_digits = 0;
    while i < b.len() && b[i].is_ascii_digit() {
        i += 1;
        int_digits += 1;
    }
    let mut frac_digits = 0;
    if i < b.len() && b[i] == b'.' {
        i += 1;
        while i < b.len() && b[i].is_ascii_digit() {
            i += 1;
            frac_digits += 1;
        }
    }
    if int_digits + frac_digits == 0 {
        return None;
    }
    if i < b.len() && b[i] == b'e' {
        i += 1;
        if i < b.len() && (b[i] == b'+' || b[i] == b'-') {
            i += 1;
        }
        let start = i;
        while i < b.len() && b[i].is_ascii_digit() {
            i += 1;
        }
        if i == start {
            return None;
        }
    }
    if i != b.len() {
        return None;
    }
    cleaned.parse::<f64>().ok()
}

/// Python `int(str)` (base 10); `None` where Python raises ValueError.
pub fn py_int(s: &str) -> Option<Val> {
    let t = py_strip(s);
    let (neg, body) = match t.as_bytes().first() {
        Some(b'-') => (true, &t[1..]),
        Some(b'+') => (false, &t[1..]),
        _ => (false, t),
    };
    if body.is_empty() || body.starts_with('_') {
        return None;
    }
    let digits = strip_digit_underscores(body)?;
    if digits.is_empty() || !digits.bytes().all(|c| c.is_ascii_digit()) {
        return None;
    }
    let trimmed = digits.trim_start_matches('0');
    let canon = if trimmed.is_empty() { "0" } else { trimmed };
    let text = if neg && canon != "0" { format!("-{canon}") } else { canon.to_string() };
    match text.parse::<i64>() {
        Ok(i) => Some(Val::Int(i)),
        Err(_) => Some(Val::BigInt(text)),
    }
}

/// Python `int(str)` where only an i64 makes sense to the caller.
pub fn py_int_i64(s: &str) -> Option<i64> {
    match py_int(s)? {
        Val::Int(i) => Some(i),
        _ => None,
    }
}

/// Python `s.rfind('_')`-based trim used by RGI for ORF ids.
pub fn trim_after_last_underscore(text: &str) -> String {
    match text.rfind('_') {
        Some(i) => text[..i].to_string(),
        None => text.to_string(),
    }
}

/// Python sequence indexing `s[i]` on a str (negative indices wrap); `None` = IndexError.
pub fn py_index_char(chars: &[char], i: i64) -> Option<char> {
    let n = chars.len() as i64;
    let j = if i < 0 { i + n } else { i };
    if j < 0 || j >= n {
        None
    } else {
        Some(chars[j as usize])
    }
}

/// Python `sorted(list, key=str.lower)` (stable).
pub fn sorted_casefold(items: &[String]) -> Vec<String> {
    let mut v: Vec<String> = items.to_vec();
    v.sort_by_key(|s| s.to_lowercase());
    v
}

// ------------------------------------------------------------------ dict access

/// `v[key]` on a dict value (KeyError / TypeError become errors).
pub fn item<'a>(v: &'a Val, key: &str) -> anyhow::Result<&'a Val> {
    match v {
        Val::Dict(d) => d.get(key).ok_or_else(|| anyhow::anyhow!("KeyError: {}", str_repr(key))),
        _ => anyhow::bail!("TypeError: value is not a dict (looking up {})", str_repr(key)),
    }
}

/// `v[k1][k2]...`
pub fn path<'a>(v: &'a Val, keys: &[&str]) -> anyhow::Result<&'a Val> {
    let mut cur = v;
    for k in keys {
        cur = item(cur, k)?;
    }
    Ok(cur)
}

/// A value that must be a str (TypeError otherwise).
pub fn as_str_req(v: &Val) -> anyhow::Result<&str> {
    v.as_str().ok_or_else(|| anyhow::anyhow!("TypeError: expected str, got {}", v.py_repr()))
}

/// Python `int(x)` for the value kinds RGI passes (int, float, numeric str).
pub fn val_int(v: &Val) -> anyhow::Result<i64> {
    match v {
        Val::Int(i) => Ok(*i),
        Val::Bool(b) => Ok(*b as i64),
        Val::Float(f) if f.is_finite() => Ok(f.trunc() as i64),
        Val::Str(s) => py_int_i64(s).ok_or_else(|| anyhow::anyhow!("ValueError: invalid literal for int(): {}", str_repr(s))),
        other => anyhow::bail!("TypeError: int() argument {}", other.py_repr()),
    }
}

/// Python `x + n` where x must be numeric.
pub fn val_add(v: &Val, n: i64) -> anyhow::Result<Val> {
    match v {
        Val::Int(i) => Ok(Val::Int(i + n)),
        Val::Bool(b) => Ok(Val::Int(*b as i64 + n)),
        Val::Float(f) => Ok(Val::Float(f + n as f64)),
        other => anyhow::bail!("TypeError: unsupported operand for +: {}", other.py_repr()),
    }
}

/// `pyfaidx` requires integral coordinates (`assert start == int(start)`).
pub fn val_coord(v: &Val) -> anyhow::Result<i64> {
    match v {
        Val::Int(i) => Ok(*i),
        Val::Bool(b) => Ok(*b as i64),
        Val::Float(f) if f.fract() == 0.0 && f.is_finite() => Ok(*f as i64),
        other => anyhow::bail!("invalid coordinate {}", other.py_repr()),
    }
}

/// Python `a == b` for scalars RGI compares (str/int/float/bool).
pub fn py_eq(a: &Val, b: &Val) -> bool {
    match (a, b) {
        (Val::Str(x), Val::Str(y)) => x == y,
        (Val::None, Val::None) => true,
        (Val::BigInt(x), Val::BigInt(y)) => x == y,
        (Val::List(x), Val::List(y)) => x.len() == y.len() && x.iter().zip(y).all(|(p, q)| py_eq(p, q)),
        (Val::Dict(x), Val::Dict(y)) => {
            x.len() == y.len() && x.iter().all(|(k, v)| y.get(k).map(|w| py_eq(v, w)).unwrap_or(false))
        }
        _ => match (a.as_f64(), b.as_f64()) {
            (Some(x), Some(y)) if !matches!(a, Val::Str(_) | Val::None) && !matches!(b, Val::Str(_) | Val::None) => x == y,
            _ => false,
        },
    }
}

/// Python `str.split(sep)` with a non-empty separator.
pub fn py_split<'a>(s: &'a str, sep: &str) -> Vec<&'a str> {
    s.split(sep).collect()
}

/// `s[a:b]` with Python slice semantics on code points (negative indices allowed).
pub fn py_slice(s: &str, a: Option<i64>, b: Option<i64>) -> String {
    let chars: Vec<char> = s.chars().collect();
    let n = chars.len() as i64;
    let norm = |x: i64| -> i64 {
        if x < 0 {
            (x + n).max(0)
        } else {
            x.min(n)
        }
    };
    let start = a.map(norm).unwrap_or(0);
    let end = b.map(norm).unwrap_or(n);
    if end <= start {
        String::new()
    } else {
        chars[start as usize..end as usize].iter().collect()
    }
}

pub fn char_len(s: &str) -> i64 {
    s.chars().count() as i64
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn repr_matches_cpython() {
        let cases = [
            (0.0, "0.0"),
            (1e-5, "1e-05"),
            (0.0001, "0.0001"),
            (1e16, "1e+16"),
            (1e15, "1000000000000000.0"),
            (123.456, "123.456"),
            (100.0, "100.0"),
            (98.67, "98.67"),
            (1.5e-7, "1.5e-07"),
            (2.36e-180, "2.36e-180"),
            (-3.25, "-3.25"),
            (12345678901234567890.0, "1.2345678901234567e+19"),
        ];
        for (x, want) in cases {
            assert_eq!(float_repr(x), want, "repr({x})");
        }
    }

    #[test]
    fn python_float_and_int_parsing() {
        assert_eq!(py_float(" 40292 "), Some(40292.0));
        assert_eq!(py_float("1_000.5"), Some(1000.5));
        assert_eq!(py_float("1__0"), None);
        assert_eq!(py_float("S83L"), None);
        assert_eq!(py_float(""), None);
        assert!(py_float("-Infinity").unwrap().is_infinite());
        assert_eq!(py_int(" 007 "), Some(Val::Int(7)));
        assert_eq!(py_int("-0"), Some(Val::Int(0)));
        assert_eq!(py_int("1.5"), None);
    }

    #[test]
    fn fixed_formatting_is_half_even_on_exact_ties() {
        assert_eq!(format_fixed(0.125, 2), "0.12");
        assert_eq!(format_fixed(0.375, 2), "0.38");
        assert_eq!(format_fixed(2.675, 2), "2.67");
        assert_eq!(round2(200.0 / 3.0), 66.67);
    }
}
