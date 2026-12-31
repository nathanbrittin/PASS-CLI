//! A small JSON reader and writer (the `.mzidx` metadata and scan table are JSON; pulling in serde would cost size in the WASM).

#[path = "json_lists.rs"]
mod lists;
pub use lists::{number, quoted};

use std::fmt::Write as _;

use crate::error::{Error, Result};

#[derive(Debug, Clone, PartialEq)]
pub enum Value {
    Null,
    Bool(bool),
    Num(f64),
    Str(String),
    Arr(Vec<Value>),
    Obj(Vec<(String, Value)>),
}

impl Value {
    pub fn get(&self, key: &str) -> Option<&Value> {
        match self {
            Value::Obj(o) => o.iter().find(|(k, _)| k == key).map(|(_, v)| v),
            _ => None,
        }
    }
    pub fn at(&self, i: usize) -> Option<&Value> {
        match self {
            Value::Arr(a) => a.get(i),
            _ => None,
        }
    }
    pub fn f64(&self) -> Option<f64> {
        match self {
            Value::Num(n) => Some(*n),
            _ => None,
        }
    }
    pub fn str(&self) -> Option<&str> {
        match self {
            Value::Str(s) => Some(s),
            _ => None,
        }
    }
    pub fn bool(&self) -> Option<bool> {
        match self {
            Value::Bool(b) => Some(*b),
            _ => None,
        }
    }
    /// The members of an object, in their order; empty for any other value.
    pub fn entries(&self) -> &[(String, Value)] {
        match self {
            Value::Obj(m) => m,
            _ => &[],
        }
    }
    pub fn arr(&self) -> &[Value] {
        match self {
            Value::Arr(a) => a,
            _ => &[],
        }
    }
    pub fn is_null(&self) -> bool {
        matches!(self, Value::Null)
    }
}

pub(crate) fn bad() -> Error {
    Error::new("error.badIndex")
}

pub(crate) struct P<'a> {
    pub(crate) b: &'a [u8],
    pub(crate) i: usize,
    /// reused by `skip_string`
    pub(crate) scratch: Vec<u8>,
}

impl P<'_> {
    pub(crate) fn ws(&mut self) {
        while self
            .b
            .get(self.i)
            .is_some_and(|c| matches!(c, b' ' | b'\n' | b'\r' | b'\t'))
        {
            self.i += 1;
        }
    }
    pub(crate) fn eat(&mut self, c: u8) -> Result<()> {
        self.ws();
        if self.b.get(self.i) == Some(&c) {
            self.i += 1;
            Ok(())
        } else {
            Err(bad())
        }
    }
    pub(crate) fn lit(&mut self, s: &[u8], v: Value) -> Result<Value> {
        if self.b.get(self.i..).is_some_and(|r| r.starts_with(s)) {
            self.i += s.len();
            Ok(v)
        } else {
            Err(bad())
        }
    }
    pub(crate) fn value(&mut self, depth: usize) -> Result<Value> {
        if depth > 64 {
            return Err(bad());
        }
        self.ws();
        match self.b.get(self.i).copied() {
            Some(b'{') => {
                self.i += 1;
                let mut o = Vec::new();
                self.ws();
                if self.b.get(self.i) == Some(&b'}') {
                    self.i += 1;
                    return Ok(Value::Obj(o));
                }
                loop {
                    self.ws();
                    let k = self.string()?;
                    self.eat(b':')?;
                    o.push((k, self.value(depth + 1)?));
                    self.ws();
                    match self.b.get(self.i) {
                        Some(b',') => self.i += 1,
                        Some(b'}') => {
                            self.i += 1;
                            return Ok(Value::Obj(o));
                        }
                        _ => return Err(bad()),
                    }
                }
            }
            Some(b'[') => {
                self.i += 1;
                let mut a = Vec::new();
                self.ws();
                if self.b.get(self.i) == Some(&b']') {
                    self.i += 1;
                    return Ok(Value::Arr(a));
                }
                loop {
                    a.push(self.value(depth + 1)?);
                    self.ws();
                    match self.b.get(self.i) {
                        Some(b',') => self.i += 1,
                        Some(b']') => {
                            self.i += 1;
                            return Ok(Value::Arr(a));
                        }
                        _ => return Err(bad()),
                    }
                }
            }
            Some(b'"') => Ok(Value::Str(self.string()?)),
            Some(b't') => self.lit(b"true", Value::Bool(true)),
            Some(b'f') => self.lit(b"false", Value::Bool(false)),
            Some(b'n') => self.lit(b"null", Value::Null),
            Some(b'N') => self.lit(b"NaN", Value::Num(f64::NAN)),
            Some(_) => self.number(),
            None => Err(bad()),
        }
    }
    pub(crate) fn number(&mut self) -> Result<Value> {
        let s = self.i;
        while self
            .b
            .get(self.i)
            .is_some_and(|c| matches!(c, b'0'..=b'9' | b'-' | b'+' | b'.' | b'e' | b'E'))
        {
            self.i += 1;
        }
        self.b
            .get(s..self.i)
            .and_then(|r| std::str::from_utf8(r).ok())
            .and_then(|t| t.parse::<f64>().ok())
            .map(Value::Num)
            .ok_or_else(bad)
    }
    pub(crate) fn string(&mut self) -> Result<String> {
        let mut out: Vec<u8> = Vec::new();
        self.string_into(&mut out)?;
        String::from_utf8(out).map_err(|_| bad())
    }
    /// The bytes of a string appended to `out` (not yet checked as UTF-8).
    pub(crate) fn string_into(&mut self, out: &mut Vec<u8>) -> Result<()> {
        if self.b.get(self.i) != Some(&b'"') {
            return Err(bad());
        }
        self.i += 1;
        loop {
            let c = *self.b.get(self.i).ok_or_else(bad)?;
            self.i += 1;
            match c {
                b'"' => return Ok(()),
                b'\\' => {
                    let e = *self.b.get(self.i).ok_or_else(bad)?;
                    self.i += 1;
                    match e {
                        b'n' => out.push(b'\n'),
                        b't' => out.push(b'\t'),
                        b'r' => out.push(b'\r'),
                        b'b' => out.push(8),
                        b'f' => out.push(12),
                        b'u' => {
                            let mut cp = self.hex4()?;
                            if (0xD800..0xDC00).contains(&cp)
                                && self.b.get(self.i) == Some(&b'\\')
                                && self.b.get(self.i + 1) == Some(&b'u')
                            {
                                self.i += 2;
                                let lo = self.hex4()?;
                                cp = 0x10000
                                    + ((cp - 0xD800) << 10)
                                    + (lo.wrapping_sub(0xDC00) & 0x3FF);
                            }
                            let ch = char::from_u32(cp).unwrap_or('\u{FFFD}');
                            let mut tmp = [0u8; 4];
                            out.extend_from_slice(ch.encode_utf8(&mut tmp).as_bytes());
                        }
                        other => out.push(other),
                    }
                }
                _ => out.push(c),
            }
        }
    }
    fn hex4(&mut self) -> Result<u32> {
        let h = self.b.get(self.i..self.i + 4).ok_or_else(bad)?;
        self.i += 4;
        u32::from_str_radix(std::str::from_utf8(h).map_err(|_| bad())?, 16).map_err(|_| bad())
    }
}

pub fn parse(b: &[u8]) -> Result<Value> {
    let mut p = P {
        b,
        i: 0,
        scratch: Vec::new(),
    };
    let v = p.value(0)?;
    p.ws();
    if p.i == b.len() {
        Ok(v)
    } else {
        Err(bad())
    }
}

pub use crate::json_members::{count_elements, count_rows, each_element, each_row, parse_members};

/// JSON text builder: the routes write their answers straight into it.
#[derive(Default)]
pub struct Out(pub String);

impl Out {
    pub fn raw(&mut self, s: &str) -> &mut Self {
        self.0.push_str(s);
        self
    }
    pub fn str(&mut self, s: &str) -> &mut Self {
        self.0.push('"');
        // the text between two escapes is copied in one piece: names and keys have none
        let mut from = 0;
        for (i, &b) in s.as_bytes().iter().enumerate() {
            if b >= 0x20 && b != b'"' && b != b'\\' {
                continue;
            }
            self.0.push_str(&s[from..i]);
            from = i + 1;
            match b {
                b'"' => self.0.push_str("\\\""),
                b'\\' => self.0.push_str("\\\\"),
                b'\n' => self.0.push_str("\\n"),
                b'\r' => self.0.push_str("\\r"),
                b'\t' => self.0.push_str("\\t"),
                _ => self.0.push_str(&format!("\\u{b:04x}")),
            }
        }
        self.0.push_str(&s[from..]);
        self.0.push('"');
        self
    }
    /// A finite number; NaN and infinities become `null` (never valid JSON otherwise).
    pub fn num(&mut self, v: f64) -> &mut Self {
        if v.to_bits() == 0 {
            self.0.push('0');
        } else if v.is_finite() {
            // writing to a `String` never fails
            let _ = write!(self.0, "{v}");
        } else {
            self.0.push_str("null");
        }
        self
    }
    pub fn int(&mut self, v: i64) -> &mut Self {
        let _ = write!(self.0, "{v}");
        self
    }
    pub fn opt(&mut self, v: Option<f64>) -> &mut Self {
        match v {
            Some(x) => self.num(x),
            None => self.raw("null"),
        }
    }
    /// A list of numbers as they are.
    pub fn floats(&mut self, a: &[f64]) -> &mut Self {
        self.0.reserve(a.len() * 8 + 2);
        self.0.push('[');
        for (i, &v) in a.iter().enumerate() {
            if i > 0 {
                self.0.push(',');
            }
            self.num(v);
        }
        self.0.push(']');
        self
    }
    /// A list of numbers, each rounded to `nd` decimals like Python's `round(x, nd)` (the correctly rounded decimal of the exact double).
    pub fn rounded(&mut self, a: &[f64], nd: usize) -> &mut Self {
        self.0.reserve(a.len() * (nd + 3).clamp(4, 12) + 2);
        self.0.push('[');
        for (i, &v) in a.iter().enumerate() {
            if i > 0 {
                self.0.push(',');
            }
            if v.to_bits() == 0 {
                self.0.push('0');
            } else {
                self.num(round(v, nd));
            }
        }
        self.0.push(']');
        self
    }

    /// The intensities of one trace or spectrum: one decimal, more when all are small (`smallint::decimals`).
    pub fn levels(&mut self, a: &[f64]) -> &mut Self {
        self.rounded(a, crate::smallint::decimals(a))
    }

    /// The values of a detector trace: three decimals, six under 10 (the volts of an external detector change by less than a thousandth).
    pub(crate) fn signal(&mut self, a: &[f64]) -> &mut Self {
        self.0.push('[');
        for (i, &v) in a.iter().enumerate() {
            if i > 0 {
                self.0.push(',');
            }
            self.num(round(v, if v.abs() < 10.0 { 6 } else { 3 }));
        }
        self.0.push(']');
        self
    }

    /// The intensities of a mean spectrum: one decimal, four under 10 (an ion of a few counts averaged over many scans is far below 1), or six figures when all are small.
    pub(crate) fn means(&mut self, a: &[f64]) -> &mut Self {
        let least = crate::smallint::shown_decimals(a);
        self.0.push('[');
        for (i, &v) in a.iter().enumerate() {
            if i > 0 {
                self.0.push(',');
            }
            self.num(round(v, if v.abs() < 10.0 { 4.max(least) } else { least }));
        }
        self.0.push(']');
        self
    }
}

pub use crate::jsonround::round;

/// A parsed value written back as it came (object keys in their order).
pub fn write_value(o: &mut Out, v: &Value) {
    match v {
        Value::Null => o.raw("null"),
        Value::Bool(b) => o.raw(if *b { "true" } else { "false" }),
        Value::Num(x) => o.num(*x),
        Value::Str(t) => o.str(t),
        Value::Arr(a) => {
            o.raw("[");
            for (i, x) in a.iter().enumerate() {
                o.raw(if i > 0 { "," } else { "" });
                write_value(o, x);
            }
            o.raw("]")
        }
        Value::Obj(m) => {
            o.raw("{");
            for (i, (k, x)) in m.iter().enumerate() {
                o.raw(if i > 0 { "," } else { "" }).str(k).raw(":");
                write_value(o, x);
            }
            o.raw("}")
        }
    };
}

/// Python's `format(x, "g")` (six significant digits, no trailing zeros).
pub fn fmt_g(x: f64) -> String {
    if x == 0.0 {
        return "0".into();
    }
    let e = format!("{x:.5e}");
    let (mant, exp) = e.split_once('e').unwrap_or((&e, "0"));
    let exp: i32 = exp.parse().unwrap_or(0);
    if !(-4..6).contains(&exp) {
        let m = mant.trim_end_matches('0').trim_end_matches('.');
        return format!("{m}e{}{:02}", if exp < 0 { '-' } else { '+' }, exp.abs());
    }
    let dec = (5 - exp).max(0) as usize;
    let s = format!("{x:.dec$}");
    if s.contains('.') {
        s.trim_end_matches('0').trim_end_matches('.').to_string()
    } else {
        s
    }
}

/// Appends the values as little-endian `f32`, base64, to `out`: in pieces of a multiple of 3 bytes, so no padding falls inside and no copy of the
/// whole array is made.
pub(crate) fn encode_f32(vals: &[f32], out: &mut String) {
    use base64::Engine;
    // 3 values = 12 bytes, a multiple of 3
    const PIECE: usize = 3 * 1024;
    let mut bytes = Vec::with_capacity(PIECE * 4);
    out.reserve(vals.len().saturating_mul(4).div_ceil(3) * 4);
    for piece in vals.chunks(PIECE) {
        bytes.clear();
        for &val in piece {
            bytes.extend_from_slice(&val.to_le_bytes());
        }
        base64::engine::general_purpose::STANDARD.encode_string(&bytes, out);
    }
}

/// The values `encode_f32` wrote; `None` when the text is not that.
pub fn decode_f32(text: &str) -> Option<Vec<f32>> {
    use base64::Engine;
    let b = base64::engine::general_purpose::STANDARD
        .decode(text)
        .ok()?;
    let four = |c: &[u8]| Some(f32::from_le_bytes(c.try_into().ok()?));
    b.chunks(4).map(four).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    #[allow(clippy::unwrap_used)]
    fn parses_and_writes() {
        let v = parse(r#"{"a":[1,2.5,null,"xè\n"],"b":{"c":true}}"#.as_bytes()).unwrap();
        assert_eq!(v.get("a").unwrap().at(1).unwrap().f64(), Some(2.5));
        assert_eq!(v.get("a").unwrap().at(3).unwrap().str(), Some("x\u{e8}\n"));
        assert_eq!(v.get("b").unwrap().get("c").unwrap().bool(), Some(true));
        assert!(parse(b"{").is_err());
    }

    #[test]
    fn format_g_like_python() {
        assert_eq!(fmt_g(25.0), "25");
        assert_eq!(fmt_g(25.5), "25.5");
        assert_eq!(fmt_g(0.0001), "0.0001");
        assert_eq!(fmt_g(1234567.0), "1.23457e+06");
        assert_eq!(fmt_g(0.00001234), "1.234e-05");
        assert_eq!(fmt_g(100.0), "100");
    }

    #[test]
    fn rounding_like_python() {
        assert_eq!(round(2.675, 2), 2.67);
        assert_eq!(round(0.5, 0), 0.0);
        assert_eq!(round(1.5, 0), 2.0);
    }

    /// Every ASCII character and longer ones, alone and between text, against the rule written character by character; and it reads back.
    #[test]
    #[allow(clippy::unwrap_used)]
    fn a_text_is_escaped_as_character_by_character() {
        let rule = |c: char| match c {
            '"' => "\\\"".to_string(),
            '\\' => "\\\\".to_string(),
            '\n' => "\\n".to_string(),
            '\r' => "\\r".to_string(),
            '\t' => "\\t".to_string(),
            c if (c as u32) < 0x20 => format!("\\u{:04x}", c as u32),
            c => c.to_string(),
        };
        let chars: Vec<char> = (0..0x80u8)
            .map(char::from)
            .chain(['\u{80}', 'é', '→', '\u{fffd}', '𝑚'])
            .collect();
        let mut texts: Vec<String> = chars.iter().map(|c| c.to_string()).collect();
        texts.extend(chars.iter().map(|c| format!("m/z{c}é{c}{c}")));
        texts.push(chars.iter().collect());
        texts.push(String::new());
        for t in &texts {
            let mut o = Out::default();
            o.str(t);
            let want: String = t.chars().map(rule).collect();
            assert_eq!(o.0, format!("\"{want}\""));
            assert_eq!(parse(o.0.as_bytes()).unwrap().str(), Some(t.as_str()));
        }
    }
}
