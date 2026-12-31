//! The parameters of the instrument. Spectrum 0 has the dictionary: number, name, label, unit and the words of the values. The numbers change with the version of the
//! instrument software, the names do not. Every spectrum has a list of numbers and values.

use super::{bytes, u16_at, u32_at};
use std::collections::BTreeMap;

/// Before a text (length with the closing zero, then the bytes) and before a list of texts (count, then the texts).
const TEXT: u32 = 0xBFAB_271D;
const LIST: u32 = 0xBFA0_0003;
/// The type of a number with decimals; the other is a whole number.
const DECIMAL: u32 = 1;

/// Number of a parameter -> its four bytes.
pub type Values = BTreeMap<u32, [u8; 4]>;

/// A text at `at` and where it ends. Files older than Unicode: Latin-1, with two units in the code page of DOS.
fn text(b: &[u8], at: usize) -> Option<(String, usize)> {
    if u32_at(b, at)? != TEXT {
        return None;
    }
    let from = at + 8;
    let n = u32_at(b, at + 4)? as usize;
    let t = b.get(from..from.checked_add(n)?)?;
    let t = t.strip_suffix(&[0]).unwrap_or(t);
    Some((t.iter().map(|&c| char::from(c)).collect(), from + n))
}

fn list(b: &[u8], at: usize) -> Option<(Vec<String>, usize)> {
    if u32_at(b, at)? != LIST {
        return None;
    }
    let (n, mut at) = (u32_at(b, at + 4)?, at + 8);
    let mut out = Vec::new();
    for _ in 0..n {
        let (t, end) = text(b, at)?;
        out.push(t);
        at = end;
    }
    Some((out, at))
}

/// Every text of a block, in order, empty ones included.
pub fn texts(b: &[u8]) -> Vec<String> {
    let (mut out, mut at) = (Vec::new(), 0);
    while at + 8 <= b.len() {
        match text(b, at) {
            Some((t, end)) => {
                out.push(t);
                at = end;
            }
            None => at += 1,
        }
    }
    out
}

/// The first date of a block, in UTC: marker and version, then milliseconds with the seconds, minute, hour, day, month, year.
pub fn date(b: &[u8]) -> Option<String> {
    let mark = 0xBFAE_4569_u32.to_le_bytes();
    let at = b.windows(4).position(|w| w == mark)? + 8;
    let [a, c, minute, hour, day, month, y, z]: [u8; 8] = bytes(b, at)?;
    let (s, year) = (
        u16::from_le_bytes([a, c]) / 1000,
        u16::from_le_bytes([y, z]),
    );
    let ok = s < 61 && minute < 60 && hour < 24 && (1..=31).contains(&day);
    (ok && (1..=12).contains(&month) && (1990..=2100).contains(&year))
        .then(|| format!("{year:04}-{month:02}-{day:02}T{hour:02}:{minute:02}:{s:02}Z"))
}

pub struct Definition {
    pub name: String,
    label: String,
    pub unit: String,
    decimal: bool,
    /// The words of the values that have one.
    words: Vec<(i32, String)>,
}

impl Definition {
    /// The definition at `at`, with its number, and where it ends.
    fn read(b: &[u8], at: usize) -> Option<(u32, Definition, usize)> {
        let (id, kind) = (u32_at(b, at)?, u32_at(b, at + 4)?);
        let (name, p) = text(b, at + 8)?;
        let (label, p) = text(b, p)?;
        u16_at(b, p)?;
        let (unit, p) = text(b, p + 2)?;
        let (_format, p) = text(b, p)?;
        let (_module, p) = text(b, p)?;
        let (values, p) = list(b, p)?;
        let (words, p) = list(b, p)?;
        let unit = match unit.trim() {
            "\u{e6}s" => "\u{b5}s",
            "\u{f8}C" => "\u{b0}C",
            // `1:on` explains the value
            u if u.contains(':') => "",
            u => u,
        };
        let d = Definition {
            name,
            label,
            unit: unit.to_string(),
            decimal: kind == DECIMAL,
            words: values
                .iter()
                .zip(words)
                .filter_map(|(v, w)| Some((v.trim().parse().ok()?, w)))
                .collect(),
        };
        Some((id, d, p))
    }

    pub fn label(&self) -> &str {
        if self.label.is_empty() {
            &self.name
        } else {
            &self.label
        }
    }

    fn number(&self, raw: [u8; 4]) -> Option<f64> {
        let v = if self.decimal {
            f64::from(f32::from_le_bytes(raw))
        } else {
            f64::from(i32::from_le_bytes(raw))
        };
        v.is_finite().then_some(v)
    }

    /// The value as the instrument words it.
    pub fn word(&self, raw: [u8; 4]) -> String {
        if self.decimal {
            return f32::from_le_bytes(raw).to_string();
        }
        let v = i32::from_le_bytes(raw);
        let word = self.words.iter().find(|w| w.0 == v);
        word.map_or_else(|| v.to_string(), |w| w.1.clone())
    }
}

#[derive(Default)]
pub struct Dictionary {
    pub by_number: BTreeMap<u32, Definition>,
    numbers: BTreeMap<String, u32>,
}

impl Dictionary {
    pub fn new(b: &[u8]) -> Dictionary {
        let mut out = Dictionary::default();
        let mut at = 0;
        while at + 16 <= b.len() {
            // a definition is told by its name: a text eight bytes after its start
            let found = (u32_at(b, at + 8) == Some(TEXT)).then(|| Definition::read(b, at));
            match found.flatten() {
                Some((id, d, end)) => {
                    out.numbers.entry(d.name.clone()).or_insert(id);
                    out.by_number.entry(id).or_insert(d);
                    at = end;
                }
                None => at += 1,
            }
        }
        out
    }

    pub fn number(&self, values: &Values, name: &str) -> Option<f64> {
        let id = self.numbers.get(name)?;
        self.by_number.get(id)?.number(*values.get(id)?)
    }

    /// The values of a list with their definitions, in the order of the numbers.
    pub fn known<'a>(
        &'a self,
        values: &'a Values,
    ) -> impl Iterator<Item = (&'a Definition, [u8; 4])> {
        let one = |(id, raw): (&u32, &[u8; 4])| Some((self.by_number.get(id)?, *raw));
        values.iter().filter_map(one)
    }
}
