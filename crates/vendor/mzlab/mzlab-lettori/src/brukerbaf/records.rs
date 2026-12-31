//! The chain of records of `analysis.baf`: each is a `u32` length (the whole record), a `u32` tag `0xBFA0xxxx` and a payload; several hold a header and a chain of the same kind.

use super::{broken, bytes, f32_at, find, u16_at, u32_at, u64_at};
use mzlab_core::error::Result;
use mzlab_core::idxread::ReadAt;
use mzlab_core::readers::Limits;
use std::collections::BTreeMap;

const BASE: u32 = 0xBFA0_0000;
pub const POINTERS: u32 = BASE | 0x0009;
pub const SUMMARY: u32 = BASE | 0x0008;
pub const TRAILER: u32 = BASE | 0x000A;
pub const ACQUISITION: u32 = BASE | 0x3001;
pub const SEGMENT: u32 = BASE | 0x2001;
pub const SPECTRUM: u32 = BASE | 0x2002;
pub const PROFILE: u32 = BASE | 0x1001;
pub const LINES: u32 = BASE | 0x1002;
pub const WRITER: u32 = BASE | 0x4001;
/// Serial number, instrument name and a second number.
pub const INSTRUMENT: u32 = BASE | 0x0024;
const DEFINITIONS: u32 = BASE | 0x3002;
const STRINGS: u32 = BASE | 0x3003;
const VARIABLES: u32 = BASE | 0x0001;
const PRECURSORS: u32 = BASE | 0x0005;
pub const CALIBRATION: u32 = BASE | 0x0006;
const SEGMENT_VARIABLES: u32 = BASE | 0x000D;

/// The bytes read ahead at a record: the records of a spectrum follow one another, so one read serves several heads.
const AHEAD: u64 = 16 << 10;

/// `analysis.baf` with the last bytes read.
pub struct Source {
    pub data: Box<dyn ReadAt>,
    pub dim: u64,
    at: u64,
    held: Vec<u8>,
}

impl Source {
    pub fn new(data: Box<dyn ReadAt>, dim: u64) -> Source {
        Source {
            data,
            dim,
            at: 0,
            held: Vec::new(),
        }
    }

    /// `n` bytes at `at`; an error of the format when they pass the end of the file.
    pub fn bytes(&mut self, at: u64, n: u64, limits: &Limits) -> Result<Vec<u8>> {
        if at.checked_add(n).is_none_or(|e| e > self.dim) {
            return Err(broken(format!("record past the end of the file at {at}")));
        }
        limits.fits(n)?;
        if n > AHEAD {
            let mut b = vec![0u8; n as usize];
            self.data.read_at(at, &mut b)?;
            return Ok(b);
        }
        if at < self.at || at + n > self.at + self.held.len() as u64 {
            self.held.clear();
            self.held.resize(AHEAD.min(self.dim - at) as usize, 0);
            self.at = at;
            if let Err(e) = self.data.read_at(at, &mut self.held) {
                self.held.clear();
                return Err(e);
            }
        }
        let i = (at - self.at) as usize;
        Ok(self.held[i..i + n as usize].to_vec())
    }

    /// Length and tag of the record at `at`, which ends inside the file.
    pub fn head(&mut self, at: u64, limits: &Limits) -> Result<(u64, u32)> {
        let h = self.bytes(at, 8, limits)?;
        let (len, tag) = (
            u64::from(u32_at(&h, 0).unwrap_or(0)),
            u32_at(&h, 4).unwrap_or(0),
        );
        let inside = at.checked_add(len).is_some_and(|e| e <= self.dim);
        if len < 8 || !inside || tag & 0xFFFF_0000 != BASE {
            return Err(broken(format!(
                "no record at {at} (length {len}, tag {tag:#x})"
            )));
        }
        Ok((len, tag))
    }

    /// The whole record at `at`, which has the tag `tag`.
    pub fn record(&mut self, at: u64, tag: u32, limits: &Limits) -> Result<Vec<u8>> {
        match self.head(at, limits)? {
            (len, t) if t == tag => self.bytes(at, len, limits),
            (_, t) => Err(broken(format!(
                "record {t:#x} at {at} where {tag:#x} was expected"
            ))),
        }
    }
}

/// The sub-records of `b[start..]` as (tag, whole bytes); they must fill it.
fn chain(b: &[u8], start: usize) -> Result<Vec<(u32, &[u8])>> {
    let mut out = Vec::new();
    let mut p = start;
    while p < b.len() {
        let len = u32_at(b, p).unwrap_or(0) as usize;
        let tag = u32_at(b, p + 4).unwrap_or(0);
        let Some(r) = b
            .get(p..p.saturating_add(len))
            .filter(|_| len >= 8 && tag & 0xFFFF_0000 == BASE)
        else {
            return Err(broken(format!("sub-record at byte {p} of a record")));
        };
        out.push((tag, r));
        p += len;
    }
    Ok(out)
}

/// A NUL-terminated Latin-1 string.
fn text(b: &[u8], at: usize) -> String {
    let b = b.get(at..).unwrap_or(&[]);
    b.iter()
        .take_while(|&&c| c != 0)
        .map(|&c| char::from(c))
        .collect()
}

/// The strings of record `rec` from byte `at`, one after the other (at most `n`).
pub fn texts(rec: &[u8], mut at: usize, n: usize) -> Vec<String> {
    let mut out = Vec::new();
    while out.len() < n && at < rec.len() {
        out.push(text(rec, at));
        at += out.last().map_or(0, |s| s.chars().count()) + 1;
    }
    out
}

/// The offsets of the summary table and of the trailer index, from the first record.
pub fn pointers(rec: &[u8]) -> (u64, u64) {
    (u64_at(rec, 20).unwrap_or(0), u64_at(rec, 28).unwrap_or(0))
}

/// The definition of a variable of the acquisition.
#[derive(Debug, Default, Clone)]
pub struct Definition {
    pub name: String,
    pub label: String,
    /// `0:Positive;1:Negative`.
    pub values: String,
    pub unit: String,
    pub kind: u8,
}

impl Definition {
    fn number(&self, raw: [u8; 8]) -> Option<f64> {
        match self.kind {
            2 | 10 => Some(f64::from_le_bytes(raw)),
            0 | 1 | 3..=5 => Some(i64::from_le_bytes(raw) as f64),
            _ => None,
        }
    }

    /// The value as the file words it (`CID` for 0 of `0:CID;1:ETD`), else its number.
    pub fn word(&self, v: f64) -> String {
        let named = self.values.split(';').find_map(|x| {
            let (k, t) = x.split_once(':')?;
            (k.trim().parse::<f64>().ok()? == v).then(|| t.trim().to_string())
        });
        named.unwrap_or_else(|| v.to_string())
    }
}

/// Values by variable id.
pub type Values = BTreeMap<u16, [u8; 8]>;

/// The acquisition header.
#[derive(Default)]
pub struct Acquisition {
    /// Start in local time with its offset, ISO 8601.
    pub started: Option<String>,
    /// Source path, instrument, operator, software, its version, method, a dotted version, a role, sample name.
    pub strings: Vec<String>,
    pub definitions: BTreeMap<u16, Definition>,
    /// Payloads of the reference calibrations.
    pub references: Vec<Vec<u8>>,
}

impl Acquisition {
    /// String `k`, when it says something.
    pub fn string(&self, k: usize) -> Option<String> {
        let s = self.strings.get(k)?.trim();
        (!s.is_empty()).then(|| s.to_string())
    }

    pub fn id(&self, name: &str) -> Option<u16> {
        self.definitions
            .iter()
            .find(|(_, d)| d.name == name)
            .map(|(k, _)| *k)
    }

    /// The number of variable `id` in `values`.
    pub fn number(&self, values: &Values, id: Option<u16>) -> Option<f64> {
        let id = id?;
        self.definitions.get(&id)?.number(*values.get(&id)?)
    }
}

/// The date block: day, month, year, offset (minutes), milliseconds, second, minute, hour, in UTC. The local time with its offset.
fn date(b: &[u8], at: usize) -> Option<String> {
    let v: [u8; 11] = bytes(b, at)?;
    let (day, month, year) = (
        i64::from(v[0]),
        i64::from(v[1]),
        i64::from(u16::from_le_bytes([v[2], v[3]])),
    );
    let (offset, ms) = (
        i64::from(i16::from_le_bytes([v[4], v[5]])),
        u16::from_le_bytes([v[6], v[7]]),
    );
    let (s, m, h) = (i64::from(v[8]), i64::from(v[9]), i64::from(v[10]));
    let ok = (1..=31).contains(&day) && (1..=12).contains(&month) && (1990..=2100).contains(&year);
    if !ok || s > 60 || m > 59 || h > 23 || ms > 999 || offset.abs() > 24 * 60 {
        return None;
    }
    let t = h * 60 + m + offset;
    let (y, mo, d) = shifted(year, month, day, t.div_euclid(1440));
    let t = t.rem_euclid(1440);
    let (sign, o) = (if offset < 0 { '-' } else { '+' }, offset.abs());
    Some(format!(
        "{y:04}-{mo:02}-{d:02}T{:02}:{:02}:{s:02}{sign}{:02}:{:02}",
        t / 60,
        t % 60,
        o / 60,
        o % 60
    ))
}

/// The day before (`by` -1), itself (0) or after (1).
fn shifted(y: i64, m: i64, d: i64, by: i64) -> (i64, i64, i64) {
    let leap = |y: i64| (y % 4 == 0 && y % 100 != 0) || y % 400 == 0;
    let days = |y: i64, m: i64| match m {
        2 => 28 + i64::from(leap(y)),
        4 | 6 | 9 | 11 => 30,
        _ => 31,
    };
    match d + by {
        0 if m == 1 => (y - 1, 12, 31),
        0 => (y, m - 1, days(y, m - 1)),
        n if n > days(y, m) && m == 12 => (y + 1, 1, 1),
        n if n > days(y, m) => (y, m + 1, 1),
        n => (y, m, n),
    }
}

/// The strings of a table: the first at the header size, then one slot per offset (0: empty, the slot keeps its place).
fn strings(rec: &[u8]) -> Vec<String> {
    let first = u32_at(rec, 8).unwrap_or(0) as usize;
    let slots = (12..first.min(rec.len()).saturating_sub(3)).step_by(4);
    let rest = slots.map_while(|p| match u32_at(rec, p)? as usize {
        0 => Some(String::new()),
        o => (o < rec.len()).then(|| text(rec, o)),
    });
    std::iter::once(text(rec, first)).chain(rest).collect()
}

fn definitions(rec: &[u8]) -> BTreeMap<u16, Definition> {
    let mut out = BTreeMap::new();
    let mut p = usize::from(u16_at(rec, 8).unwrap_or(0)).max(10);
    while let Some((id, d, len)) = definition(rec, p) {
        out.insert(id, d);
        p += len;
    }
    out
}

/// The variable defined at byte `p`: its id, itself and the length of the entry.
fn definition(rec: &[u8], p: usize) -> Option<(u16, Definition, usize)> {
    let (len, id) = (u16_at(rec, p)?, u16_at(rec, p + 2)?);
    let e = rec.get(p..p + usize::from(len)).filter(|e| e.len() >= 20)?;
    let s = |k: usize| match u16_at(e, 6 + 2 * k) {
        Some(o) if o > 0 => text(e, usize::from(o)),
        _ => String::new(),
    };
    let d = Definition {
        name: s(1),
        label: s(3),
        values: s(4),
        unit: s(6),
        kind: e[4],
    };
    Some((id, d, e.len()))
}

/// An entry is a few short strings; a longer one found in damaged bytes is chance.
const LONGEST: usize = 4096;

/// The most entries with a name that run exactly to the end of `b` (a header whose start is lost); `None` when none does.
pub fn definitions_filling(b: &[u8]) -> Option<BTreeMap<u16, Definition>> {
    // how many entries run from each byte to the end
    let mut count = vec![None; b.len() + 1];
    count[b.len()] = Some(0u32);
    for p in (0..b.len()).rev() {
        count[p] = definition(b, p)
            .filter(|(_, d, len)| {
                *len <= LONGEST
                    && !d.name.is_empty()
                    && d.name.bytes().all(|c| c.is_ascii_graphic())
            })
            .and_then(|(_, _, len)| count.get(p + len).copied().flatten())
            .map(|n| n + 1);
    }
    let start = (0..b.len()).rev().max_by_key(|&p| count[p])?;
    count[start]?;
    let mut out = BTreeMap::new();
    let mut p = start;
    while let Some((id, d, len)) = definition(b, p) {
        out.insert(id, d);
        p += len;
    }
    Some(out)
}

pub fn acquisition(rec: &[u8]) -> Result<Acquisition> {
    let mut a = Acquisition::default();
    // the date sits 40 bytes into the body, 44 in the files of 2008; the analysis name may follow it, before the first sub-record (the string table)
    let mut from = 48;
    for at in [48, 52] {
        a.started = date(rec, at);
        if a.started.is_some() {
            from = at + 12;
            break;
        }
    }
    let first = find(rec, from + 4, &STRINGS.to_le_bytes())
        .ok_or_else(|| broken("acquisition header"))?
        - 4;
    for (tag, r) in chain(rec, first)? {
        match tag {
            STRINGS => a.strings = strings(r),
            DEFINITIONS => a.definitions = definitions(r),
            CALIBRATION if r.len() > 12 => a.references.push(r[12..].to_vec()),
            _ => {}
        }
    }
    Ok(a)
}

/// `n` pairs (variable id, value) from byte `at`.
fn values(rec: &[u8], at: usize, n: usize) -> Result<Values> {
    (0..n)
        .map(|k| {
            let p = at + 10 * k;
            Some((u16_at(rec, p)?, bytes(rec, p + 2)?))
        })
        .collect::<Option<_>>()
        .ok_or_else(|| broken("variable list"))
}

/// The variables of a list whose header size and count are at bytes 8 and 12.
fn list(rec: &[u8]) -> Result<Values> {
    let (Some(h), Some(n)) = (u32_at(rec, 8), u32_at(rec, 12)) else {
        return Err(broken("variable list"));
    };
    if h as usize + 10 * n as usize > rec.len() {
        return Err(broken("variable list"));
    }
    values(rec, h as usize, n as usize)
}

/// A segment of the acquisition: its number and the variables of each scan type.
pub struct Segment {
    pub number: u32,
    pub lists: Vec<([u8; 4], Values)>,
}

pub fn segment(rec: &[u8]) -> Result<Segment> {
    let h = u32_at(rec, 8).ok_or_else(|| broken("segment"))? as usize;
    let mut lists = Vec::new();
    // an FT-ICR has no lists, and 0 as the size
    for (tag, r) in chain(rec, if h == 0 { rec.len() } else { h.max(20) })? {
        if tag == SEGMENT_VARIABLES {
            lists.push((bytes(r, 16).unwrap_or_default(), list(r)?));
        }
    }
    Ok(Segment {
        number: u32_at(rec, 16).unwrap_or(0),
        lists,
    })
}

/// A spectrum record.
#[derive(Debug, Default)]
pub struct Spectrum {
    pub segment: u32,
    /// The scan number, from 1.
    pub id: u32,
    /// The blocks it has: 1 a profile, 2 lines.
    pub blocks: u32,
    pub rt_ms: u32,
    /// Polarity (0 positive, 1 negative), ?, scan mode (0 full scan, 2 MS/MS, 4 in-source CID, 5 broad-band CID), ?.
    pub kind: [u8; 4],
    pub values: Values,
    /// The m/z isolated at each stage.
    pub precursors: Vec<f32>,
    pub calibration: Vec<u8>,
}

pub fn spectrum(rec: &[u8]) -> Result<Spectrum> {
    let u = |at: usize| u32_at(rec, at).ok_or_else(|| broken("spectrum record"));
    let mut s = Spectrum {
        segment: u(12)?,
        id: u(16)?,
        blocks: u(20)?,
        rt_ms: u(24)?,
        kind: bytes(rec, 32).ok_or_else(|| broken("spectrum record"))?,
        ..Spectrum::default()
    };
    for (tag, r) in chain(rec, (u(8)? as usize).max(36))? {
        match tag {
            VARIABLES => s.values = list(r)?,
            PRECURSORS => {
                let n = u32_at(r, 12).unwrap_or(0) as usize;
                if n.checked_mul(4).and_then(|n| n.checked_add(16)) != Some(r.len()) {
                    return Err(broken("precursor list"));
                }
                s.precursors = (0..n).filter_map(|k| f32_at(r, 16 + 4 * k)).collect();
            }
            CALIBRATION if r.len() > 12 => s.calibration = r[12..].to_vec(),
            _ => {}
        }
    }
    Ok(s)
}

/// (sum, maximum) of the line intensities of each spectrum, by id.
pub fn summary(rec: &[u8]) -> BTreeMap<u32, (f64, f64)> {
    let mut out = BTreeMap::new();
    let mut p = usize::from(u16_at(rec, 8).unwrap_or(0)).max(12);
    for _ in 0..u32_at(rec, 16).unwrap_or(0) {
        let Some(e) = u16_at(rec, p)
            .and_then(|n| rec.get(p..p + usize::from(n)))
            .filter(|e| e.len() >= 52)
        else {
            break;
        };
        if let (Some(id), Some(max), Some(sum)) = (u32_at(e, 20), f32_at(e, 40), f32_at(e, 44)) {
            out.insert(id, (f64::from(sum), f64::from(max)));
        }
        p += e.len();
    }
    out
}

/// The (id, offset) pairs of the trailer index: every segment, spectrum, profile, line and end-of-spectrum record.
pub fn trailer(rec: &[u8]) -> Vec<(u32, u64)> {
    let h = (u32_at(rec, 12).unwrap_or(64) as usize).max(16);
    let n = rec.len().saturating_sub(h) / 12;
    let pair = |k: usize| Some((u32_at(rec, h + 12 * k)?, u64_at(rec, h + 12 * k + 4)?));
    (0..n).filter_map(pair).collect()
}
