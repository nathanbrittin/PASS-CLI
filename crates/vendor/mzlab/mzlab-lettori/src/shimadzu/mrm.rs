//! MRM of the Shimadzu files as chromatograms: the points of a `.qgd` MRM record and of the records of `TLM Raw Data` (`.lcd` of a triple quadrupole) are (Q1, Q3, counts) at the time of
//! the record; one chromatogram per channel (event of the method, place in the event, Q1, Q3, polarity),
//! with the id `SRM SIC Q1=<q1> Q3=<q3> sample=1 period=1 experiment=<event> transition=<j>` as the `.wiff` reader writes it, with the
//! ` ce=`, ` dwell=` and ` name=` of the method the `.lcd` keeps.
//! A `TLM Raw Data` record is a 12-byte head (`FFFFFFFF`-style marker, sizes) and a zlib stream of `u32` pairs (Q1 × 100, Q3 × 100) and counts; `Spectrum Index` has 24 bytes per record.

use mzlab_core::sortc::SortC as _;
use std::collections::HashMap;
use std::io::Read;

use flate2::read::ZlibDecoder;
use mzlab_core::error::{Error, Result};
use mzlab_core::methodinfo::Transition;
use mzlab_core::mzml::{ChromKind, Chromatogram};
use mzlab_core::readers::Limits;

use super::rec::COUNTS;

const UNITS: &str = "number of detector counts";
/// The most bytes of one decompressed record (a record holds a few transitions).
const RECORD_MAX: u64 = 1 << 24;
/// Bytes of the head of a decompressed record, and of one point in it.
const HEAD: usize = 44;
const POINT: usize = 12;

/// What tells a channel from the others: the event of the method that measured it and its place in the event (two channels of one transition differ by
/// their collision energy, which the records do not hold), Q1 and Q3 as the integers of the file, and the polarity.
#[derive(Clone, Copy, PartialEq, Eq, Hash)]
pub(super) struct Channel {
    pub event: u32,
    pub place: usize,
    pub q1: u32,
    pub q3: u32,
    pub pol: i8,
}

/// One transition and its points.
pub(super) struct Series {
    pub event: u32,
    /// The place in the event (from 0).
    pub place: usize,
    pub q1: f64,
    pub q3: f64,
    pub pol: i8,
    /// What only the method says (`name`), as the id holds it: ` ce=` (V) and ` dwell=` (ms), then ` name=`.
    pub settings: String,
    pub name: String,
    pub t: Vec<f64>,
    pub y: Vec<f64>,
}

/// The series in the order of first appearance.
#[derive(Default)]
pub(super) struct Traces {
    chiavi: HashMap<Channel, usize>,
    pub series: Vec<Series>,
    points: usize,
}

impl Traces {
    /// Adds a point of channel `c`; `scale` is what divides the integers of the file to get m/z.
    pub(super) fn add(
        &mut self,
        c: Channel,
        scale: f64,
        t_min: f64,
        y: f64,
        limits: &Limits,
    ) -> Result<()> {
        self.points += 1;
        limits.ok_entries(self.points as u64)?;
        let j = match self.chiavi.get(&c) {
            Some(&j) => j,
            None => {
                limits.ok_entries(self.series.len() as u64 + 1)?;
                self.series.push(Series {
                    event: c.event,
                    place: c.place,
                    q1: f64::from(c.q1) / scale,
                    q3: f64::from(c.q3) / scale,
                    pol: c.pol,
                    settings: String::new(),
                    name: String::new(),
                    t: Vec::new(),
                    y: Vec::new(),
                });
                self.chiavi.insert(c, self.series.len() - 1);
                self.series.len() - 1
            }
        };
        self.series[j].t.push(t_min);
        self.series[j].y.push(y);
        Ok(())
    }

    /// Gives each channel the energy, the dwell time and the compound of its transition in the method of the run: the same event and place, and the same masses to the
    /// hundredth the records keep. A channel the method does not hold stays as it is.
    pub(super) fn name(&mut self, m: &[Vec<Transition>]) {
        for s in &mut self.series {
            let event = (s.event as usize).checked_sub(1);
            let Some(rows) = event.and_then(|e| m.get(e)) else {
                continue;
            };
            let near = |a: f64, b: f64| (a - b).abs() < 0.011;
            if let Some(t) = rows
                .get(s.place)
                .filter(|t| near(t.q1, s.q1) && near(t.q3, s.q3))
            {
                for (key, x) in [("ce", t.ce.unwrap_or(0.0)), ("dwell", t.dwell)] {
                    if x > 0.0 {
                        s.settings += &format!(" {key}={x}");
                    }
                }
                if !t.name.is_empty() {
                    s.name = format!(" name={}", t.name);
                }
            }
        }
    }

    /// The chromatograms, numbered from `da` (the TIC takes the ones before).
    pub(super) fn chromatograms(&self, da: usize) -> Vec<Chromatogram> {
        self.series
            .iter()
            .enumerate()
            .map(|(j, s)| Chromatogram {
                index: da + j,
                id: format!(
                    "SRM SIC Q1={} Q3={}{} sample=1 period=1 experiment={} transition={j}{}{}",
                    s.q1,
                    s.q3,
                    s.settings,
                    s.event.max(1),
                    match s.pol {
                        1 => " polarity=positive",
                        -1 => " polarity=negative",
                        _ => "",
                    },
                    s.name
                ),
                kind: ChromKind::Srm,
                q1: Some(s.q1),
                q3: Some(s.q3),
                unit: UNITS.into(),
                time: s.t.clone(),
                intensity: s.y.clone(),
            })
            .collect()
    }
}

/// The polarity a record of `TLM Raw Data` says in the `u32` at 36 of its decompressed head: 0 positive, 1 negative (every record of a run that switches
/// polarity agrees with its msconvert mzML). Bits 6–7 of the byte at 33 are something else: they are set on positive events too.
pub(super) fn polarity_tlm(r: &[u8]) -> i8 {
    match u32_at(r, 36) {
        Some(0) => 1,
        Some(1) => -1,
        _ => 0,
    }
}

/// The event of the method (from 1) that made a record of `TLM Raw Data`: the `u32` at 8 of its decompressed head.
pub(super) fn event_tlm(r: &[u8]) -> u32 {
    u32_at(r, 8).unwrap_or(0)
}

fn u32_at(b: &[u8], at: usize) -> Option<u32> {
    Some(u32::from_le_bytes(b.get(at..at + 4)?.try_into().ok()?))
}

/// The decompressed record at `off` of `raw`, `None` when it is not a record (the marker, the sizes or the stream do not agree).
pub(super) fn record(raw: &[u8], off: usize) -> Option<Vec<u8>> {
    let us = u32_at(raw, off.checked_add(4)?)?;
    if u64::from(us) > RECORD_MAX {
        return None;
    }
    let z = raw.get(off.checked_add(12)?..end(raw, off)?)?;
    let mut out = Vec::new();
    ZlibDecoder::new(z)
        .take(u64::from(us) + 1)
        .read_to_end(&mut out)
        .ok()?;
    (out.len() == usize::try_from(us).ok()?).then_some(out)
}

/// Where the compressed record at `off` ends (its 12-byte head and its stream), `None` when the head is not in `raw` or the sum does not fit.
pub(super) fn end(raw: &[u8], off: usize) -> Option<usize> {
    let cs = usize::try_from(u32_at(raw, off.checked_add(8)?)?).ok()?;
    off.checked_add(12)?.checked_add(cs)
}

/// The entries whose record shares bytes with the record of another entry. A real file writes each record once, one after the other; a record named by many
/// entries (or records laid over each other) would be inflated once per entry, up to 16 MB each from a few KB of the file.
pub(super) fn shared(raw: &[u8], offs: &[usize]) -> Vec<bool> {
    let mut spans: Vec<(usize, usize, usize)> = offs
        .iter()
        .enumerate()
        .filter_map(|(i, &o)| Some((o, end(raw, o)?, i)))
        .collect();
    spans.sortc();
    let mut out = vec![false; offs.len()];
    let mut owner: Option<(usize, usize)> = None; // (end, entry) of the span that reaches furthest so far
    for &(a, b, i) in &spans {
        match owner {
            Some((e, j)) if a < e => {
                for k in [i, j] {
                    if let Some(x) = out.get_mut(k) {
                        *x = true;
                    }
                }
                if b > e {
                    owner = Some((b, i));
                }
            }
            _ => owner = Some((b, i)),
        }
    }
    out
}

/// The points (Q1 × 100, Q3 × 100, counts) of a decompressed record; `None` when its length is not `head + n × 12`.
pub(super) fn points(r: &[u8]) -> Option<Vec<(u32, u32, u64)>> {
    let n = usize::try_from(u32_at(r, 40)?).ok()?;
    if n.checked_mul(POINT)?.checked_add(HEAD)? != r.len() {
        return None;
    }
    Some(
        (0..n)
            .filter_map(|j| {
                let p = HEAD + j * POINT;
                Some((
                    u32_at(r, p)?,
                    u32_at(r, p + 4)?,
                    u64::from(u32_at(r, p + 8)? & COUNTS),
                ))
            })
            .collect(),
    )
}

/// The entries of `Spectrum Index` of `TLM Raw Data`: (offset of the record in `MS Raw Data`) of each, 24 bytes per record `(length, scan, offset, 0, a, b)`.
pub(super) fn offset_tlm(idx: &[u8], n: usize, limits: &Limits) -> Result<Vec<usize>> {
    limits.ok_entries(n as u64)?;
    if idx.len() < 24 * n {
        return Err(Error::new("err.file.shimadzu").with("detail", "Spectrum Index is short"));
    }
    Ok((0..n)
        .map(|i| u32_at(idx, 24 * i + 8).map_or(usize::MAX, |o| o as usize))
        .collect())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    #[test]
    fn record_round_trip() {
        let mut r = vec![0u8; HEAD];
        r[40..44].copy_from_slice(&1u32.to_le_bytes());
        r[8] = 3;
        r[33] = 0xcd;
        for v in [17610u32, 15910, 42] {
            r.extend_from_slice(&v.to_le_bytes());
        }
        let mut z = flate2::write::ZlibEncoder::new(Vec::new(), flate2::Compression::fast());
        z.write_all(&r).unwrap();
        let z = z.finish().unwrap();
        let mut raw = vec![0xffu8; 4];
        raw.extend_from_slice(&(r.len() as u32).to_le_bytes());
        raw.extend_from_slice(&(z.len() as u32).to_le_bytes());
        raw.extend_from_slice(&z);
        let d = record(&raw, 0).expect("record");
        assert_eq!(points(&d), Some(vec![(17610, 15910, 42)]));
        // the byte at 33 is not the polarity
        assert_eq!((polarity_tlm(&d), event_tlm(&d)), (1, 3));
        // the top bit of the counts is a mark
        r[HEAD + 11] = 0x80;
        assert_eq!(points(&r), Some(vec![(17610, 15910, 42)]));
        r[36] = 1;
        assert_eq!(polarity_tlm(&r), -1);
        r[36] = 7;
        assert_eq!(polarity_tlm(&r), 0);
        assert!(record(&raw[..raw.len() - 3], 0).is_none());
    }
}
