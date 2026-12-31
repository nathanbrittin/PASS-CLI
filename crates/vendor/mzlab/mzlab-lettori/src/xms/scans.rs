//! The scans of a `.xms` file. A record of 282 bytes says when each was measured, over which masses of the first and the third quadrupole, by which event of
//! which segment of the method, and where its peaks are; a peak is a mass, an intensity and a flag. An MRM event measures one transition a scan, in turn.

use super::parts::{bytes, Parts};
use super::sms::{self, Trap};
use super::{broken, f64_at, u16_at, u32_at};
use mzlab_core::error::Result;
use mzlab_core::readers::{Limits, Member};

const RECORD: usize = 282;
/// Bytes read at a time by the check of the peaks.
const BLOCK: u64 = 1 << 22;
pub const PEAK: usize = 17;
/// The events of a segment: how many, the first, and the bytes of one.
const EVENT_COUNT: usize = 18;
const EVENTS: usize = 199;
const EVENT: usize = 242;
/// A window narrower than this (m/z) holds one ion; a scan covers more.
const NARROW: f64 = 2.0;

/// Without the last digits a sum of decimals leaves.
fn rounded(x: f64) -> f64 {
    (x * 1e4).round() / 1e4
}

/// The masses one quadrupole let through during a scan.
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Window {
    /// Not used as a filter.
    Open,
    One(f64),
    Range(f64, f64),
}

impl Window {
    fn new(a: f64, b: f64) -> Window {
        let (lo, hi) = (a.min(b), a.max(b));
        if hi.is_nan() || hi <= 0.0 {
            Window::Open
        } else if hi - lo < NARROW {
            // the middle of 165.55 and 164.85, as the method spells it
            Window::One(rounded((lo + hi) / 2.0))
        } else {
            Window::Range(lo, hi)
        }
    }
}

/// What the method says of an event.
#[derive(Clone, Copy, Default)]
pub struct Event {
    pub polarity: i8,
    /// The collision energy, in V without its sign.
    pub energy: Option<f64>,
}

#[derive(Clone, Copy)]
pub struct Scan {
    pub number: u32,
    /// Minutes.
    pub time: f64,
    pub total: f64,
    pub q1: Window,
    pub q3: Window,
    /// The highest peak of a scan: its intensity.
    pub top: f64,
    pub segment: u16,
    pub place: u16,
    pub event: Event,
    /// Where its peaks are, and how many bytes they take.
    pub at: u64,
    pub length: u32,
    /// A scan of an ion trap (`.sms`): it has no filter.
    pub trap: Option<Trap>,
}

pub struct Scans {
    pub list: Vec<Scan>,
    /// Scans the file declares and does not hold whole.
    pub lost: usize,
    /// The file ends before the last peak.
    pub cut: bool,
}

/// The events of each segment. Polarity is told twice, by the kind of the event (even is positive) and by a number: when they disagree it is not known.
fn events(m: &mut Member, p: &Parts, limits: &Limits) -> Result<Vec<Vec<Event>>> {
    let b = bytes(m, p.segments, p.scans, limits)?;
    let size = b.len() / usize::from(p.segment_count.max(1));
    let one = |e: &[u8]| Event {
        polarity: match (u16_at(e, 22) % 2, f64_at(e, 210)) {
            (0, 1.0) => 1,
            (1, 0.0) => -1,
            _ => 0,
        },
        energy: Some(f64_at(e, 186).abs()).filter(|v| v.is_finite() && *v > 0.0),
    };
    let segment = |s: &[u8]| {
        let count = s.get(EVENT_COUNT).map_or(0, |n| usize::from(*n));
        let table = s.get(EVENTS..).unwrap_or(&[]);
        table.chunks_exact(EVENT).take(count).map(one).collect()
    };
    Ok(b.chunks_exact(size.max(1)).map(segment).collect())
}

impl Scans {
    pub fn read(m: &mut Member, p: &Parts, limits: &Limits) -> Result<Scans> {
        let room = (p.peaks - p.scans) / RECORD as u64;
        let declared = limits.ok_entries(room.min(p.scan_count.into()))?;
        let events = events(m, p, limits)?;
        let b = bytes(m, p.scans, p.scans + (declared * RECORD) as u64, limits)?;
        let end = p.end.min(m.dim);
        let mut out = Scans {
            list: Vec::with_capacity(declared),
            lost: 0,
            cut: m.dim < p.end,
        };
        for r in b.chunks_exact(RECORD) {
            let (length, at) = (u32_at(r, 0), p.peaks + u64::from(u32_at(r, 4)));
            let (segment, place) = (u16_at(r, 92), u16_at(r, 94));
            let of = segment
                .checked_sub(1)
                .and_then(|s| events.get(usize::from(s)));
            let s = Scan {
                number: u32_at(r, 12),
                time: f64_at(r, 16),
                total: f64_at(r, 24),
                q1: Window::new(f64_at(r, 32), f64_at(r, 40)),
                q3: Window::new(f64_at(r, 48), f64_at(r, 56)),
                top: f64_at(r, 270),
                segment,
                place,
                event: of
                    .and_then(|e| e.get(usize::from(place)).copied())
                    .unwrap_or_default(),
                at,
                length,
                trap: None,
            };
            let whole = (length as usize).is_multiple_of(PEAK) && at + u64::from(length) <= end;
            let sound = [s.time, s.total, s.top]
                .iter()
                .all(|v| v.is_finite() && *v >= 0.0);
            // the scans are numbered from 1: a record of zeros is a part a stopped download left blank
            if whole && sound && s.number > 0 {
                out.list.push(s);
            }
        }
        out.lost = declared - out.list.len();
        out.check(m, limits)?;
        Ok(out)
    }

    /// Leaves out and counts the spectra whose peaks are damaged. The peaks follow one another: they are read many scans at a time.
    pub fn check(&mut self, m: &mut Member, limits: &Limits) -> Result<()> {
        let (mut block, mut from) = (Vec::new(), 0);
        let mut sound = Vec::with_capacity(self.list.len());
        for s in &self.list {
            let (at, len) = (s.at, u64::from(s.length));
            if s.single().is_some() {
                sound.push(true);
                continue;
            }
            if at < from || at + len > from + block.len() as u64 {
                let size = len.max(BLOCK).min(m.dim - at);
                (block, from) = (bytes(m, at, at + size, limits)?, at);
            }
            let first = (at - from) as usize;
            sound.push(s.unpack(&block[first..first + len as usize]).is_ok());
        }
        let before = self.list.len();
        let mut sound = sound.into_iter();
        self.list.retain(|_| sound.next().unwrap_or(true));
        self.lost += before - self.list.len();
        Ok(())
    }
}

impl Scan {
    /// The peaks, in the order of their mass.
    pub fn peaks(&self, m: &mut Member, limits: &Limits) -> Result<(Vec<f64>, Vec<f32>)> {
        let b = bytes(m, self.at, self.at + u64::from(self.length), limits)?;
        self.unpack(&b)
    }

    fn unpack(&self, b: &[u8]) -> Result<(Vec<f64>, Vec<f32>)> {
        let mut v: Vec<(f64, f64)> = match self.trap {
            Some(_) => sms::peaks(b).unwrap_or_else(|| vec![(f64::NAN, 0.0)]),
            None => b
                .chunks_exact(PEAK)
                .map(|p| (f64_at(p, 0), f64_at(p, 8)))
                .collect(),
        };
        let sound = |&(mz, y): &(f64, f64)| mz.is_finite() && mz > 0.0 && y.is_finite();
        if !v.iter().all(sound) {
            return Err(broken(format!("the peaks of scan {}", self.number)));
        }
        if !v.is_sorted_by(|a, b| a.0 <= b.0) {
            mzlab_core::sortc::by_first(&mut v);
        }
        Ok(v.into_iter().map(|(mz, y)| (mz, y as f32)).unzip())
    }

    /// The one ion or transition this scan measured; `None` for a scan that is a spectrum.
    pub fn single(&self) -> Option<(Option<f64>, Option<f64>)> {
        match (self.q1, self.q3) {
            (Window::One(a), Window::One(b)) => Some((Some(a), Some(b))),
            (Window::One(a), Window::Open) => Some((Some(a), None)),
            (Window::Open, Window::One(b)) => Some((None, Some(b))),
            _ => None,
        }
    }

    pub fn level(&self) -> u8 {
        let both = self.q1 != Window::Open && self.q3 != Window::Open;
        if both {
            2
        } else {
            1
        }
    }

    /// The kind of the scan and its range, the same for every scan of an event.
    pub fn filter(&self) -> String {
        if let Some(t) = self.trap.filter(|t| t.high > 0.0) {
            return format!("scan {}-{}", t.low, t.high);
        }
        match (self.q1, self.q3) {
            (Window::Range(a, b), Window::Open) => format!("Q1 scan {a}-{b}"),
            (Window::Open, Window::Range(a, b)) => format!("Q3 scan {a}-{b}"),
            (Window::One(p), Window::Range(a, b)) => format!("product ion {p} scan {a}-{b}"),
            (Window::Range(a, b), Window::One(p)) => format!("precursor ion {p} scan {a}-{b}"),
            (Window::Range(a, b), Window::Range(c, _)) => {
                format!("neutral loss {} scan {a}-{b}", rounded(a - c))
            }
            _ => String::new(),
        }
    }

    pub fn precursor(&self) -> Option<f64> {
        match (self.q1, self.q3) {
            (Window::One(p), Window::Range(..)) => Some(p),
            _ => None,
        }
    }
}
