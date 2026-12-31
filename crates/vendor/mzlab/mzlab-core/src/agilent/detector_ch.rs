//! The signal files of a detector (`dad1A.ch`, `FID1A.ch`) and the head they share with the UV files (`detector.rs`). Two generations of head: versions of up to
//! two digits have texts of one byte a character, the later ones UTF-16 and other places. Layouts: `docs/agenti/agilent-detectors.md`.

use super::{at, chromatogram, f64_at, scale, version};
use crate::mzml::{ChromKind, Chromatogram};

/// Where a generation of files keeps what is read of its head.
pub(super) struct Places {
    /// Bytes of a character of its texts.
    wide: usize,
    /// The step between two points, in seconds: two u16, the first divided by the second.
    step: usize,
    unit: usize,
    says: usize,
    zero: usize,
    factor: usize,
    /// What the head says of the run, by the name it has in the method document.
    pub(super) run: [(&'static str, usize); 6],
}

const OLD: Places = Places {
    wide: 1,
    step: 0x212,
    unit: 0x244,
    says: 0x254,
    zero: 0x27C,
    factor: 0x284,
    run: [
        ("file type", 0x04),
        ("sample", 0x18),
        ("operator", 0x94),
        ("date", 0xB2),
        ("instrument", 0xD0),
        ("method", 0xE4),
    ],
};
const NEW: Places = Places {
    wide: 2,
    step: 0x101A,
    unit: 0x104C,
    says: 0x1075,
    zero: 0x1274,
    factor: 0x127C,
    run: [
        ("file type", 0x15B),
        ("sample", 0x35A),
        ("operator", 0x758),
        ("date", 0x957),
        ("vial", 0xFD7),
        ("method", 0xA0E),
    ],
};

/// The generation of the file, by the length of its version.
pub(super) fn places(b: &[u8]) -> &'static Places {
    if version(b).len() < 3 {
        &OLD
    } else {
        &NEW
    }
}

impl Places {
    /// What the file says it is a trace of.
    pub(super) fn says_of(&self, b: &[u8]) -> String {
        self.text(b, self.says)
    }

    /// The text at `from`: a byte with the count of its characters, then those.
    pub(super) fn text(&self, b: &[u8], from: usize) -> String {
        let n = b.get(from).map_or(0, |n| usize::from(*n));
        let raw = b.get(from + 1..from + 1 + self.wide * n).unwrap_or(&[]);
        let units = raw.chunks_exact(self.wide);
        // one byte a character is Latin-1, whose codes are the ones of UTF-16
        let units: Vec<u16> = units
            .map(|c| u16::from_le_bytes([c[0], c.get(1).copied().unwrap_or(0)]))
            .collect();
        let text = String::from_utf16_lossy(&units);
        text.trim_matches(|c: char| c.is_whitespace() || c == '\0')
            .to_string()
    }
}

/// Where the points begin: a number of blocks of 512 bytes in the old heads (from 1), a fixed place in the others, whose number is not always true.
fn start(b: &[u8], p: &Places) -> usize {
    match at(b, 0x108).map(u32::from_be_bytes) {
        Some(n @ 2..=16) if p.wide == 1 => (n as usize - 1) * 512,
        _ if p.wide == 1 => 0x400,
        _ => super::CH_DATA,
    }
}

/// Versions 8, 30 and 130: blocks of `0x10`, a count and that many values, each the difference from the one before, or -32768 and the value itself in 4 bytes.
fn blocks(b: &[u8]) -> (Vec<f64>, bool) {
    let (mut y, mut v, mut p) = (Vec::new(), 0i32, 0);
    while let Some([0x10, n]) = at(b, p) {
        p += 2;
        for _ in 0..n {
            let Some(d) = at(b, p).map(i16::from_be_bytes) else {
                return (y, false);
            };
            p += 2;
            if d == i16::MIN {
                let Some(whole) = at(b, p).map(i32::from_be_bytes) else {
                    return (y, false);
                };
                (v, p) = (whole, p + 4);
            } else {
                v = v.wrapping_add(i32::from(d));
            }
            y.push(f64::from(v));
        }
    }
    // two zero bytes close the last block
    (y, at(b, p) == Some([0, 0]))
}

/// Versions 81 and 181: each value changes the slope by a difference, or is 32767 and the value itself in 6 bytes.
fn slopes(b: &[u8]) -> (Vec<f64>, bool) {
    let (mut y, mut v, mut slope, mut p) = (Vec::new(), 0i64, 0i64, 0);
    while let Some(d) = at(b, p).map(i16::from_be_bytes) {
        p += 2;
        if d == i16::MAX {
            let Some([a, c, e, f, g, h]) = at(b, p) else {
                return (y, false);
            };
            let sign = if a & 0x80 != 0 { 0xff } else { 0 };
            (v, slope, p) = (i64::from_be_bytes([sign, sign, a, c, e, f, g, h]), 0, p + 6);
        } else {
            slope = slope.wrapping_add(i64::from(d));
            v = v.wrapping_add(slope);
        }
        y.push(v as f64);
    }
    (y, p == b.len())
}

/// Version 179: plain little-endian `f64` to the end of the file.
fn plain(b: &[u8]) -> (Vec<f64>, bool) {
    let y: Vec<f64> = (b.chunks_exact(8))
        .filter_map(|c| at(c, 0).map(f64::from_le_bytes))
        .collect();
    let whole = y.len() * 8 == b.len();
    (y, whole)
}

/// Why a signal file gives no trace.
const CUT: &str = "cut short, its trace is not read";
/// The factor of version 8, which has none of its own. No file of it was seen.
const FACTOR_8: f64 = 1.333_211_100_475_53;

pub(super) const VERSIONS: [&[u8]; 6] = [b"8", b"30", b"81", b"130", b"179", b"181"];

/// The points of a file and their times (ms).
struct Points {
    y: Vec<f64>,
    first: f64,
    step: f64,
    /// How many points the head tells of, when some are missing.
    of: Option<usize>,
}

fn slopes_of(version: &[u8]) -> bool {
    matches!(version, b"81" | b"181")
}

fn points(b: &[u8], p: &Places) -> Option<Points> {
    let v = version(b);
    let data = b.get(start(b, p)..)?;
    let raw: [[u8; 4]; 2] = [at(b, 0x11A)?, at(b, 0x11E)?];
    let differences = matches!(v, b"8" | b"30" | b"130");
    let [first, last] = if differences {
        raw.map(|b| f64::from(i32::from_be_bytes(b)))
    } else {
        raw.map(|b| f64::from(f32::from_be_bytes(b)))
    };
    let (mut y, ended) = match v {
        _ if slopes_of(v) => slopes(data),
        b"179" => plain(data),
        _ => blocks(data),
    };
    if y.is_empty() || !(first.is_finite() && last.is_finite() && last >= first) {
        return None;
    }
    // the step of the head tells how many there should be; the last time is that of the last point, or in some files with slopes one step after it
    let word = |k| at(b, k).map(u16::from_be_bytes).filter(|n| *n > 0);
    let step = word(p.step).zip(word(p.step + 2));
    let step = step.map(|(a, b)| 1000.0 * f64::from(a) / f64::from(b));
    let Some(step) = step.filter(|s| last == first || *s <= last - first) else {
        let gaps = y.len() - usize::from(!slopes_of(v));
        let step = (last - first) / gaps.max(1) as f64;
        return ended.then_some(Points {
            y,
            first,
            step,
            of: None,
        });
    };
    let gaps = ((last - first) / step).round() as usize;
    // some end with a word that is no point
    y.truncate(gaps.saturating_add(1));
    let whole = y.len() > gaps || (ended && y.len() == gaps);
    let spread = match (whole, gaps) {
        (true, 1..) if slopes_of(v) => (last - first) / gaps as f64,
        (true, 1..) if y.len() > 1 => (last - first) / (y.len() - 1) as f64,
        _ => step,
    };
    Some(Points {
        y,
        first,
        step: spread,
        of: (!whole).then(|| gaps.saturating_add(1)),
    })
}

/// The points of an instrument trace (`.IT` of OpenLab): the time (ms) and the value of each, and how many the head tells of when some are missing.
#[allow(clippy::type_complexity)]
fn readings(b: &[u8]) -> Option<(Vec<(f64, f64)>, Option<usize>)> {
    let two = b.get(super::CH_DATA..)?.chunks_exact(16);
    let point = |c: &[u8]| {
        Some((
            at(c, 0).map(f64::from_le_bytes)?,
            at(c, 8).map(f64::from_le_bytes)?,
        ))
    };
    let all: Vec<(f64, f64)> = two.filter_map(point).collect();
    let last = at(b, 0x11E).map(f32::from_be_bytes)?;
    let of = (f64::from(last) / 1000.0).round() as usize;
    let of = (all.len() < of).then_some(of);
    (!all.is_empty()).then_some((all, of))
}

/// The trace of the signal file `name`, and what it lacks; an error says why there is none.
pub(super) fn signal(name: &str, b: &[u8]) -> Result<(Chromatogram, Option<String>), String> {
    let p = places(b);
    let (raw, of) = if name.to_ascii_lowercase().ends_with(".it") {
        readings(b).ok_or(CUT)?
    } else {
        let found = points(b, p).ok_or(CUT)?;
        let ms = |k: usize| found.first + k as f64 * found.step;
        let y = found.y.iter().enumerate();
        (y.map(|(k, y)| (ms(k), *y)).collect(), found.of)
    };
    let own = f64_at(b, p.zero).zip(scale(b, p.factor));
    let (zero, scale) = match version(b) {
        b"8" => own.or(Some((0.0, FACTOR_8))),
        _ => own,
    }
    .ok_or("no scale of its values")?;
    let lost = of.map(|n| format!("{} of {n} points read", raw.len()));
    let points = raw
        .into_iter()
        .map(|(ms, y)| (ms / 60000.0, y * scale + zero));
    let read = points.filter(|(t, y)| t.is_finite() && y.is_finite());
    let (time, y) = read.unzip();
    let stem = name.rsplit_once('.').map_or(name, |(s, _)| s);
    let says = p.says_of(b);
    // «DAD A, Sig=254,4 Ref=off» in `dad1A.ch`, «DAD1A,Sig=254,4  Ref=off» in OpenLab: the name of the file has the detector and its channel
    let says = match (says.split_once(", "), says.split_once(',')) {
        _ if says.eq_ignore_ascii_case(stem) => "",
        (_, Some((head, rest))) if head.eq_ignore_ascii_case(stem) => rest.trim(),
        (Some((head, rest)), _) if head.len() <= 6 => rest.trim(),
        _ => says.as_str(),
    };
    let mut id = stem.to_ascii_uppercase();
    if !says.is_empty() {
        id = format!("{id}: {says}");
    }
    let mut c = chromatogram(id, p.text(b, p.unit), time, y);
    if let Some(pascal) = crate::pressure_unit::pascal_per(&c.unit) {
        c.kind = ChromKind::Pressure;
        c.unit = "pascal".into();
        c.intensity.iter_mut().for_each(|y| *y *= pascal);
    }
    Ok((c, lost))
}
