//! What the parameter streams of a Q-TOF `.lcd` say: the scan events of the method, the m/z calibration of each polarity and the precursors of the dependent scans.

use super::pb::Message;

/// The m/z values of these streams are × 1e9.
pub(super) const MZ_SCALE: f64 = 1e9;
/// The times of flight are × 1e12.
const TIME_SCALE: f64 = 1e12;
/// Raw time units of one profile bin.
const BIN_TIME: f64 = 4_294_967_296.0;
/// The fixed header before the message of `Mass Parameters`.
const PARAMETERS_HEAD: usize = 64;

/// A scan event of the method.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Event {
    pub number: u32,
    pub level: u8,
    pub negative: bool,
    /// Intensities are written as raw × 100 / `divisor`.
    pub divisor: u64,
    /// Scan range (m/z).
    pub window: (f64, f64),
}

impl Event {
    /// The intensity the maker's software gives for a raw one.
    pub(super) fn scale(&self, raw: u32) -> u64 {
        (u64::from(raw) * 200 + self.divisor) / (2 * self.divisor)
    }
}

/// The events of `QTFL RawData/Mass Parameters`; an event with no scan range or no divisor is left out. A file with one event does not number it: it is 1.
pub(super) fn events(b: &[u8]) -> Option<Vec<Event>> {
    let top = Message::of(b.get(PARAMETERS_HEAD..)?)?;
    let names = top.nested(80, 10);
    let list = top.nested(120, 10);
    let mut out = Vec::new();
    for e in &list {
        let id = e.int(10);
        let named = names.iter().find(|n| id.is_some() && n.int(10) == id);
        let number = match named {
            Some(n) => n.int(20),
            None => (list.len() == 1).then_some(1),
        };
        out.extend(event(e, number));
    }
    Some(out)
}

fn event(e: &Message, number: Option<u64>) -> Option<Event> {
    Some(Event {
        number: u32::try_from(number?).ok()?,
        level: match e.int(30)? {
            1 => 1,
            2 => 2,
            _ => return None,
        },
        negative: e.int(20) != Some(1),
        divisor: e.int(140).filter(|&d| d > 0 && d < 1 << 32)?,
        window: (e.int(80)? as f64 / MZ_SCALE, e.int(90)? as f64 / MZ_SCALE),
    })
}

/// The m/z of a time of flight: `(a + b·t)²`, `t` taken through the mass correction `c0 + c1·t` when the run was corrected after the acquisition.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Calibration {
    a: f64,
    b: f64,
    /// Place of its table in the file, from 1.
    pub table: usize,
    pub corrected: Option<(f64, f64)>,
}

impl Calibration {
    /// The least-squares line of √m/z on the time of the calibrant points (m/z × 1e9, time × 1e12).
    fn fit(points: &[(u64, u64)]) -> Option<Calibration> {
        let n = points.len() as f64;
        let (mut sx, mut sy, mut sxx, mut sxy) = (0.0, 0.0, 0.0, 0.0);
        for &(mz, t) in points {
            let (x, y) = (t as f64 / TIME_SCALE, (mz as f64 / MZ_SCALE).sqrt());
            sx += x;
            sy += y;
            sxx += x * x;
            sxy += x * y;
        }
        let den = n * sxx - sx * sx;
        let b = (n * sxy - sx * sy) / den;
        let c = Calibration {
            a: (sy - b * sx) / n,
            b,
            table: 0,
            corrected: None,
        };
        (points.len() >= 2 && den != 0.0 && c.a.is_finite() && c.b.is_finite()).then_some(c)
    }

    /// The m/z of a raw time, with the four decimals the maker's software gives.
    pub(super) fn mz(&self, raw: f64) -> f64 {
        let t = match self.corrected {
            None => raw / TIME_SCALE,
            Some((c0, c1)) => (c0 + c1 * raw) / TIME_SCALE,
        };
        let r = self.a + self.b * t;
        round4(r * r)
    }

    pub(super) fn bin(&self, bin: u64) -> f64 {
        self.mz(bin as f64 * BIN_TIME)
    }
}

/// Four decimals, to the last bit as the maker's software rounds them.
pub(super) fn round4(x: f64) -> f64 {
    (x * 1e4).round() * 1e-4
}

/// The calibration of positive and negative scans from `TOF Calibration Table`, which has three tables for each polarity. A method with dependent scans uses the first and one with survey
/// scans alone the third: this holds for the files that have a msconvert mzML (docs/agenti/shimadzu-qtof.md), no field that says it is known. The two differ by some ppm.
pub(super) fn calibrations(
    table: &[u8],
    correction: &[u8],
    fragments: bool,
) -> [Option<Calibration>; 2] {
    let place = if fragments { 0 } else { 2 };
    let top = Message::of(table).unwrap_or_default();
    let corrections = mass_corrections(correction);
    [(10, 0), (20, 1)].map(|(field, k)| {
        let table = top.messages(field).into_iter().nth(place)?;
        let mut points = Vec::new();
        for p in table.messages(20) {
            points.extend(p.int(10).zip(p.int(20)));
        }
        let mut c = Calibration::fit(&points)?;
        c.table = place + 1;
        c.corrected = corrections[k];
        Some(c)
    })
}

/// The linear correction of each polarity in `Mass Correction Cache`; an empty entry, or no stream, is a run that was not corrected.
fn mass_corrections(b: &[u8]) -> [Option<(f64, f64)>; 2] {
    let section = Message::of(b).unwrap_or_default().first(30);
    [10, 20].map(|field| {
        let c = section.first(field).first(10);
        let c = (c.double(10)?, c.double(20)?);
        (c.0.is_finite() && c.1.is_finite()).then_some(c)
    })
}

/// The precursor of a dependent scan.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Dependent {
    /// Its number, from 1.
    pub scan: u64,
    /// The number of the cycle of its survey scan.
    pub cycle: u64,
    pub mz: f64,
    /// The raw intensity of the precursor's peak in the survey scan.
    pub peak: Option<u64>,
}

/// The dependent scans of `QTFL RawData/DDA`.
pub(super) fn dependents(b: &[u8]) -> Vec<Dependent> {
    let mut out = Vec::new();
    for d in Message::of(b).unwrap_or_default().nested(10, 60) {
        let ion = d.first(70);
        if let (Some(scan), Some(cycle), Some(mz)) = (d.int(30), d.int(40), ion.int(10)) {
            out.push(Dependent {
                scan,
                cycle,
                mz: mz as f64 / MZ_SCALE,
                peak: ion.int(20),
            });
        }
    }
    out
}
