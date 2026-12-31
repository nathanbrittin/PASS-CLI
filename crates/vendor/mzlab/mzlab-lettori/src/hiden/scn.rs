//! `.scn`: the scans of one cycle. Each scan holds the next one inside itself, so the names come after the last one, in reverse.

use super::bytes::Cursor;

pub(super) const MAGIC: &[u8] = b"\x3a\x01\x01\0\0SCAN";
const START: usize = 10;
/// More scans than a method can hold: the file is damaged.
const MOST: usize = 4096;

#[derive(Debug, Clone, Default, PartialEq)]
pub(super) struct Scan {
    pub(super) name: String,
    /// What is scanned: `mass`, `electron-energy`, `none`.
    pub(super) over: String,
    /// The detector or gauge that is read.
    pub(super) input: String,
    pub(super) start: f64,
    pub(super) stop: f64,
    pub(super) step: f64,
    /// (value, is it a percentage of the automatic one). Otherwise milliseconds.
    pub(super) dwell: (f64, bool),
    pub(super) settle: (f64, bool),
    /// The factor of the gas and that of the detector.
    pub(super) factors: (f64, f64),
}

impl Scan {
    pub(super) fn mass(&self) -> bool {
        self.over == "mass"
    }

    pub(super) fn sweeps(&self) -> bool {
        self.start != self.stop
    }

    /// The points of a whole scan.
    pub(super) fn points(&self) -> usize {
        let n = ((self.stop - self.start) / self.step).abs().round();
        if self.sweeps() && n.is_finite() {
            n as usize + 1
        } else {
            1
        }
    }

    /// Where point `i` of a sweep lies, `offset` being that of its block.
    pub(super) fn x(&self, offset: f64, i: usize) -> f64 {
        let step = self.step.abs() * (self.stop - self.start).signum();
        self.start + offset + i as f64 * step
    }

    fn sound(&self) -> bool {
        let all = [self.start, self.stop, self.step];
        all.iter().all(|v| v.is_finite()) && (!self.sweeps() || self.step != 0.0)
    }
}

/// The scans that can be read, and whether the list is whole.
pub(super) fn read(b: &[u8]) -> (Vec<Scan>, bool) {
    let mut c = Cursor::new(b, START);
    let mut scans = Vec::new();
    let mut versions = Vec::new();
    loop {
        let Some((scan, version, more)) = one(&mut c).filter(|(s, ..)| s.sound()) else {
            return (scans, false);
        };
        scans.push(scan);
        versions.push(version);
        if !more {
            break;
        }
        if scans.len() == MOST {
            return (scans, false);
        }
    }
    for (scan, version) in scans.iter_mut().zip(versions).rev() {
        let Some(name) = c.text() else { break };
        scan.name = name.trim().to_string();
        // the look of the line: colour, limits, style, with one number more since version 7
        if c.take(if version < 7 { 32 } else { 36 }).is_none() || !c.skip(b"]") {
            break;
        }
    }
    (scans, true)
}

/// A scan, the version of its class and whether another follows inside it.
fn one(c: &mut Cursor) -> Option<(Scan, u32, bool)> {
    if !c.skip(b"[") {
        return None;
    }
    match c.text()?.as_str() {
        "TScan" => {}
        "TApexScan" => {
            c.u32()?;
        }
        _ => return None,
    }
    let version = c.u32()?;
    let (_options, _trigger, _number) = (c.text()?, c.text()?, c.u32()?);
    let mut v = [0.0; 7];
    for x in &mut v {
        *x = c.f64()?;
    }
    // the ranges of the amplifier
    c.take(24)?;
    let (dwell, settle) = (c.u32()? != 0, c.u32()? != 0);
    c.take(24)?;
    let over = c.text()?;
    c.take(8)?;
    let input = c.text()?;
    let more = c.u32()? != 0;
    let scan = Scan {
        name: String::new(),
        over,
        input,
        start: v[0],
        stop: v[1],
        step: v[2],
        factors: (v[3], v[4]),
        dwell: (v[5], dwell),
        settle: (v[6], settle),
    };
    Some((scan, version, more))
}
