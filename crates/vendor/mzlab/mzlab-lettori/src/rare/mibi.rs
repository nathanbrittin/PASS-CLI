//! `.bin` of the MIBIscope (IonPath): `ADQ V2`, the size of the image, a JSON text with the settings of the run, the place of each pixel, then the pulses of the detector, pixel by pixel.
//! A spectrum counts the pulses of one row of the image.

use super::plain::{File, Part, Peaks, PlainReader, Points};
use super::{broken, flatten};
use crate::tof_frames;
use mzlab_core::error::Result;
use mzlab_core::json::{self, Value};
use mzlab_core::method_wiff::timestamp;
use mzlab_core::readers::{Fiducia, FileSet, Limits, Reader, ReaderEntry, CONTRATTO};

const FORMAT: &str = "MIBIscope";
const EXTENSIONS: [&str; 1] = [".bin"];
const MAGIC: &[u8] = b"ADQ V2";
const HEAD: usize = 18;
/// The bins of a flight time fit two bytes.
const BINS: usize = 1 << 16;

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "mibi",
    contratto: CONTRATTO,
    estensioni: &EXTENSIONS,
    riconosci: recognize,
    open,
};

fn recognize(fs: &mut FileSet) -> Fiducia {
    match fs.find(EXTENSIONS[0]) {
        Some(i) if fs.testa(i, MAGIC.len()) == MAGIC => Fiducia::Si,
        _ => Fiducia::No,
    }
}

/// The largest text of settings.
const TEXT_MAX: usize = 1 << 16;
fn number(v: &Value, path: &str) -> Option<f64> {
    path.split('.').try_fold(v, |v, k| v.get(k))?.f64()
}

fn open(mut fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    let i = fs.find(EXTENSIONS[0]).ok_or_else(|| fs.not_accepted())?;
    let m = fs.members.remove(i);
    let reader = PlainReader::open(ENTRY.id, crate::not_carried::MIBI, m, |file, name| {
        let (part, points) = find(file, name, limits)?;
        Ok((vec![part], Box::new(points) as Box<dyn Points>))
    })?;
    Ok(Box::new(reader))
}

fn find(file: &mut File, name: &str, limits: &Limits) -> Result<(Part, Rows)> {
    let cut = || broken(FORMAT, "cut before the settings");
    let head = file.bytes(0, HEAD)?.ok_or_else(cut)?;
    let word = |k: usize| u16::from_le_bytes([head[6 + 2 * k], head[7 + 2 * k]]) as usize;
    let (rows, columns, triggers, frames, long) = (word(0), word(1), word(2), word(3), word(5));
    let text = file.bytes(HEAD as u64, long.min(TEXT_MAX))?;
    let text = text.ok_or_else(cut)?;
    // the text ends with a zero
    let end = text.iter().position(|&b| b == 0).unwrap_or(text.len());
    let run = json::parse(&text[..end]).map_err(|_| broken(FORMAT, "settings"))?;
    let of = |k: &str| number(&run, &format!("fov.fullTiming.massCalibration.{k}"));
    let (gain, offset) = of("massGain").zip(of("massOffset")).unwrap_or_default();
    if gain == 0.0 || rows * columns * frames == 0 {
        return Err(broken(FORMAT, "no mass calibration or no pixels"));
    }
    let pixels = rows * columns * frames;
    limits.fits(8 * pixels as u64)?;
    let table = file.bytes((HEAD + long) as u64, 8 * pixels)?;
    let table = table.ok_or_else(|| broken(FORMAT, "cut before the pixels"))?;
    let places = table.chunks_exact(8);
    let place = |b: &[u8]| u64::from_le_bytes(b.try_into().unwrap_or_default());
    let mut starts: Vec<u64> = places.step_by(columns).map(place).collect();
    starts.push(file.len);
    // the rows that start before the end of the file
    let there = starts[..rows * frames]
        .iter()
        .take_while(|s| **s < file.len);
    let n = there.count();
    let mut p = Part::new(name.to_string(), n, limits)?;
    p.declared = rows * frames;
    p.profile = true;
    let dwell = number(&run, "fov.dwellTimeMillis").filter(|d| *d > 0.0);
    if let Some(d) = dwell {
        p.times(|k| (k * columns) as f64 * d / 60_000.0);
    }
    p.pixels = (0..n).map(|k| (1, (k % rows) as u32 + 1)).collect();
    p.about.maker = "IonPath";
    p.about.model = FORMAT.into();
    p.about.components = vec![
        ("source", "MS:1000402", "secondary ionization"),
        ("analyzer", "MS:1000084", "time-of-flight"),
    ];
    let start = number(&run, "fov.acquisitionStart").filter(|t| *t > 0.0);
    p.about.acquired = start.map(|ms| timestamp((ms / 1000.0) as i64) + "Z");
    flatten(&run, "mibi", "", &mut p.about.fields);
    let step = of("timeResolutionNanoS").filter(|s| *s > 0.0);
    let law = Law {
        gain,
        offset,
        step: step.unwrap_or(0.5) / 1000.0,
    };
    let rows = Rows {
        starts,
        pulses: columns * triggers,
        law,
    };
    Ok((p, rows))
}

/// The flight time in microseconds is `gain · √(m/z) + offset`; `step` is a bin.
struct Law {
    gain: f64,
    offset: f64,
    step: f64,
}

struct Rows {
    /// Where each row starts, and the end of the file.
    starts: Vec<u64>,
    /// Extractions of a row.
    pulses: usize,
    law: Law,
}

impl Points for Rows {
    fn points(&mut self, file: &mut File, _c: usize, k: usize) -> Result<Peaks> {
        let cut = || broken(FORMAT, "a row that is not whole");
        let (from, to) = (self.starts[k], self.starts[k + 1].min(file.len));
        let len = to.checked_sub(from).ok_or_else(cut)?;
        let b = file.bytes(from, len as usize)?.ok_or_else(cut)?;
        let mut counts = vec![0i32; BINS];
        let mut at = 0;
        for _ in 0..self.pulses {
            // number of the extraction, a time, how many pulses; each pulse: bin, width, height
            let head = b.get(at..at + 8).ok_or_else(cut)?;
            let n = u16::from_le_bytes([head[6], head[7]]) as usize;
            at += 8;
            for p in b.get(at..at + 5 * n).ok_or_else(cut)?.chunks_exact(5) {
                counts[u16::from_le_bytes([p[0], p[1]]) as usize] += 1;
            }
            at += 5 * n;
        }
        let law = &self.law;
        let mz = |bin: u32| {
            let root = (f64::from(bin) * law.step - law.offset) / law.gain;
            (root > 0.0).then_some(root * root)
        };
        let found = counts.into_iter().enumerate().filter(|c| c.1 > 0);
        let list = found.map(|(b, n)| (b as u32, 0, n)).collect();
        let bins = tof_frames::sum(&tof_frames::finished(list, mz));
        Ok(bins
            .into_iter()
            .map(|(b, y)| (mz(b).unwrap_or(0.0), y))
            .unzip())
    }
}
