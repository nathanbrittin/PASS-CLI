//! `.epos` and `.pos`, the ions of an atom probe after the reconstruction: a plain list of big-endian records, no header. A spectrum counts the ions of a stretch of the run by m/z.

use super::broken;
use super::plain::{File, Part, Peaks, PlainReader, Points};
use crate::tof_frames;
use mzlab_core::error::Result;
use mzlab_core::readers::{Fiducia, FileSet, Limits, Reader, ReaderEntry, CONTRATTO};

const EXTENSIONS: [&str; 2] = [".epos", ".pos"];
/// Bytes of a record: x, y, z, m/z; the longer one goes on with the flight time, two voltages, the place on the detector, the pulses since the last ion and the ions of the pulse.
const RECORD: [u64; 2] = [44, 16];
/// Width of a bin, the one the programs of these instruments use.
const BIN: f64 = 0.01;
/// The highest m/z of an ion: above it the bytes are something else.
const MZ_MAX: f32 = 10_000.0;
/// Spectra of a long run, and ions of a spectrum of a short one.
const SPECTRA: u64 = 100;
const IONS: u64 = 10_000;

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "atomprobe",
    contratto: CONTRATTO,
    estensioni: &EXTENSIONS,
    riconosci: recognize,
    open,
};

fn member(fs: &FileSet) -> Option<(usize, u64)> {
    let of = |(e, r): (&&str, &u64)| fs.find(e).map(|i| (i, *r));
    EXTENSIONS.iter().zip(&RECORD).find_map(of)
}

fn mz(record: &[u8]) -> f32 {
    let b = record.get(12..16).and_then(|b| b.try_into().ok());
    f32::from_be_bytes(b.unwrap_or_default())
}

fn plausible(m: f32) -> bool {
    m > 0.0 && m < MZ_MAX
}

/// No signature: the first records must have places in nanometres and masses.
fn recognize(fs: &mut FileSet) -> Fiducia {
    let Some((i, record)) = member(fs) else {
        return Fiducia::No;
    };
    let head = fs.testa(i, 32 * record as usize);
    let real = |b: &[u8]| f32::from_be_bytes(b.try_into().unwrap_or_default());
    let mut some = false;
    for r in head.chunks_exact(record as usize) {
        let place = r[..12].chunks_exact(4).map(real);
        if !place.into_iter().all(|v| v.is_finite() && v.abs() < 1e6) || !mz(r).is_finite() {
            return Fiducia::No;
        }
        some |= plausible(mz(r));
    }
    match some {
        true => Fiducia::Si,
        false => Fiducia::No,
    }
}

fn open(mut fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    let (i, record) = member(&fs).ok_or_else(|| fs.not_accepted())?;
    let m = fs.members.remove(i);
    let reader = PlainReader::open(ENTRY.id, crate::not_carried::ATOMPROBE, m, |file, name| {
        let ions = file.len / record;
        if ions == 0 {
            return Err(broken("atom probe", "no ions"));
        }
        let each = ions.div_ceil(SPECTRA).max(IONS);
        let mut p = Part::new(name.to_string(), ions.div_ceil(each) as usize, limits)?;
        p.profile = true;
        // the end of the last record was cut away
        p.declared += usize::from(file.len % record != 0);
        p.about.maker = "Atom probe";
        p.about.components = vec![
            ("source", "MS:1000257", "field desorption"),
            ("analyzer", "MS:1000084", "time-of-flight"),
        ];
        p.notes = vec![
            ("ions in each spectrum", each.to_string()),
            ("width of a bin, m/z", BIN.to_string()),
        ];
        let points = Ions { record, each, ions };
        Ok((vec![p], Box::new(points) as Box<dyn Points>))
    })?;
    Ok(Box::new(reader))
}

struct Ions {
    record: u64,
    each: u64,
    ions: u64,
}

impl Points for Ions {
    fn points(&mut self, file: &mut File, _c: usize, k: usize) -> Result<Peaks> {
        let first = k as u64 * self.each;
        let last = (first + self.each).min(self.ions);
        let mut counts: Vec<i32> = Vec::new();
        for n in first..last {
            let at = n * self.record;
            let r = file.bytes(at, self.record as usize)?;
            let m = mz(r.ok_or_else(|| broken("atom probe", "no such ion"))?);
            // an ion the reconstruction gave no mass has none
            if plausible(m) {
                let bin = (f64::from(m) / BIN) as usize;
                if bin >= counts.len() {
                    counts.resize((bin + 1).next_power_of_two(), 0);
                }
                counts[bin] += 1;
            }
        }
        let found = counts.into_iter().enumerate().filter(|c| c.1 > 0);
        let list = found.map(|(b, n)| (b as u32, 0, n)).collect();
        let centre = |b: u32| Some((f64::from(b) + 0.5) * BIN);
        let bins = tof_frames::sum(&tof_frames::finished(list, centre));
        Ok(bins
            .into_iter()
            .map(|(b, y)| (centre(b).unwrap_or(0.0), y))
            .unzip())
    }
}
