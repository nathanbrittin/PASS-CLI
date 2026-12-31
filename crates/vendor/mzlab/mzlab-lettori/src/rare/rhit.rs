//! `.RHIT`, the hits of a CAMECA LEAP atom probe before the reconstruction: a ROOT file (`root.rs`). The program of the instrument leaves in it the mass spectrum of the whole run, after its
//! corrections for the voltage and the flight path (`pMass`). That histogram is the spectrum here: the corrections of the single hits have no public description.

use super::broken;
use super::plain::{File, Part, Peaks, PlainReader, Points};
use super::root::{self, Cursor};
use crate::tof_frames;
use mzlab_core::error::Result;
use mzlab_core::readers::{Fiducia, FileSet, Limits, Reader, ReaderEntry, CONTRATTO};

const EXTENSIONS: [&str; 1] = [".rhit"];
const FORMAT: &str = "atom probe";

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "leap-rhit",
    contratto: CONTRATTO,
    estensioni: &EXTENSIONS,
    riconosci: recognize,
    open,
};

fn recognize(fs: &mut FileSet) -> Fiducia {
    match fs.find(EXTENSIONS[0]) {
        Some(i) if fs.testa(i, 4) == root::MAGIC => Fiducia::Si,
        _ => Fiducia::No,
    }
}

/// A histogram of ROOT (`TH1F`): its counts by bin, without those below and above the axis.
struct Histogram {
    low: f64,
    width: f64,
    counts: Vec<f32>,
    outside: f64,
}

fn histogram(b: &[u8]) -> Option<Histogram> {
    let mut all = Cursor(b).object()?;
    let mut base = all.object()?;
    // name and title, then how to draw lines, areas and markers
    for _ in 0..4 {
        base.object()?;
    }
    let cells = base.u32()?;
    let mut axis = base.object()?;
    for _ in 0..2 {
        axis.object()?;
    }
    let bins = axis.u32()?;
    let (low, high) = (axis.f64()?, axis.f64()?);
    let n = all.u32()?;
    let sound = bins > 0 && Some(cells) == bins.checked_add(2) && n == cells;
    if !sound || !(low >= 0.0 && high > low && high.is_finite()) {
        return None;
    }
    let real = |b: &[u8]| f32::from_be_bytes(b.try_into().unwrap_or_default());
    let mut counts: Vec<f32> = all
        .take(n as usize * 4)?
        .chunks_exact(4)
        .map(real)
        .collect();
    let above = counts.pop()?;
    let outside = f64::from(above) + f64::from(counts.remove(0));
    let width = (high - low) / f64::from(bins);
    Some(Histogram {
        low,
        width,
        counts,
        outside,
    })
}

fn open(mut fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    let i = fs.find(EXTENSIONS[0]).ok_or_else(|| fs.not_accepted())?;
    let m = fs.members.remove(i);
    let reader = PlainReader::open(ENTRY.id, crate::not_carried::ATOMPROBE, m, |file, name| {
        let b = root::object(file, "TH1F", "pMass", limits)?
            .ok_or_else(|| broken(FORMAT, "no mass spectrum in the file"))?;
        let h = histogram(&b).ok_or_else(|| broken(FORMAT, "the mass spectrum"))?;
        let mut p = Part::new(name.to_string(), 1, limits)?;
        p.profile = true;
        p.about.maker = "CAMECA";
        p.about.components = vec![
            ("source", "MS:1000257", "field desorption"),
            ("analyzer", "MS:1000084", "time-of-flight"),
        ];
        p.notes = vec![
            ("width of a bin, m/z", h.width.to_string()),
            (
                "ions outside the range of the spectrum",
                h.outside.to_string(),
            ),
        ];
        Ok((vec![p], Box::new(h) as Box<dyn Points>))
    })?;
    Ok(Box::new(reader))
}

impl Points for Histogram {
    fn points(&mut self, _file: &mut File, _c: usize, _k: usize) -> Result<Peaks> {
        let found = self.counts.iter().enumerate().filter(|c| *c.1 >= 1.0);
        let list = found.map(|(b, n)| (b as u32, 0, *n as i32)).collect();
        let centre = |b: u32| Some(self.low + (f64::from(b) + 0.5) * self.width);
        let bins = tof_frames::sum(&tof_frames::finished(list, centre));
        Ok(bins
            .into_iter()
            .map(|(b, y)| (centre(b).unwrap_or(0.0), y))
            .unzip())
    }
}
