//! What the axes make of the file: m/z gives spectra, a time gives traces, nanometers along a time give the diode array; the rest is refused by its own name.

use super::head::{Axis, Head, NEW_LEN};
use super::subs::Subs;
use crate::exchange::run::{base, detector, About, Layout, One, Run, Scan};
use crate::exchange::{broken, named};
use mzlab_core::error::{Error, Result};
use mzlab_core::idxread::ReadAt;
use mzlab_core::mzml::{ChromKind, Chromatogram};
use mzlab_core::readers::{Fiducia, FileSet, Limits, Reader, ReaderEntry, CONTRATTO};
use mzlab_core::wiff::dad::DadData;

const EXTENSION: &str = ".spc";
/// The code of absorbance on the Y axis.
const ABSORBANCE: u8 = 2;
/// A trace in seconds shorter than this is the decay of an NMR spectrum, not a chromatogram.
const SHORTEST: f64 = 1.0 / 60.0;

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "grams-spc",
    contratto: CONTRATTO,
    estensioni: &[EXTENSION],
    riconosci: recognize,
    open,
};

/// The ending is also that of other programs (a cube of images, a setting of an EDX): the header decides.
fn recognize(fs: &mut FileSet) -> Fiducia {
    match fs.find(EXTENSION) {
        Some(i) if Head::read(&fs.testa(i, NEW_LEN as usize)).is_some() => Fiducia::Si,
        _ => Fiducia::No,
    }
}

fn open(mut fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    let i = fs.find(EXTENSION).ok_or_else(|| fs.not_accepted())?;
    let head = Head::read(&fs.testa(i, NEW_LEN as usize)).ok_or_else(|| fs.not_accepted())?;
    let mut file = fs.members.remove(i);
    let name = base(&file.name).to_string();
    let read = Subs::read(&mut *file.data, file.dim, &head, limits)
        .and_then(|subs| Parts::of(&head, subs, &mut *file.data, limits, &name));
    let p = read.map_err(|e| named(e, &name))?;
    Ok(Run {
        id: ENTRY.id,
        not_carried: crate::not_carried::SPC,
        file,
        samples: vec![One {
            name: None,
            scans: p.scans,
            traces: p.traces,
            dad: p.dad,
            lost: p.lost,
            about: about(&head),
        }],
        layout: Box::new(p.subs),
    }
    .boxed())
}

struct Parts {
    scans: Vec<Scan>,
    traces: Vec<Chromatogram>,
    dad: Option<DadData>,
    lost: usize,
    subs: Subs,
}

impl Parts {
    fn of(
        h: &Head,
        subs: Subs,
        data: &mut dyn ReadAt,
        limits: &Limits,
        name: &str,
    ) -> Result<Parts> {
        if subs.list.is_empty() {
            return Err(broken("no sub-file with points"));
        }
        let mut p = Parts {
            scans: Vec::new(),
            traces: Vec::new(),
            dad: None,
            lost: subs.lost,
            subs,
        };
        let rows = p.subs.list.len();
        let span = (h.last - h.first).abs();
        match (h.x, h.x.minutes(), h.z.minutes()) {
            (Axis::Mz, ..) => p.scans(h, data)?,
            (_, Some(f), _) if span * f >= SHORTEST || h.own_x() => p.traces(h, f, data)?,
            (Axis::Nanometers, _, Some(f)) if rows > 1 && !h.own_x() => {
                p.matrix(h, f, data, limits)?
            }
            _ => {
                return Err(Error::new("err.file.notMass")
                    .with("kind", h.x.name())
                    .with("name", name))
            }
        }
        Ok(p)
    }

    fn scans(&mut self, h: &Head, data: &mut dyn ReadAt) -> Result<()> {
        let list = self.subs.list.clone();
        // a file of one spectrum, or with every time at zero, says no time
        let timed = h.z.minutes().filter(|_| list.iter().any(|s| s.z != 0.0));
        for (k, s) in list.iter().enumerate() {
            let points = self.subs.points(data, 0, k)?;
            let mut scan = Scan::of(&points);
            scan.time = timed.map(|f| s.z * f);
            // only one point can have the m/z 0: more are the end of a copy that did not arrive
            let blank = points.0.iter().filter(|m| **m == 0.0).nth(1).is_some();
            scan.partial = blank || s.held < s.declared;
            if s.added > 1 {
                scan.fields
                    .push(("scans added".into(), s.added.to_string()));
            }
            self.scans.push(scan);
        }
        Ok(())
    }

    fn traces(&mut self, h: &Head, minutes: f64, data: &mut dyn ReadAt) -> Result<()> {
        let unit = if h.labels[1].is_empty() {
            unit(h.y).to_string()
        } else {
            h.labels[1].clone()
        };
        for k in 0..self.subs.list.len() {
            let s = self.subs.list[k];
            self.lost += usize::from(s.held < s.declared);
            let time = self.subs.places(data, k)?;
            self.traces.push(Chromatogram {
                index: k,
                id: format!("Trace {}", k + 1),
                kind: ChromKind::Analog,
                q1: None,
                q3: None,
                unit: unit.clone(),
                time: time.iter().map(|t| t * minutes).collect(),
                intensity: self.subs.values(data, k)?,
            });
        }
        Ok(())
    }

    /// The diode array, by time and by wavelength; a row cut by the end of the file is left out.
    fn matrix(
        &mut self,
        h: &Head,
        minutes: f64,
        data: &mut dyn ReadAt,
        limits: &Limits,
    ) -> Result<()> {
        let waves = self.subs.x.clone();
        limits.fits((waves.len() * self.subs.list.len() * 8) as u64)?;
        let mut rows = Vec::new();
        for k in 0..self.subs.list.len() {
            let s = self.subs.list[k];
            if s.held < s.declared {
                self.lost += 1;
            } else {
                rows.push((s.z * minutes, self.subs.values(data, k)?));
            }
        }
        let values = match h.y {
            ABSORBANCE => (1000.0, "mAU"),
            y => (1.0, unit(y)),
        };
        let (trace, dad) = detector(waves, rows, values).ok_or_else(|| broken("no wavelength"))?;
        self.traces.push(trace);
        self.dad = Some(dad);
        Ok(())
    }
}

/// The unit of the codes of the Y axis a detector can have.
fn unit(code: u8) -> &'static str {
    match code {
        ABSORBANCE => "AU",
        4 => "counts",
        5 => "V",
        7 => "mA",
        9 => "mV",
        _ => "",
    }
}

fn about(h: &Head) -> About {
    let mut a = About {
        acquired: h.acquired.clone(),
        model: (!h.source.is_empty()).then(|| h.source.clone()),
        sample: (!h.comment.is_empty()).then(|| h.comment.clone()),
        ..About::default()
    };
    let texts = h.texts.iter().filter(|(_, v)| !v.is_empty());
    a.fields = texts
        .map(|(k, v)| (k.to_string(), v.clone(), false))
        .collect();
    a
}
