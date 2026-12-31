//! An IONTOF file as a `Reader`: one profile spectrum for each scan over the surface, or the total alone where the file has only that.

use super::header::IontofHeader;
use super::run::{Decoded, Run};
use super::tree::{Tree, MAGIC};
use super::{broken, find};
use crate::tof_frames;
use mzlab_core::error::{Error, Result};
use mzlab_core::method::SrcFile;
use mzlab_core::mzml::{ChromKind, Chromatogram, Spectrum};
use mzlab_core::mzmlwrite::{Header, Precursore, SpectrumExtra};
use mzlab_core::readers::{
    damages_one, ChromatogramEntry, Fiducia, Field, FileSet, Format, Limits, Reader, ReaderEntry,
    Sample, ScanEntry, CONTRATTO,
};

const UNITS: &str = "number of detector counts";
const EXTENSIONS: [&str; 4] = [".itm", ".ita", ".itmx", ".itax"];

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "iontof",
    contratto: CONTRATTO,
    estensioni: &EXTENSIONS,
    riconosci: recognize,
    open,
};

fn member(fs: &FileSet) -> Option<usize> {
    EXTENSIONS.iter().find_map(|e| fs.find(e))
}

fn recognize(fs: &mut FileSet) -> Fiducia {
    match member(fs) {
        Some(i) if fs.testa(i, MAGIC.len()) == MAGIC => Fiducia::Si,
        _ => Fiducia::No,
    }
}

fn open(fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    IontofReader::open(fs, limits).map(|r| Box::new(r) as Box<dyn Reader>)
}

/// The spectra of one analyser.
struct Part {
    header: IontofHeader,
    run: Run,
    index: Vec<ScanEntry>,
    /// The base peak of each spectrum, once the totals are known.
    tops: Option<Vec<f64>>,
}

struct IontofReader {
    name: String,
    dim: u64,
    sha1: Option<Option<String>>,
    tree: Tree,
    parts: Vec<Part>,
    samples: Vec<Sample>,
}

impl IontofReader {
    fn open(mut fs: FileSet, limits: &Limits) -> Result<IontofReader> {
        let i = member(&fs).ok_or_else(|| fs.not_accepted())?;
        let m = fs.members.remove(i);
        let mut tree = Tree::new(m.data, m.dim, limits);
        let stem = m.name.rsplit(['/', '\\']).next().unwrap_or(&m.name);
        let mut parts = Vec::new();
        for run in find::read(&mut tree, limits)? {
            limits.ok_entries(run.spectra as u64)?;
            if run.spectra > 0 {
                parts.push(Part {
                    header: IontofHeader::new(&run, ENTRY.id),
                    index: index(&run),
                    run,
                    tops: None,
                });
            }
        }
        if parts.is_empty() {
            // the analysis of an Orbitrap run, or a file of settings: the raw run beside it has the spectra
            return Err(Error::new("err.file.iontofNoSpectra").with("name", stem));
        }
        let many = parts.len() > 1;
        let sample = |(i, p): (usize, &Part)| Sample {
            id: i as u32,
            name: match many {
                true if p.run.orbitrap => format!("{stem} Orbitrap"),
                true => format!("{stem} TOF"),
                false => stem.to_string(),
            },
            scansioni: p.index.len(),
            size: None,
        };
        Ok(IontofReader {
            samples: parts.iter().enumerate().map(sample).collect(),
            parts,
            name: m.name,
            dim: m.dim,
            sha1: m.sha1.map(Some),
            tree,
        })
    }

    fn part(&mut self, c: usize) -> Result<(&mut Part, &mut Tree)> {
        let part = self.parts.get_mut(c);
        part.map(|p| (p, &mut self.tree))
            .ok_or_else(|| Error::new("error.badIndex").with("c", c))
    }

    fn files(&mut self) -> Vec<SrcFile> {
        let tree = &mut self.tree;
        vec![SrcFile {
            name: self.name.clone(),
            sha1: self.sha1.get_or_insert_with(|| tree.sha1()).clone(),
            bytes: self.dim,
        }]
    }
}

impl Part {
    fn row(&self, k: usize) -> Result<&ScanEntry> {
        self.index
            .get(k)
            .ok_or_else(|| Error::new("error.badIndex").with("k", k))
    }

    /// Reads every spectrum once for its total and its base peak: no version of the file has both.
    fn totals(&mut self, tree: &mut Tree) -> Result<&[f64]> {
        if self.tops.is_none() {
            let mut tops = Vec::with_capacity(self.index.len());
            for k in 0..self.index.len() {
                let y: Vec<f64> = match self.run.decode(tree, k) {
                    Ok(Decoded::Bins(p)) => p.iter().map(|p| f64::from(p.2)).collect(),
                    Ok(Decoded::Lines(_, y)) => y,
                    // the spectrum itself says that it is damaged
                    Err(e) if damages_one(&e) => Vec::new(),
                    Err(e) => return Err(e),
                };
                self.index[k].tic = y.iter().sum();
                tops.push(y.iter().copied().fold(0.0, f64::max));
            }
            self.tops = Some(tops);
        }
        Ok(self.tops.as_deref().unwrap_or_default())
    }
}

fn index(run: &Run) -> Vec<ScanEntry> {
    (0..run.spectra)
        .map(|k| ScanEntry {
            id: format!("scan={}", k + 1),
            rt: run.times.get(k).copied().unwrap_or(0.0),
            livello: run.level,
            polarita: run.polarity,
            tic: 0.0,
            base_peak: None,
            filtro: if run.orbitrap { "FTMS" } else { "TOF MS" }.into(),
            precursore: run.chosen.map(|c| c.mz),
            position: None,
        })
        .collect()
}

impl Reader for IontofReader {
    fn format(&self) -> Format {
        Format::Altro(ENTRY.id)
    }

    fn not_carried(&self) -> &'static [(&'static str, &'static str)] {
        crate::not_carried::IONTOF
    }

    fn samples(&self) -> &[Sample] {
        &self.samples
    }

    fn index(&mut self, c: usize) -> Result<&[ScanEntry]> {
        let (p, tree) = self.part(c)?;
        p.totals(tree)?;
        Ok(&p.index)
    }

    fn index_without_tic(&mut self, c: usize) -> Result<&[ScanEntry]> {
        Ok(&self.part(c)?.0.index)
    }

    /// The counts with their masses, and a zero at the sides of each group of bins.
    fn scan(&mut self, c: usize, k: usize) -> Result<Spectrum> {
        let (p, tree) = self.part(c)?;
        let e = p.row(k)?;
        match p.run.decode(tree, k)? {
            Decoded::Bins(points) => {
                let law = p.run.law(k).ok_or_else(|| broken("no MassScale"))?;
                let mz = |bin| law.mz(bin);
                let bins = tof_frames::sum(&tof_frames::finished(points, mz));
                Ok(tof_frames::spectrum(k, e, &bins, mz))
            }
            Decoded::Lines(mz, y) => Ok(Spectrum {
                index: k,
                id: e.id.clone(),
                level: e.livello,
                rt: e.rt,
                polarity: e.polarita,
                profile: true,
                filter: e.filtro.clone(),
                precursor: e.precursore,
                mz,
                intensity: y.iter().map(|&v| v as f32).collect(),
                wide: Some(y),
            }),
        }
    }

    /// The pixel, and the choice this program makes on the flight times, so that it can be seen.
    fn scan_header(&mut self, c: usize, k: usize) -> Result<Vec<Field>> {
        let p = self.part(c)?.0;
        p.row(k)?;
        let field = |name: &str, valore: String, unit: Option<&str>| Field {
            name: name.into(),
            valore,
            unita: unit.map(str::to_string),
            cv: None,
        };
        let mut out = Vec::new();
        if let Some((x, y)) = p.run.pixels.get(k) {
            out.push(field("position x", (x + 1).to_string(), None));
            out.push(field("position y", (y + 1).to_string(), None));
        }
        if let Some((a, b)) = p.run.shift() {
            let name = "flight time correction, first to last column";
            out.push(field(name, format!("{a:+} to {b:+}"), Some("channels")));
        }
        Ok(out)
    }

    fn chromatograms(&mut self, c: usize) -> Result<Vec<ChromatogramEntry>> {
        if self.part(c)?.0.run.times.is_empty() {
            return Ok(Vec::new());
        }
        let one = |id: &str, tipo: ChromKind| ChromatogramEntry {
            id: id.into(),
            tipo,
            unita: UNITS.into(),
            terms: Default::default(),
        };
        Ok(vec![one("TIC", ChromKind::Tic), one("BPC", ChromKind::Bpc)])
    }

    fn chromatogram(&mut self, c: usize, id: &str) -> Result<Chromatogram> {
        let list = self.chromatograms(c)?;
        let place = list.iter().position(|e| e.id == id);
        let index = place.ok_or_else(|| Error::new("err.channel.unknown").with("id", id))?;
        let (p, tree) = self.part(c)?;
        let tops = p.totals(tree)?.to_vec();
        Ok(Chromatogram {
            index,
            id: id.into(),
            kind: list[index].tipo,
            q1: None,
            q3: None,
            unit: list[index].unita.clone(),
            time: p.index.iter().map(|e| e.rt).collect(),
            intensity: match list[index].tipo {
                ChromKind::Tic => p.index.iter().map(|e| e.tic).collect(),
                _ => tops,
            },
        })
    }

    fn method(&mut self, c: usize) -> Result<String> {
        let f = self.files();
        Ok(self.part(c)?.0.header.document(f))
    }

    fn mzml_header(&mut self, c: usize) -> Result<Option<Header>> {
        let f = self.files();
        let file = self.name.rsplit(['/', '\\']).next().unwrap_or(&self.name);
        let run = file.rsplit_once('.').map_or(file, |s| s.0).to_string();
        Ok(Some(self.part(c)?.0.header.mzml(&run, f)))
    }

    fn scan_extra(&mut self, c: usize, k: usize, _s: &Spectrum) -> SpectrumExtra {
        let Ok((p, _)) = self.part(c) else {
            return SpectrumExtra::default();
        };
        let ion = p.run.chosen.map(|c| Precursore {
            selected_mz: Some(c.mz),
            iso_target: Some(c.mz),
            iso_lower: c.width.map(|w| w / 2.0),
            iso_upper: c.width.map(|w| w / 2.0),
            activation: vec![(
                "MS:1000422".into(),
                "beam-type collision-induced dissociation".into(),
            )],
            energy: c.energy.map(|e| ("MS:1000045".into(), e)),
            ..Precursore::default()
        });
        let place = p.run.pixels.get(k).map(|(x, y)| {
            [
                ("IMS:1000050 position x".to_string(), (x + 1).to_string()),
                ("IMS:1000051 position y".to_string(), (y + 1).to_string()),
            ]
        });
        SpectrumExtra {
            precursors: ion.into_iter().collect(),
            untimed: p.run.times.is_empty(),
            params: place.into_iter().flatten().collect(),
            ..SpectrumExtra::default()
        }
    }
}
