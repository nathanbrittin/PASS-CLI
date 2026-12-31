//! A `.mbi` file as a `Reader`: each frame is one spectrum, the counts of its scans added sample by sample; the conversion writes the drift time of every point.

use super::frames::{self, Frame, Frames};
use super::header::MbiHeader;
use super::{broken, own, points};
use crate::hdf5::{File, MAGIC};
use crate::tof_frames::{self, Point};
use mzlab_core::error::{Error, Result};
use mzlab_core::method::SrcFile;
use mzlab_core::mzml::{ChromKind, Chromatogram, Spectrum};
use mzlab_core::mzmlwrite::{Header, SpectrumExtra};
use mzlab_core::readers::{
    damages_one, ChromatogramEntry, Fiducia, Field, FileSet, Format, Limits, Losses, Reader,
    ReaderEntry, Sample, ScanEntry, BRUKER_NO_CALIBRATION, CONTRATTO, SPECTRUM_DAMAGED,
};

const UNITS: &str = "number of detector counts";
const EXTENSION: &str = ".mbi";
/// The longest value shown among the parameters of a frame: the settings of the method are in the document of the run.
const SHOWN_MAX: usize = 300;

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "mbi",
    contratto: CONTRATTO,
    estensioni: &[EXTENSION],
    riconosci: recognize,
    open,
};

/// An HDF5 file named `.mbi`; a file of this name that is not one is a cut or damaged copy (`ONLY_HERE`).
fn recognize(fs: &mut FileSet) -> Fiducia {
    match fs.find(EXTENSION) {
        Some(i) if fs.testa(i, MAGIC.len()) == MAGIC => Fiducia::Si,
        _ => Fiducia::No,
    }
}

fn open(fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    MbiReader::open(fs, limits).map(|r| Box::new(r) as Box<dyn Reader>)
}

struct MbiReader {
    name: String,
    dim: u64,
    sha1: Option<Option<String>>,
    file: File,
    limits: Limits,
    header: MbiHeader,
    frames: Vec<Frame>,
    index: Vec<ScanEntry>,
    samples: Vec<Sample>,
    /// Frames without a calibration, and frames that do not read.
    lost: usize,
    damaged: usize,
    /// The points of the frame read last: its spectrum and its drift times are asked one after the other.
    last: Option<(usize, Vec<Point>)>,
    /// The base peak of the frames read so far.
    tops: Vec<Option<f64>>,
}

/// The row of a frame. In a run that alternates frames without collision energy and frames with it, the second hold the fragments of every ion.
fn entry(f: &Frame, alternates: bool) -> ScanEntry {
    let fragments = alternates && f.energy.is_some_and(|e| e.0 > 0.0);
    ScanEntry {
        id: format!("frame={} scan=1", f.number),
        rt: f.start / 60.0,
        livello: if fragments { 2 } else { 1 },
        polarita: f.polarity,
        tic: f.tic,
        base_peak: None,
        filtro: if fragments { "TOF MS2" } else { "TOF MS" }.into(),
        precursore: None,
        position: None,
    }
}

impl MbiReader {
    fn open(mut fs: FileSet, limits: &Limits) -> Result<MbiReader> {
        let i = fs.find(EXTENSION).ok_or_else(|| fs.not_accepted())?;
        let m = fs.members.remove(i);
        let mut file = File::open(m.data, m.dim, limits).map_err(own)?;
        let t = Frames::read(&mut file)?;
        let Some(first) = t.frames.first() else {
            return Err(broken(if t.lost > 0 {
                "no frame has an m/z calibration"
            } else if t.damaged > 0 {
                "no frame is whole"
            } else {
                "no scan"
            }));
        };
        let described = frames::attributes(&mut file, first.metadata, true, &|_| true)?;
        let alternates = t
            .frames
            .iter()
            .any(|f| f.energy.is_some_and(|e| e.0 == 0.0));
        let stem = m.name.rsplit(['/', '\\']).next().unwrap_or(&m.name);
        Ok(MbiReader {
            samples: vec![Sample {
                id: 0,
                name: stem.to_string(),
                scansioni: t.frames.len(),
                size: None,
            }],
            header: MbiHeader::new(&t.run, &described),
            index: t.frames.iter().map(|f| entry(f, alternates)).collect(),
            tops: vec![None; t.frames.len()],
            name: m.name,
            dim: m.dim,
            sha1: m.sha1.map(Some),
            file,
            limits: *limits,
            frames: t.frames,
            lost: t.lost,
            damaged: t.damaged,
            last: None,
        })
    }

    fn one(&self, c: usize) -> Result<()> {
        (c == 0)
            .then_some(())
            .ok_or_else(|| Error::new("error.badIndex").with("c", c))
    }

    fn frame(&self, k: usize) -> Result<&Frame> {
        self.frames
            .get(k)
            .ok_or_else(|| Error::new("error.badIndex").with("k", k))
    }

    /// The points of frame `k` by sample and scan, with the zeros beside the peaks.
    fn points(&mut self, k: usize) -> Result<&[Point]> {
        if self.last.as_ref().is_none_or(|l| l.0 != k) {
            self.last = None;
            let at = self.frame(k)?.data;
            let read = points::read(&mut self.file, at, &self.limits)?;
            let law = &self.frame(k)?.law;
            self.last = Some((k, tof_frames::finished(read, |b| law.mz(b))));
        }
        Ok(self.last.as_ref().map_or(&[], |l| &l.1))
    }

    /// The samples of frame `k` with the counts of all its scans.
    fn sum(&mut self, k: usize) -> Result<Vec<(u32, f64)>> {
        let out = tof_frames::sum(self.points(k)?);
        self.tops[k] = Some(tof_frames::top(&out));
        Ok(out)
    }

    /// The points of frame `k` with their drift time; `None` when the scans of the frame are not drift times.
    fn drift(&mut self, k: usize) -> Result<Option<mzlab_core::mzmlwrite::Frame>> {
        let Some(step) = self.frame(k)?.step else {
            return Ok(None);
        };
        self.points(k)?;
        let law = &self.frame(k)?.law;
        let points = self.last.as_ref().map_or(&[][..], |l| &l.1);
        Ok(Some(tof_frames::drift(points, step, |b| law.mz(b))))
    }

    fn files(&mut self) -> Vec<SrcFile> {
        let file = &mut self.file;
        vec![SrcFile {
            name: self.name.clone(),
            sha1: self.sha1.get_or_insert_with(|| file.sha1()).clone(),
            bytes: self.dim,
        }]
    }

    /// The energy of a frame that has one alone.
    fn energy(&self, k: usize) -> Option<f64> {
        let (lo, hi) = self.frames.get(k)?.energy?;
        (lo == hi).then_some(lo)
    }
}

impl Reader for MbiReader {
    fn format(&self) -> Format {
        Format::Altro(ENTRY.id)
    }

    fn not_carried(&self) -> &'static [(&'static str, &'static str)] {
        crate::not_carried::MBI
    }

    fn samples(&self) -> &[Sample] {
        &self.samples
    }

    fn missing(&mut self, _c: usize) -> usize {
        self.lost + self.damaged
    }

    fn losses(&mut self, c: usize) -> Result<Losses> {
        self.one(c)?;
        let n = self.frames.len();
        let cause = match self.damaged {
            0 => BRUKER_NO_CALIBRATION,
            _ => SPECTRUM_DAMAGED,
        };
        Ok(Losses::of(n + self.lost + self.damaged, n, cause))
    }

    fn index(&mut self, c: usize) -> Result<&[ScanEntry]> {
        self.one(c)?;
        Ok(&self.index)
    }

    fn scan(&mut self, c: usize, k: usize) -> Result<Spectrum> {
        self.one(c)?;
        let bins = self.sum(k)?;
        let law = &self.frame(k)?.law;
        Ok(tof_frames::spectrum(k, &self.index[k], &bins, |b| {
            law.mz(b)
        }))
    }

    /// The parameters of the frame, as the file names them.
    fn scan_header(&mut self, c: usize, k: usize) -> Result<Vec<Field>> {
        self.one(c)?;
        let at = self.frame(k)?.metadata;
        let v = frames::attributes(&mut self.file, at, true, &|_| true)?;
        let field = |(n, v): &(String, String)| Field {
            name: n.clone(),
            valore: v.trim().to_string(),
            unita: None,
            cv: None,
        };
        let shown = v.iter().filter(|x| x.1.len() <= SHOWN_MAX);
        Ok(shown.map(field).collect())
    }

    fn chromatograms(&mut self, c: usize) -> Result<Vec<ChromatogramEntry>> {
        self.one(c)?;
        let one = |(id, tipo): (&str, ChromKind)| ChromatogramEntry {
            id: id.into(),
            tipo,
            unita: UNITS.into(),
            terms: Default::default(),
        };
        Ok([("TIC", ChromKind::Tic), ("BPC", ChromKind::Bpc)]
            .map(one)
            .into())
    }

    /// TIC and BPC of the frames without fragments.
    fn chromatogram(&mut self, c: usize, id: &str) -> Result<Chromatogram> {
        self.one(c)?;
        let (index, kind) = match id {
            "TIC" => (0, ChromKind::Tic),
            "BPC" => (1, ChromKind::Bpc),
            _ => return Err(Error::new("err.channel.unknown").with("id", id)),
        };
        let ks: Vec<usize> = (0..self.index.len())
            .filter(|&k| self.index[k].livello == 1)
            .collect();
        let mut intensity = Vec::with_capacity(ks.len());
        for &k in &ks {
            if index == 1 && self.tops[k].is_none() {
                match self.sum(k) {
                    Ok(_) => {}
                    // its spectrum is counted as damaged
                    Err(e) if damages_one(&e) => self.tops[k] = Some(0.0),
                    Err(e) => return Err(e),
                }
            }
            intensity.push(match index {
                0 => self.index[k].tic,
                _ => self.tops[k].unwrap_or(0.0),
            });
        }
        Ok(Chromatogram {
            index,
            id: id.into(),
            kind,
            q1: None,
            q3: None,
            unit: UNITS.into(),
            time: ks.iter().map(|&k| self.index[k].rt).collect(),
            intensity,
        })
    }

    fn method(&mut self, c: usize) -> Result<String> {
        self.one(c)?;
        let f = self.files();
        Ok(self.header.document(f))
    }

    fn mzml_header(&mut self, c: usize) -> Result<Option<Header>> {
        self.one(c)?;
        let f = self.files();
        let stem = &self.samples[0].name;
        let cut = stem.len().saturating_sub(EXTENSION.len());
        let run = stem.get(..cut).unwrap_or(stem).to_string();
        Ok(Some(self.header.mzml(&run, f)))
    }

    fn scan_extra(&mut self, c: usize, k: usize, s: &Spectrum) -> SpectrumExtra {
        SpectrumExtra {
            // a frame that does not decode is written as its spectrum
            frame: self.drift(k).ok().flatten(),
            ..self.row_extra(c, k, s)
        }
    }

    // no row reads the points of the scans
    fn row_extra(&mut self, _c: usize, k: usize, s: &Spectrum) -> SpectrumExtra {
        SpectrumExtra {
            // the cell of a Q-TOF
            ce: self.energy(k).filter(|_| s.level > 1),
            beam: s.level > 1,
            ..SpectrumExtra::default()
        }
    }
}
