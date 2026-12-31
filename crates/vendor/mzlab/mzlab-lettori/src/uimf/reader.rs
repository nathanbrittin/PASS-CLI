//! A `.UIMF` file as a `Reader`: each frame is one spectrum, the counts of its scans added bin by bin; the conversion writes the drift time of every point.

use super::header::UimfHeader;
use super::points;
use super::tables::{Frame, Tables};
use super::{broken, own};
use crate::bruker::sqlite_min::{Sqlite, Val};
use crate::tof_frames::{self, Point};
use mzlab_core::error::{Error, Result};
use mzlab_core::method::SrcFile;
use mzlab_core::mzml::{ChromKind, Chromatogram, Spectrum};
use mzlab_core::mzmlwrite::{Frame as Points, Header, SpectrumExtra};
use mzlab_core::readers::{
    damages_one, ChromatogramEntry, Fiducia, Field, FileSet, Format, Limits, Losses, Reader,
    ReaderEntry, Sample, ScanEntry, BRUKER_NO_CALIBRATION, CONTRATTO, SPECTRUM_DAMAGED,
};

const UNITS: &str = "number of detector counts";
/// The `id` of `ENTRY`.
const ID: &str = ENTRY.id;
const EXTENSION: &str = ".uimf";
const MAGIC: &[u8] = b"SQLite format 3\0";

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "uimf",
    contratto: CONTRATTO,
    estensioni: &[EXTENSION],
    riconosci: recognize,
    open,
};

/// A database named `.uimf`; a file of this name that is not one is a cut or damaged copy (`ONLY_HERE`).
fn recognize(fs: &mut FileSet) -> Fiducia {
    match fs.find(EXTENSION) {
        Some(i) if fs.testa(i, MAGIC.len()) == MAGIC => Fiducia::Si,
        _ => Fiducia::No,
    }
}

fn open(fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    UimfReader::open(fs, limits).map(|r| Box::new(r) as Box<dyn Reader>)
}

struct UimfReader {
    name: String,
    dim: u64,
    sha1: Option<Option<String>>,
    db: Sqlite,
    scans: (u32, [usize; 3]),
    limits: Limits,
    header: UimfHeader,
    frames: Vec<Frame>,
    index: Vec<ScanEntry>,
    samples: Vec<Sample>,
    /// Frames without a calibration, and frames on a damaged page.
    lost: usize,
    damaged: usize,
    /// The points of the frame read last: its spectrum and its drift times are asked one after the other.
    last: Option<(usize, Vec<Point>)>,
    /// The base peak of the frames read so far.
    tops: Vec<Option<f64>>,
}

fn entry(f: &Frame, zero: f64) -> ScanEntry {
    let (level, filter) = match f.kind {
        2 => (2, "TOF MS2"),
        3 => (1, "TOF MS calibration"),
        4 => (1, "TOF MS prescan"),
        _ => (1, "TOF MS"),
    };
    ScanEntry {
        id: format!("frame={} scan={} frameType={}", f.number, f.first, f.kind),
        rt: f.start - zero,
        livello: level,
        // the file does not say it
        polarita: 0,
        tic: f.tic,
        base_peak: None,
        filtro: filter.into(),
        precursore: None,
        position: None,
    }
}

impl UimfReader {
    fn open(mut fs: FileSet, limits: &Limits) -> Result<UimfReader> {
        let i = fs.find(EXTENSION).ok_or_else(|| fs.not_accepted())?;
        let m = fs.members.remove(i);
        let mut db = Sqlite::open(m.data, m.dim, None, limits).map_err(own)?;
        let t = Tables::read(&mut db, limits)?;
        if t.frames.is_empty() {
            return Err(broken(if t.lost > 0 {
                "no frame has an m/z calibration"
            } else if t.damaged > 0 {
                "no frame is whole"
            } else {
                "no scan"
            }));
        }
        // the start of an old run may be counted back from a midnight: its times are then negative
        let zero = t.frames[0].start.min(0.0);
        let stem = m.name.rsplit(['/', '\\']).next().unwrap_or(&m.name);
        Ok(UimfReader {
            samples: vec![Sample {
                id: 0,
                name: stem.to_string(),
                scansioni: t.frames.len(),
                size: None,
            }],
            header: UimfHeader::new(&t.run, t.frames.first().map(|f| &f.values)),
            index: t.frames.iter().map(|f| entry(f, zero)).collect(),
            tops: vec![None; t.frames.len()],
            name: m.name,
            dim: m.dim,
            sha1: m.sha1.map(Some),
            db,
            scans: t.scans,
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

    /// The points of frame `k` by bin and scan, with the zeros beside the peaks.
    fn points(&mut self, k: usize) -> Result<&[Point]> {
        if self.last.as_ref().is_none_or(|l| l.0 != k) {
            self.last = None;
            let (rows, law) = (self.frame(k)?.rows.clone(), self.frame(k)?.law);
            let (root, [scan, sum, values]) = self.scans;
            let (limits, mut out) = (self.limits, Vec::new());
            for r in rows {
                let read = self.db.rows_in(root, r, |_, v| {
                    let n = v.get(scan).and_then(Val::i64);
                    let n = n.and_then(|n| u32::try_from(n).ok());
                    match (n, v.get(values)) {
                        (Some(n), Some(Val::Blob(b))) => {
                            let from = out.len();
                            points::decode(b, n, &limits, &mut out)?;
                            // the row repeats the sum of its counts: other counts are of a damaged page
                            let got: f64 = out[from..].iter().map(|p: &Point| f64::from(p.2)).sum();
                            match v.get(sum).and_then(Val::f64) {
                                Some(t) if (t - got).abs() > 0.5 + 1e-6 * t.abs() => {
                                    Err(broken(format!("a scan of {got} counts, its row says {t}")))
                                }
                                _ => Ok(()),
                            }
                        }
                        // a scan with no ions
                        (Some(_), Some(Val::Null)) => Ok(()),
                        _ => Err(broken("a scan without its intensities")),
                    }
                });
                read.map_err(own)?;
            }
            self.last = Some((k, tof_frames::finished(out, |b| law.mz(b))));
        }
        Ok(self.last.as_ref().map_or(&[], |l| &l.1))
    }

    /// The bins of frame `k` with the counts of all its scans.
    fn sum(&mut self, k: usize) -> Result<Vec<(u32, f64)>> {
        let out = tof_frames::sum(self.points(k)?);
        self.tops[k] = Some(tof_frames::top(&out));
        Ok(out)
    }

    /// The points of frame `k` with their drift time; `None` when the scans of the frame are not drift times.
    fn drift(&mut self, k: usize) -> Result<Option<Points>> {
        let (law, Some(step)) = (self.frame(k)?.law, self.frame(k)?.step) else {
            return Ok(None);
        };
        let p = self.points(k)?;
        Ok(Some(tof_frames::drift(p, step, |b| law.mz(b))))
    }

    fn files(&mut self) -> Vec<SrcFile> {
        let db = &mut self.db;
        vec![SrcFile {
            name: self.name.clone(),
            sha1: self.sha1.get_or_insert_with(|| db.sha1()).clone(),
            bytes: self.dim,
        }]
    }
}

impl Reader for UimfReader {
    fn format(&self) -> Format {
        Format::Altro(ID)
    }

    fn not_carried(&self) -> &'static [(&'static str, &'static str)] {
        crate::not_carried::UIMF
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
        let law = self.frame(k)?.law;
        let p = self.sum(k)?;
        Ok(tof_frames::spectrum(k, &self.index[k], &p, |b| law.mz(b)))
    }

    /// The parameters of the frame, as the file names them.
    fn scan_header(&mut self, c: usize, k: usize) -> Result<Vec<Field>> {
        self.one(c)?;
        let field = |(n, v): &(String, String)| Field {
            name: n.clone(),
            valore: v.trim().to_string(),
            unita: None,
            cv: None,
        };
        Ok(self.frame(k)?.values.iter().map(field).collect())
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

    /// TIC and BPC of the MS frames (of every frame in a run with none), without the frames of the calibration.
    fn chromatogram(&mut self, c: usize, id: &str) -> Result<Chromatogram> {
        self.one(c)?;
        let (index, kind) = match id {
            "TIC" => (0, ChromKind::Tic),
            "BPC" => (1, ChromKind::Bpc),
            _ => return Err(Error::new("err.channel.unknown").with("id", id)),
        };
        let of_ms = |f: &Frame| (0..=1).contains(&f.kind);
        let some = self.frames.iter().any(of_ms);
        let ks: Vec<usize> = (0..self.frames.len())
            .filter(|&k| !some || of_ms(&self.frames[k]))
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

    fn scan_extra(&mut self, _c: usize, k: usize, _s: &Spectrum) -> SpectrumExtra {
        SpectrumExtra {
            // a frame that does not decode is written as its spectrum
            frame: self.drift(k).ok().flatten(),
            ..SpectrumExtra::default()
        }
    }

    // no row reads the points of the scans
    fn row_extra(&mut self, _c: usize, _k: usize, _s: &Spectrum) -> SpectrumExtra {
        SpectrumExtra::default()
    }
}
