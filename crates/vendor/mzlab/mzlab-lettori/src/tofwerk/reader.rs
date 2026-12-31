//! A TofDaq `.h5` as a `Reader`: each segment of each buffer is one profile spectrum; the peaks the maker's program added up are traces.

use super::header::TofwerkHeader;
use super::run::{self, Points, Run};
use super::{broken, own};
use crate::hdf5::{File, MAGIC};
use mzlab_core::error::{Error, Result};
use mzlab_core::method::SrcFile;
use mzlab_core::mzml::{ChromKind, Chromatogram, Spectrum};
use mzlab_core::mzmlwrite::Header;
use mzlab_core::readers::{
    damages_one, ChromatogramEntry, Fiducia, Field, FileSet, Format, Limits, Reader, ReaderEntry,
    Sample, ScanEntry, CONTRATTO,
};

const UNITS: &str = "number of detector counts";
/// The areas of the peaks, as the maker's program writes them.
const AREAS: &str = "ions per extraction";
const EXTENSION: &str = ".h5";
/// The most values of the table of the areas kept in memory; a larger one is read again for each trace.
const AREAS_MAX: u64 = 16 << 20;
/// Rows of the areas read at a time.
const BLOCK: u64 = 4096;

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "tofwerk-h5",
    contratto: CONTRATTO,
    estensioni: &[EXTENSION],
    riconosci: recognize,
    open,
};

/// The lines of text TofDaq puts before the HDF5 file.
const TEXT: usize = 512;

/// An HDF5 file named `.h5`, after a text or without: a common name, `open` refuses the files of other programs.
fn recognize(fs: &mut FileSet) -> Fiducia {
    let Some(i) = fs.find(EXTENSION) else {
        return Fiducia::No;
    };
    let head = fs.testa(i, TEXT + MAGIC.len());
    match head.starts_with(&MAGIC) || head.get(TEXT..) == Some(&MAGIC[..]) {
        true => Fiducia::Si,
        false => Fiducia::No,
    }
}

fn open(fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    TofwerkReader::open(fs, limits).map(|r| Box::new(r) as Box<dyn Reader>)
}

struct TofwerkReader {
    name: String,
    dim: u64,
    sha1: Option<Option<String>>,
    file: File,
    header: TofwerkHeader,
    run: Run,
    /// The mass of every sample of a spectrum, 0 where there is none.
    mz: Vec<f64>,
    index: Vec<ScanEntry>,
    samples: Vec<Sample>,
    /// The base peak of each spectrum, once the totals are known.
    tops: Option<Vec<f64>>,
    /// The areas of all the peaks, row by row.
    areas: Option<Vec<f64>>,
}

impl TofwerkReader {
    fn open(mut fs: FileSet, limits: &Limits) -> Result<TofwerkReader> {
        let i = fs.find(EXTENSION).ok_or_else(|| fs.not_accepted())?;
        let other = fs.not_accepted();
        let m = fs.members.remove(i);
        let mut file = File::open(m.data, m.dim, limits).map_err(own)?;
        let run = run::read(&mut file)?.ok_or(other)?;
        limits.fits(run.samples.saturating_mul(8))?;
        let mz = (0..run.samples as usize)
            .map(|s| run.masses.mz(s).unwrap_or(0.0))
            .collect();
        let rows = run.measured.len() as u64 * if run.in_time { run.segments } else { 1 };
        limits.ok_entries(rows)?;
        let index = index(&run);
        if index.is_empty() && run.peaks.is_empty() {
            return Err(broken("no spectrum"));
        }
        let stem = m.name.rsplit(['/', '\\']).next().unwrap_or(&m.name);
        Ok(TofwerkReader {
            samples: vec![Sample {
                id: 0,
                name: stem.to_string(),
                scansioni: index.len(),
                size: None,
            }],
            header: TofwerkHeader::new(&run),
            name: m.name,
            dim: m.dim,
            sha1: m.sha1.map(Some),
            file,
            run,
            mz,
            index,
            tops: None,
            areas: None,
        })
    }

    fn one(&self, c: usize) -> Result<()> {
        (c == 0)
            .then_some(())
            .ok_or_else(|| Error::new("error.badIndex").with("c", c))
    }

    /// The samples of spectrum `k`, as the file has them.
    fn values(&mut self, k: usize) -> Result<Vec<f64>> {
        if k >= self.index.len() {
            return Err(Error::new("error.badIndex").with("k", k));
        }
        let n = self.run.samples;
        let (first, rows) = self.run.rows(k);
        let ds = match &mut self.run.points {
            Points::Sum(d) => return run::floats(&mut self.file, d, 0, n),
            Points::Rows(d) => d,
            Points::None => return Err(Error::new("error.badIndex").with("k", k)),
        };
        let mut out = run::floats(&mut self.file, ds, first * n, n)?;
        for r in first + 1..first + rows {
            let more = run::floats(&mut self.file, ds, r * n, n)?;
            out.iter_mut().zip(more).for_each(|(a, b)| *a += b);
        }
        Ok(out)
    }

    /// Reads every spectrum once for its total and its base peak: the file has neither.
    fn totals(&mut self) -> Result<&[f64]> {
        if self.tops.is_none() {
            let mut tops = Vec::with_capacity(self.index.len());
            for k in 0..self.index.len() {
                let y = match self.values(k) {
                    Ok(y) => y,
                    // the spectrum itself says that it is damaged
                    Err(e) if damages_one(&e) => Vec::new(),
                    Err(e) => return Err(e),
                };
                let of_ions = || y.iter().zip(&self.mz).filter(|p| *p.1 > 0.0).map(|p| *p.0);
                self.index[k].tic = of_ions().sum();
                tops.push(of_ions().fold(0.0, f64::max));
            }
            self.tops = Some(tops);
        }
        Ok(self.tops.as_deref().unwrap_or_default())
    }

    /// The time and the area of peak `p` in every segment that was measured.
    fn trace(&mut self, p: usize) -> Result<(Vec<f64>, Vec<f64>)> {
        let Some(d) = &mut self.run.areas else {
            return Err(broken("no PeakData"));
        };
        let (n, all) = (d.dims[3], d.len);
        if self.areas.is_none() && all <= AREAS_MAX {
            self.areas = Some(run::floats(&mut self.file, d, 0, all)?);
        }
        let column: Vec<f64> = match &self.areas {
            Some(a) => a.iter().skip(p).step_by(n as usize).copied().collect(),
            None => {
                let mut out = Vec::new();
                for first in (0..all / n).step_by(BLOCK as usize) {
                    let rows = BLOCK.min(all / n - first);
                    let b = run::floats(&mut self.file, d, first * n, rows * n)?;
                    out.extend(b.iter().skip(p).step_by(n as usize));
                }
                out
            }
        };
        let run = &self.run;
        let (mut time, mut area) = (Vec::new(), Vec::new());
        for k in 0..run.measured_rows() {
            let (first, rows) = run.rows(k);
            if let Some(a) = column.get(first as usize..(first + rows) as usize) {
                time.push(run.minutes(k));
                area.push(a.iter().sum());
            }
        }
        Ok((time, area))
    }

    fn files(&mut self) -> Vec<SrcFile> {
        let file = &mut self.file;
        vec![SrcFile {
            name: self.name.clone(),
            sha1: self.sha1.get_or_insert_with(|| file.sha1()).clone(),
            bytes: self.dim,
        }]
    }
}

/// The names of the traces of the peaks: the label and the mass; the same pair twice takes its place in the table too.
fn names(run: &Run) -> Vec<String> {
    let mut out: Vec<String> = Vec::with_capacity(run.peaks.len());
    for (i, p) in run.peaks.iter().enumerate() {
        let name = format!("peak {} m/z {:.4}", p.label, p.mass).replace("  ", " ");
        let taken = out.contains(&name);
        out.push(if taken {
            format!("{name} #{}", i + 1)
        } else {
            name
        });
    }
    out
}

fn index(run: &Run) -> Vec<ScanEntry> {
    let polarity = match run::word(&run.root, "IonMode") {
        Some(m) if m.eq_ignore_ascii_case("positive") => 1,
        Some(m) if m.eq_ignore_ascii_case("negative") => -1,
        _ => 0,
    };
    let entry = |k: usize, rt: f64| ScanEntry {
        id: format!("scan={}", k + 1),
        rt,
        livello: 1,
        polarita: polarity,
        tic: 0.0,
        base_peak: None,
        filtro: "TOF MS".into(),
        precursore: None,
        position: None,
    };
    match run.points {
        Points::Rows(_) => (0..run.measured_rows())
            .map(|k| entry(k, run.minutes(k)))
            .collect(),
        Points::Sum(_) => vec![entry(0, 0.0)],
        Points::None => Vec::new(),
    }
}

impl Reader for TofwerkReader {
    fn format(&self) -> Format {
        Format::Altro(ENTRY.id)
    }

    fn not_carried(&self) -> &'static [(&'static str, &'static str)] {
        crate::not_carried::TOFWERK
    }

    fn samples(&self) -> &[Sample] {
        &self.samples
    }

    fn index(&mut self, c: usize) -> Result<&[ScanEntry]> {
        self.one(c)?;
        self.totals()?;
        Ok(&self.index)
    }

    fn index_without_tic(&mut self, c: usize) -> Result<&[ScanEntry]> {
        self.one(c)?;
        Ok(&self.index)
    }

    /// The samples with their masses. Of a stretch of zeros only the first and the last stay.
    fn scan(&mut self, c: usize, k: usize) -> Result<Spectrum> {
        self.one(c)?;
        let y = self.values(k)?;
        let zero = |i: usize| y.get(i).is_none_or(|&v| v == 0.0);
        let kept =
            |i: &usize| self.mz[*i] > 0.0 && !(zero(*i) && zero(i.wrapping_sub(1)) && zero(i + 1));
        let at: Vec<usize> = (0..y.len()).filter(kept).collect();
        let e = &self.index[k];
        // only a sum of many spectra is kept in double precision
        let wide = at.iter().any(|&i| f64::from(y[i] as f32) != y[i]);
        Ok(Spectrum {
            index: k,
            id: e.id.clone(),
            level: e.livello,
            rt: e.rt,
            polarity: e.polarita,
            profile: true,
            filter: e.filtro.clone(),
            precursor: None,
            mz: at.iter().map(|&i| self.mz[i]).collect(),
            intensity: at.iter().map(|&i| y[i] as f32).collect(),
            wide: wide.then(|| at.iter().map(|&i| y[i]).collect()),
        })
    }

    /// Where the spectrum is in the run.
    fn scan_header(&mut self, c: usize, k: usize) -> Result<Vec<Field>> {
        self.one(c)?;
        if k >= self.index.len() {
            return Err(Error::new("error.badIndex").with("k", k));
        }
        let field = |(name, value): (&str, u64)| Field {
            name: name.into(),
            valore: value.to_string(),
            unita: None,
            cv: None,
        };
        let run = &self.run;
        let Points::Rows(_) = run.points else {
            return Ok(vec![Field {
                name: "sum of the run".into(),
                valore: "SumSpectrum".into(),
                unita: None,
                cv: None,
            }]);
        };
        let (row, _) = run.rows(k);
        let buffer = row / run.segments;
        let mut out = vec![
            ("write", buffer / run.buffers + 1),
            ("buffer", buffer % run.buffers + 1),
        ];
        if run.in_time && run.segments > 1 {
            out.push(("segment", row % run.segments + 1));
        }
        Ok(out.into_iter().map(field).collect())
    }

    fn chromatograms(&mut self, c: usize) -> Result<Vec<ChromatogramEntry>> {
        self.one(c)?;
        let one = |id: String, tipo: ChromKind, unit: &str| ChromatogramEntry {
            id,
            tipo,
            unita: unit.into(),
            terms: Default::default(),
        };
        let mut out = Vec::new();
        if matches!(self.run.points, Points::Rows(_)) {
            out.push(one("TIC".into(), ChromKind::Tic, UNITS));
            out.push(one("BPC".into(), ChromKind::Bpc, UNITS));
        }
        let peaks = names(&self.run).into_iter();
        out.extend(peaks.map(|n| one(n, ChromKind::Analog, AREAS)));
        Ok(out)
    }

    fn chromatogram(&mut self, c: usize, id: &str) -> Result<Chromatogram> {
        let list = self.chromatograms(c)?;
        let place = list.iter().position(|e| e.id == id);
        let index = place.ok_or_else(|| Error::new("err.channel.unknown").with("id", id))?;
        let e = &list[index];
        let (time, intensity) = match e.tipo {
            ChromKind::Analog => {
                let before = list.len() - self.run.peaks.len();
                self.trace(index - before)?
            }
            kind => {
                let y = match kind {
                    ChromKind::Tic => self.index(c)?.iter().map(|e| e.tic).collect(),
                    _ => self.totals()?.to_vec(),
                };
                (self.index.iter().map(|e| e.rt).collect(), y)
            }
        };
        Ok(Chromatogram {
            index,
            id: id.into(),
            kind: e.tipo,
            q1: None,
            q3: None,
            unit: e.unita.clone(),
            time,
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
}
