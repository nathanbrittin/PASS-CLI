//! An ANDI-MS file (ASTM E2077, netCDF-3, `.cdf`) as a `Lettore`: the scans of `scan_index`/`point_count` over `mass_values` and `intensity_values`, the TIC of `total_intensity`, the header
//! of the file as `method/1`. A file with `ordinate_values` and no `mass_values` is ANDI-Chromatography (ASTM E1947): one sample without scans and one analog chromatogram (`chromato.rs`).
//! Written from the two ASTM specifications and the netCDF documentation, checked against files exported by ChemStation and MassHunter.

use super::chromato;
use super::header::AndiHeader;
use super::netcdf::{broken, scale, Cdf};
use mzlab_core::error::{Error, Result};
use mzlab_core::idxread::ReadAt;
use mzlab_core::method::sha1_hex;
use mzlab_core::mzml::{ChromKind, Chromatogram, Spectrum};
use mzlab_core::mzmlwrite::{Header, SpectrumExtra};
use mzlab_core::readers::{
    losses_if_cut, ChromatogramEntry, Field, Format, Limits, Losses, Position, Reader, ReaderEntry,
    Sample, ScanEntry, CONTRATTO,
};

mod bpc;
pub(super) mod counts;
mod open;
use counts::{agrees_with_tic, column, is_fill, plausible};
use open::{open, recognize};

const UNITS: &str = "Arbitrary Intensity Units";

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "andi-ms",
    contratto: CONTRATTO,
    estensioni: &[".cdf", ".nc"],
    riconosci: recognize,
    open,
};

impl AndiReader {
    /// The traits the whole file has (SIM, profile) and its polarity.
    fn stretches(&mut self) -> i8 {
        self.sim = [
            self.cdf.text("test_scan_function"),
            self.cdf.text("experiment_type"),
        ]
        .iter()
        .flatten()
        .any(|t| t.to_ascii_lowercase().contains("selected ion") || t.contains("SIM"));
        self.profilo = self
            .cdf
            .text("experiment_type")
            .is_some_and(|t| t.to_ascii_lowercase().contains("continuum"));

        match self
            .cdf
            .text("test_ionization_polarity")
            .map(str::to_ascii_lowercase)
        {
            Some(p) if p.contains("pos") => 1,
            Some(p) if p.contains("neg") => -1,
            _ => 0,
        }
    }

    /// Electron ionisation, by the header. Some LC exporters leave the default of the template there: a liquid separation says it is not.
    fn electron(&self) -> bool {
        let has = |name: &str, word: &str| {
            self.cdf
                .text(name)
                .is_some_and(|t| t.to_ascii_lowercase().contains(word))
        };
        let liquid = has("test_separation_type", "liquid") && !has("test_separation_type", "gas");
        has("test_ionization_mode", "electron i") && !liquid
    }

    fn scans(&mut self) -> Result<usize> {
        let all_of_them = self.points_per_scan()?;
        // a copy cut short loses the points of the last scans: the index stops before the first scan not whole in the file, and `missing` counts the rest
        let mut n = (0..self.inizi.len())
            .find(|&k| !self.whole(k))
            .unwrap_or(self.inizi.len());
        if self.cdf.unfinished {
            n = self.written(n)?;
        }
        self.cut = all_of_them - n;
        let col = |l: &mut Self, name: &str| column(&l.cdf, &mut l.data, &l.limits, name);
        let moment = col(self, "scan_acquisition_time")?;
        let tot = col(self, "total_intensity")?;
        let (lo, hi) = (col(self, "mass_range_min")?, col(self, "mass_range_max")?);
        let pol = self.stretches();
        let filter = match (self.electron(), self.sim) {
            (true, false) => "EI Scan",
            (true, true) => "EI SIM",
            (false, true) => "SIM",
            (false, false) => "",
        };
        // a fill is no value: NaN in `column`
        let at = |c: &Option<Vec<f64>>, k: usize| {
            c.as_ref()
                .and_then(|c| c.get(k).copied())
                .filter(|x| !x.is_nan())
        };
        let mut times = Vec::with_capacity(n);
        for k in 0..n {
            times.push(match at(&moment, k) {
                Some(t) => Some(t),
                None => self.point_time(k)?,
            });
        }
        // a spectral library has no times at all (its variable is all fill, or it says it is one); a time that only some scans lack is damage,
        // and so is a chromatography run without them
        let untimed_by_design = moment.is_some()
            || self
                .cdf
                .text("experiment_type")
                .is_some_and(|t| t.to_ascii_lowercase().contains("library"));
        self.timed = n == 0 || !untimed_by_design || times.iter().any(Option::is_some);
        if self.timed && times.iter().any(Option::is_none) {
            return Err(broken("a scan has no acquisition time"));
        }
        for (k, t) in times.into_iter().enumerate() {
            let v = |c: &Option<Vec<f64>>| at(c, k);
            let rt = t.unwrap_or(0.0);
            self.windows.push(v(&lo).zip(v(&hi)));
            self.indice.push(ScanEntry {
                id: format!("scan={}", k + 1),
                rt: rt / 60.0,
                livello: 1,
                polarita: pol,
                tic: v(&tot).unwrap_or(f64::NAN),
                base_peak: None,
                filtro: filter.into(),
                precursore: None,
                position: Some(Position {
                    membro: 0,
                    offset: self.inizi[k],
                    length: u32::try_from(self.counts[k]).unwrap_or(u32::MAX),
                }),
            });
        }
        self.known_tic = self.indice.iter().all(|e| !e.tic.is_nan());
        Ok(n)
    }

    /// The m/z and intensities of scan `k` lie whole in the file.
    fn whole(&self, k: usize) -> bool {
        let (da, n) = (self.inizi[k], self.counts[k]);
        ["mass_values", "intensity_values"]
            .iter()
            .all(|name| self.cdf.find(name).is_none_or(|v| self.cdf.whole(v, da, n)))
    }

    /// The scans, of the first `n`, whose points were written: an export stopped half way leaves fills from there to the end.
    fn written(&mut self, n: usize) -> Result<usize> {
        let (mut a, mut b) = (0, n);
        while a < b {
            let k = a + (b - a) / 2;
            let (at, len) = (self.inizi[k], self.counts[k]);
            let last = match self.cdf.find("mass_values").filter(|_| len > 0) {
                Some(v) => {
                    let x = self
                        .cdf
                        .read(&mut self.data, &self.limits, v, at + len - 1, 1)?;
                    !x.first().is_some_and(|&x| is_fill(v, x))
                }
                None => true,
            };
            if last {
                a = k + 1;
            } else {
                b = k;
            }
        }
        Ok(a)
    }

    /// The time (seconds) of the first point of scan `k` from `time_values`, when the file has no `scan_acquisition_time`.
    fn point_time(&mut self, k: usize) -> Result<Option<f64>> {
        let Some(v) = self.cdf.find("time_values") else {
            return Ok(None);
        };
        if self.inizi[k] >= self.cdf.elements(v) {
            return Ok(None);
        }
        let mut x = self
            .cdf
            .read(&mut self.data, &self.limits, v, self.inizi[k], 1)?;
        x.retain(|&t| !is_fill(v, t));
        scale(&mut x, v);
        Ok(x.first().copied())
    }

    fn one(&self, c: usize) -> Result<()> {
        (c == 0)
            .then_some(())
            .ok_or_else(|| Error::new("error.badIndex").with("c", c))
    }

    /// The points of scan `k` as `(m/z, intensity, whether the intensity type is wider than f32)`, sorted by m/z (stable: points with the same m/z keep the file's order).
    fn points_of(&mut self, k: usize) -> Result<(Vec<f64>, Vec<f64>, bool)> {
        let (da, n) = (
            *self.inizi.get(k).ok_or_else(|| bad_index(k))?,
            self.counts[k],
        );
        let (m, y) = (
            self.cdf.find("mass_values"),
            self.cdf.find("intensity_values"),
        );
        let (Some(m), Some(y)) = (m, y) else {
            return Err(broken("no intensity_values"));
        };
        let (mut mz, mut it) =
            self.cdf
                .point_columns(&mut self.data, &self.limits, (m, y), da, n)?;
        if mz
            .iter()
            .chain(&it)
            .any(|&x| is_fill(m, x) || is_fill(y, x))
        {
            // a point whose m/z or intensity is a fill is no point
            let p: Vec<(f64, f64)> = (mz.iter().copied().zip(it.iter().copied()))
                .filter(|&(a, b)| !is_fill(m, a) && !is_fill(y, b))
                .collect();
            (mz, it) = p.into_iter().unzip();
        }
        scale(&mut mz, m);
        scale(&mut it, y);
        plausible(&mz)?;
        agrees_with_tic(&mz, &it, self.indice.get(k).map_or(f64::NAN, |e| e.tic))?;
        if mz.windows(2).any(|w| w[0] > w[1]) {
            let mut p: Vec<(f64, f64)> = mz.iter().copied().zip(it.iter().copied()).collect();
            mzlab_core::sortc::by_first(&mut p);
            for (i, (x, y)) in p.into_iter().enumerate() {
                (mz[i], it[i]) = (x, y);
            }
        }
        let broad = matches!(
            y.tipo,
            super::netcdf::Kind::Double
                | super::netcdf::Kind::Int
                | super::netcdf::Kind::UInt
                | super::netcdf::Kind::Int64
                | super::netcdf::Kind::UInt64
        );
        Ok((mz, it, broad))
    }

    /// Scan `k`: its points, sorted by m/z.
    fn spectrum(&mut self, k: usize) -> Result<Spectrum> {
        let v = self.indice.get(k).cloned().ok_or_else(|| bad_index(k))?;
        let (mz, it, broad) = self.points_of(k)?;
        self.bpc_note(k, &it, broad);
        Ok(Spectrum {
            index: k,
            id: v.id,
            level: 1,
            rt: v.rt,
            polarity: v.polarita,
            profile: self.profilo,
            filter: v.filtro,
            precursor: None,
            intensity: it.iter().map(|&x| x as f32).collect(),
            wide: broad.then_some(it),
            mz,
        })
    }

    /// The TIC of the scans whose file has no `total_intensity`, summed from their points.
    fn complete(&mut self) -> Result<()> {
        if self.known_tic {
            return Ok(());
        }
        let unknown: Vec<usize> = (0..self.indice.len())
            .filter(|&k| self.indice[k].tic.is_nan())
            .collect();
        for k in unknown {
            let (_, it, broad) = self.points_of(k)?;
            self.bpc_note(k, &it, broad);
            // the sum of what `Spectrum::intensity_f64` gives: the narrow types are summed as f32
            self.indice[k].tic = it
                .iter()
                .map(|&x| if broad { x } else { f64::from(x as f32) })
                .sum();
        }
        self.known_tic = true;
        Ok(())
    }

    fn traccia(&mut self, id: &str) -> Result<Chromatogram> {
        let (tic, kind, index) = match id {
            "TIC" => (true, ChromKind::Tic, 0),
            "BPC" => (false, ChromKind::Bpc, 1),
            _ => return Err(Error::new("err.channel.unknown").with("id", id)),
        };
        self.complete()?;
        let intensity = if tic {
            self.indice.iter().map(|v| v.tic).collect()
        } else {
            self.bpc_points()?
        };
        Ok(Chromatogram {
            index,
            id: id.into(),
            kind,
            q1: None,
            q3: None,
            unit: UNITS.into(),
            time: self.indice.iter().map(|v| v.rt).collect(),
            intensity,
        })
    }

    fn sha1(&mut self) -> Option<String> {
        if self.sha1.is_none() {
            let dim = self.dim;
            self.sha1 = Some(sha1_hex(&mut self.data, dim).ok());
        }
        self.sha1.clone().flatten()
    }
}

impl Reader for AndiReader {
    fn format(&self) -> Format {
        Format::Altro("andi-ms")
    }

    fn missing(&mut self, c: usize) -> usize {
        if c == 0 {
            self.cut
        } else {
            0
        }
    }

    fn losses(&mut self, c: usize) -> Result<Losses> {
        Ok(losses_if_cut(self.cut_trace, self, c)?.with_no_times(!self.timed))
    }

    fn samples(&self) -> &[Sample] {
        &self.samples
    }

    fn index(&mut self, c: usize) -> Result<&[ScanEntry]> {
        self.one(c)?;
        self.complete()?;
        Ok(&self.indice)
    }

    fn scan(&mut self, c: usize, k: usize) -> Result<Spectrum> {
        self.one(c)?;
        self.spectrum(k)
    }

    /// Every per-scan variable of the file (times, ranges, counts) at scan `k`, with its unit.
    fn scan_header(&mut self, c: usize, k: usize) -> Result<Vec<Field>> {
        self.one(c)?;
        if k >= self.indice.len() {
            return Err(bad_index(k));
        }
        let Some(sx) = self.cdf.find("scan_index") else {
            return Ok(Vec::new());
        };
        let mut out = Vec::new();
        for v in self
            .cdf
            .var
            .iter()
            .filter(|v| v.dims == sx.dims && v.tipo != super::netcdf::Kind::Char)
        {
            let mut x = self
                .cdf
                .read(&mut self.data, &self.limits, v, k as u64, 1)?;
            scale(&mut x, v);
            out.push(Field {
                name: v.name.clone(),
                valore: x.first().map(|x| x.to_string()).unwrap_or_default(),
                unita: v
                    .text("units")
                    .map(str::to_string)
                    .filter(|u| !u.is_empty()),
                cv: None,
            });
        }
        Ok(out)
    }

    fn chromatograms(&mut self, c: usize) -> Result<Vec<ChromatogramEntry>> {
        self.one(c)?;
        if self.indice.is_empty() && self.cut == 0 {
            return Ok(chromato::entries(&self.cdf, &mut self.data, &self.limits));
        }
        Ok(["TIC", "BPC"]
            .into_iter()
            .zip([ChromKind::Tic, ChromKind::Bpc])
            .map(|(id, kind)| ChromatogramEntry {
                id: id.into(),
                tipo: kind,
                unita: UNITS.into(),
                terms: Default::default(),
            })
            .collect())
    }

    fn chromatogram(&mut self, c: usize, id: &str) -> Result<Chromatogram> {
        self.one(c)?;
        if self.indice.is_empty() && self.cut == 0 {
            return chromato::trace(&self.cdf, &mut self.data, &self.limits, id);
        }
        self.traccia(id)
    }

    fn method(&mut self, c: usize) -> Result<String> {
        self.one(c)?;
        let sha1 = self.sha1();
        Ok(self.header.document(&self.name, self.dim, sha1))
    }

    fn mzml_header(&mut self, c: usize) -> Result<Option<Header>> {
        self.one(c)?;
        let sha1 = self.sha1();
        let doc = self.header.document(&self.name, self.dim, sha1.clone());
        Ok(Some(self.header.header(&self.name, sha1, doc)))
    }

    fn extra_mzml(&self, s: &Spectrum) -> SpectrumExtra {
        SpectrumExtra {
            sim: self.sim,
            untimed: !self.timed,
            observed: false,
            window: self.windows.get(s.index).copied().flatten(),
            ..SpectrumExtra::default()
        }
    }
}

pub struct AndiReader {
    data: Box<dyn ReadAt>,
    dim: u64,
    name: String,
    limits: Limits,
    cdf: Cdf,
    header: AndiHeader,
    samples: Vec<Sample>,
    indice: Vec<ScanEntry>,
    /// First point and number of points of each scan.
    inizi: Vec<u64>,
    counts: Vec<u64>,
    /// The mass range of each scan, when the file says it.
    windows: Vec<Option<(f64, f64)>>,
    /// Whether every scan has its TIC (a scan without one in the file, NaN, has it summed from its points when asked).
    known_tic: bool,
    /// The base peak of each scan, noted at each decode (NaN: not yet); `bpc_visti` counts the noted ones.
    bpc: Vec<f64>,
    bpc_seen: usize,
    /// Scans listed by the file whose points lie past the end of a copy cut short.
    cut: usize,
    /// The file is cut where no count of missing scans says it: a chromatogram, or a writer that stopped.
    cut_trace: bool,
    /// Whether the file states the times of its scans.
    timed: bool,
    profilo: bool,
    sim: bool,
    sha1: Option<Option<String>>,
}

fn bad_index(k: usize) -> Error {
    Error::new("error.badIndex").with("k", k)
}
