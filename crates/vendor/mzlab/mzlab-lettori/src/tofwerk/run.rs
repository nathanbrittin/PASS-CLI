//! What a TofDaq file holds: its attributes, the time of every spectrum, the mass of every sample and the table of its peaks.

use super::{broken, own};
use crate::hdf5::value::Val;
use crate::hdf5::{Dataset, File};
use mzlab_core::error::Result;
use mzlab_core::readers::damages_one;

/// Names and values, in the order of the file.
pub type Values = Vec<(String, String)>;

/// The text named `name`, when it is not empty.
pub fn word<'a>(v: &'a Values, name: &str) -> Option<&'a str> {
    let x = v.iter().find(|x| x.0 == name)?;
    Some(x.1.trim()).filter(|t| !t.is_empty())
}

pub fn number(v: &Values, name: &str) -> Option<f64> {
    word(v, name)?.parse().ok().filter(|x: &f64| x.is_finite())
}

/// A whole number of one or more; 1 when the file does not say it.
fn times(v: &Values, name: &str) -> u64 {
    number(v, name).map_or(1, |x| x.max(1.0) as u64)
}

/// The attributes of the object at `path` that say something; those that do not read are passed over.
pub fn attributes(file: &mut File, path: &str) -> Result<Values> {
    let Some(at) = file.lookup(path).map_err(own)? else {
        return Ok(Values::new());
    };
    let mut out = Values::new();
    for (name, v) in file.attributes(at, &|_| true).map_err(own)? {
        match v {
            Ok(Val::S(s)) => out.push((name, s)),
            Ok(Val::F(x)) => out.push((name, x.to_string())),
            Ok(Val::I(x)) => out.push((name, x.to_string())),
            Ok(Val::U(x)) => out.push((name, x.to_string())),
            Ok(_) => {}
            Err(e) if damages_one(&e) => {}
            Err(e) => return Err(own(e)),
        }
    }
    out.retain(|(_, v)| !v.trim().is_empty());
    Ok(out)
}

/// `n` numbers of a dataset of floats from `first` on.
pub fn floats(file: &mut File, ds: &mut Dataset, first: u64, n: u64) -> Result<Vec<f64>> {
    let t = ds.dtype;
    if t.class != 1 || !matches!(t.size, 4 | 8) {
        return Err(broken("numbers that are not floats"));
    }
    let b = file.read_le(ds, first, n).map_err(own)?;
    Ok(match t.size {
        4 => b
            .as_chunks::<4>()
            .0
            .iter()
            .map(|c| f64::from(f32::from_le_bytes(*c)))
            .collect(),
        _ => b
            .as_chunks::<8>()
            .0
            .iter()
            .map(|c| f64::from_le_bytes(*c))
            .collect(),
    })
}

/// The mass of every sample of a spectrum.
#[derive(Debug, Clone, PartialEq)]
pub enum Masses {
    /// `sample = p1 · m^p3 + p2`
    Law { p1: f64, p2: f64, p3: f64 },
    /// As the file lists them, in single precision: for the laws this reader does not know.
    Listed(Vec<f64>),
}

impl Masses {
    /// `None` when the attributes of `FullSpectra` name another law.
    fn law(v: &Values) -> Option<Masses> {
        let p = |n: &str| number(v, &format!("MassCalibration {n}"));
        let p3 = match number(v, "MassCalibMode")? {
            0.0 => 0.5,
            2.0 => p("p3")?,
            _ => return None,
        };
        let (p1, p2) = (p("p1")?, p("p2")?);
        (p1 > 0.0 && p3 > 0.0).then_some(Masses::Law { p1, p2, p3 })
    }

    /// `None` for a sample before the time zero, which no ion has.
    pub fn mz(&self, sample: usize) -> Option<f64> {
        let mz = match self {
            Masses::Law { p1, p2, p3 } => {
                let root = (sample as f64 - p2) / p1;
                match () {
                    _ if root <= 0.0 => 0.0,
                    _ if *p3 == 0.5 => root * root,
                    _ => root.powf(1.0 / p3),
                }
            }
            Masses::Listed(m) => *m.get(sample)?,
        };
        (mz > 0.0 && mz.is_finite()).then_some(mz)
    }
}

/// A peak of the table of the file.
pub struct Peak {
    pub label: String,
    pub mass: f64,
}

/// Where the spectra of a run are.
pub enum Points {
    /// `FullSpectra/TofData`, one row for each segment of each buffer.
    Rows(Dataset),
    /// `FullSpectra/SumSpectrum` alone: the whole run as one spectrum.
    Sum(Dataset),
    /// No spectrum was kept.
    None,
}

pub struct Run {
    pub root: Values,
    pub spectra: Values,
    pub timing: Values,
    pub points: Points,
    pub masses: Masses,
    /// Samples of a spectrum.
    pub samples: u64,
    /// Buffers of a write and segments of a buffer, in the datasets.
    pub buffers: u64,
    pub segments: u64,
    /// The segments of a buffer follow each other in time. When a buffer adds up many blocks, a segment is a delay after the start of a block, and a buffer is one spectrum.
    pub in_time: bool,
    /// The buffers that were measured, and the time of each in seconds.
    pub measured: Vec<(u64, f64)>,
    /// Seconds from a segment to the next.
    pub step: f64,
    pub peaks: Vec<Peak>,
    pub areas: Option<Dataset>,
}

impl Run {
    /// Spectra (or points of a trace) of the buffers that were measured.
    pub fn measured_rows(&self) -> usize {
        self.measured.len()
            * if self.in_time {
                self.segments as usize
            } else {
                1
            }
    }

    /// The first row of spectrum `k` in the tables of the file, and how many rows it adds up.
    pub fn rows(&self, k: usize) -> (u64, u64) {
        let n = self.segments;
        let (of, segment, rows) = match self.in_time {
            true => (k / (n as usize).max(1), k as u64 % n.max(1), 1),
            false => (k, 0, n),
        };
        (self.measured.get(of).map_or(0, |b| b.0) * n + segment, rows)
    }

    /// When spectrum `k` starts, in minutes.
    pub fn minutes(&self, k: usize) -> f64 {
        let (row, _) = self.rows(k);
        let n = self.segments.max(1);
        let of = if self.in_time { k / n as usize } else { k };
        let start = self.measured.get(of).map_or(0.0, |b| b.1);
        (start + (row % n) as f64 * self.step) / 60.0
    }
}

/// The dimensions (writes, buffers, segments, values) of a table of the run.
fn four(ds: &Dataset, path: &str) -> Result<[u64; 4]> {
    ds.dims[..]
        .try_into()
        .map_err(|_| broken(format!("{path} has {} dimensions", ds.dims.len())))
}

/// `None` when the file is HDF5 of another kind.
pub fn read(file: &mut File) -> Result<Option<Run>> {
    if file.lookup("FullSpectra").map_err(own)?.is_none()
        || file.lookup("TimingData").map_err(own)?.is_none()
    {
        return Ok(None);
    }
    let root = attributes(file, "")?;
    let spectra = attributes(file, "FullSpectra")?;
    let timing = attributes(file, "TimingData")?;
    let rows = file.dataset("FullSpectra/TofData").map_err(own)?;
    let areas = file.dataset("PeakData/PeakData").map_err(own)?;
    let shape = match (&rows, &areas) {
        (Some(d), _) => Some(four(d, "TofData")?),
        (None, Some(d)) => Some(four(d, "PeakData")?),
        _ => None,
    };
    let [writes, buffers, segments, _] = shape.unwrap_or([0; 4]);
    let points = match rows {
        Some(d) => Points::Rows(d),
        None => match file.dataset("FullSpectra/SumSpectrum").map_err(own)? {
            Some(d) => Points::Sum(d),
            None => Points::None,
        },
    };
    let samples = match &points {
        Points::Rows(d) | Points::Sum(d) => d.dims.last().copied().unwrap_or(0),
        Points::None => 0,
    };
    let masses = match Masses::law(&spectra) {
        Some(m) => m,
        None => listed(file, samples)?,
    };
    // the areas belong to the same buffers and segments as the spectra, though a copy may hold fewer writes of them
    let areas = match areas {
        Some(d) if four(&d, "PeakData")?[1..3] == [buffers, segments] => Some(d),
        _ => None,
    };
    let peaks = match &areas {
        Some(d) => peaks(file, d.dims[3])?,
        None => Vec::new(),
    };
    let blocks = times(&root, "NbrBlocks");
    // ns
    let period = number(&timing, "TofPeriod").unwrap_or(0.0).max(0.0);
    Ok(Some(Run {
        measured: measured(file, writes, buffers)?,
        step: period * 1e-9 * times(&root, "NbrWaveforms") as f64,
        in_time: blocks == 1 || segments == 1,
        root,
        spectra,
        timing,
        points,
        masses,
        samples,
        buffers,
        segments,
        peaks,
        areas,
    }))
}

/// `FullSpectra/MassAxis`.
fn listed(file: &mut File, samples: u64) -> Result<Masses> {
    let Some(mut d) = file.dataset("FullSpectra/MassAxis").map_err(own)? else {
        return Err(broken("no mass calibration"));
    };
    let n = d.len;
    let m = floats(file, &mut d, 0, n)?;
    let from = m.iter().position(|&x| x > 0.0).unwrap_or(m.len());
    let grows = m[from..].windows(2).all(|w| w[0] < w[1]);
    if m.len() as u64 != samples || !grows {
        return Err(broken("a mass axis that does not fit the spectra"));
    }
    Ok(Masses::Listed(m))
}

/// The buffers with a time, from `TimingData/BufTimes` (writes, buffers): the first starts at zero, one that was never measured says zero too.
fn measured(file: &mut File, writes: u64, buffers: u64) -> Result<Vec<(u64, f64)>> {
    if writes == 0 || buffers == 0 {
        return Ok(Vec::new());
    }
    let Some(mut d) = file.dataset("TimingData/BufTimes").map_err(own)? else {
        return Err(broken("no BufTimes"));
    };
    if d.dims.last() != Some(&buffers) {
        return Err(broken("BufTimes of another shape than the spectra"));
    }
    let n = d.len.min(writes * buffers);
    let t = floats(file, &mut d, 0, n)?;
    let written = |&(k, t): &(u64, f64)| t.is_finite() && (k == 0 || t > 0.0);
    Ok((0..).zip(t).filter(written).collect())
}

/// `PeakData/PeakTable`, when it names each of the `n` columns of the areas.
fn peaks(file: &mut File, n: u64) -> Result<Vec<Peak>> {
    let Some(mut d) = file.dataset("PeakData/PeakTable").map_err(own)? else {
        return Ok(Vec::new());
    };
    let table = file.table(&mut d).map_err(own)?;
    let one = |r: &Val| {
        let mass = match r.get("mass") {
            Some(Val::F(x)) => *x,
            _ => 0.0,
        };
        Peak {
            label: r.text("label").trim().to_string(),
            mass,
        }
    };
    let out: Vec<Peak> = table.iter().map(one).collect();
    Ok(match out.len() as u64 == n {
        true => out,
        false => Vec::new(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn values(v: &[(&str, &str)]) -> Values {
        v.iter()
            .map(|(a, b)| (a.to_string(), b.to_string()))
            .collect()
    }

    #[test]
    fn the_law_of_the_masses_follows_the_mode() {
        let mut v = values(&[
            ("MassCalibMode", "0"),
            ("MassCalibration p1", "100"),
            ("MassCalibration p2", "-50"),
        ]);
        let m = Masses::law(&v).unwrap();
        assert_eq!(m.mz(950), Some(100.0));
        v[0].1 = "2".into();
        assert_eq!(Masses::law(&v), None);
        v.push(("MassCalibration p3".into(), "1".into()));
        assert_eq!(Masses::law(&v).unwrap().mz(950), Some(10.0));
        v[0].1 = "1".into();
        assert_eq!(Masses::law(&v), None);
    }

    #[test]
    fn a_sample_before_the_time_zero_has_no_mass() {
        let m = Masses::Law {
            p1: 100.0,
            p2: 50.0,
            p3: 0.5,
        };
        assert_eq!((m.mz(0), m.mz(50)), (None, None));
        assert_eq!(m.mz(150), Some(1.0));
        let m = Masses::Listed(vec![0.0, 2.0]);
        assert_eq!((m.mz(0), m.mz(1), m.mz(2)), (None, Some(2.0), None));
    }
}
