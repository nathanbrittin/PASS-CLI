//! Unprocessed MS1 and MS2 spectra, kept for the scan table, the run summary,
//! single spectra and extracted ion chromatograms. Every index is the position
//! among the MS1 and MS2 spectra in acquisition order, including spectra
//! without peaks.

use crate::preprocess::centroid;
use crate::similarity::within;
use crate::{Error, RawSpectrum, Result, Tolerance};
use serde::Serialize;

/// Most peaks a run may hold: at 8 bytes each, 1.6 GB of the 4 GB that a
/// WebAssembly program can address.
pub const MAX_PEAKS: usize = 200_000_000;
/// Peaks per storage chunk. Chunks are never reallocated, so loading does not
/// need room for two copies of the peaks.
const CHUNK_PEAKS: usize = 1 << 20;

/// One value per spectrum.
#[derive(Debug, Clone, Default)]
pub struct Scans {
    pub level: Vec<u8>,
    /// Minutes.
    pub rt: Vec<f32>,
    /// 0 when unknown.
    pub precursor_mz: Vec<f32>,
    /// 0 when unknown.
    pub charge: Vec<u8>,
    /// 1 positive, -1 negative, 0 unknown.
    pub polarity: Vec<i8>,
    pub scan: Vec<u32>,
    pub tic: Vec<f32>,
    pub bpi: Vec<f32>,
    /// m/z of the most intense peak, 0 without peaks.
    pub bpmz: Vec<f32>,
    pub peaks: Vec<u32>,
    /// For MS2, the index of the preceding MS1 spectrum; else -1.
    pub parent: Vec<i32>,
}

#[derive(Debug, Clone, Default)]
struct Chunk {
    mz: Vec<f32>,
    intensity: Vec<f32>,
}

#[derive(Debug, Clone, Default)]
pub struct RawStore {
    scans: Scans,
    profile: Vec<bool>,
    /// Isolation window of each spectrum.
    isolation: Vec<Option<[f32; 2]>>,
    /// MS2 spectra measured by an ion trap.
    ion_trap_ms2: u32,
    /// Chunk and first peak of each spectrum.
    at: Vec<(u32, u32)>,
    chunks: Vec<Chunk>,
    total_peaks: usize,
    /// Latest MS1 by polarity: negative, unknown, positive.
    last_ms1: [Option<u32>; 3],
    /// Instrument model named in the file.
    pub instrument: Option<String>,
    /// The input was gzip-compressed.
    pub compressed: bool,
    /// MS1 spectra of the blank run, holding only the peaks near the precursors of this run.
    pub(crate) blank: Option<Box<RawStore>>,
}

/// What a whole run contains.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct RunSummary {
    pub spectra: u32,
    pub ms1: u32,
    pub ms2: u32,
    /// Minutes; 0 for an empty run.
    pub rt_min: f32,
    pub rt_max: f32,
    /// 0 for a run without peaks.
    pub mz_min: f32,
    pub mz_max: f32,
    /// `positive`, `negative`, `mixed` or `unknown`.
    pub polarity: &'static str,
    /// Some spectrum is declared as profile data.
    pub profile: bool,
    /// Most MS2 spectra were measured by an ion trap.
    pub low_resolution_ms2: bool,
    pub instrument: Option<String>,
    pub compressed: bool,
}

/// What the MS2 spectra of [`RawStore::find_spectra`] must contain.
#[derive(Debug, Clone, Copy, Default)]
pub struct SpectrumQuery<'a> {
    /// Fragment m/z values, all of which must be present.
    pub fragments: &'a [f64],
    /// Neutral losses, all of which must be present: a peak at the precursor
    /// m/z minus the loss.
    pub losses: &'a [f64],
    pub precursor_mz: Option<f64>,
    /// m/z tolerance `max(da, mz * ppm * 1e-6)`.
    pub da: f64,
    pub ppm: f64,
    /// A peak counts from this fraction of the spectrum's base peak.
    pub min_relative: f64,
}

/// An extracted ion chromatogram: one point per MS1 spectrum.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Xic {
    pub index: Vec<u32>,
    /// Minutes.
    pub rt: Vec<f32>,
    /// Summed intensity in the window, 0 where absent.
    pub intensity: Vec<f32>,
}

fn too_large() -> Error {
    Error::TooLarge(
        "the run has too many peaks to hold in memory; centroid it with msconvert, or split it, and load it again"
            .into(),
    )
}

impl RawStore {
    pub fn len(&self) -> usize {
        self.at.len()
    }

    pub fn is_empty(&self) -> bool {
        self.at.is_empty()
    }

    pub fn scans(&self) -> &Scans {
        &self.scans
    }

    /// Appends an MS1 or MS2 spectrum, which may have no peaks.
    pub fn push(&mut self, spectrum: &RawSpectrum) -> Result<()> {
        let n = spectrum.mz.len().min(spectrum.intensity.len());
        if n > MAX_PEAKS - self.total_peaks || self.len() >= i32::MAX as usize {
            return Err(too_large());
        }
        let room = self.chunks.last().map_or(0, |c| c.mz.capacity() - c.mz.len());
        if n > room {
            let mut chunk = Chunk::default();
            let capacity = n.max(CHUNK_PEAKS);
            chunk.mz.try_reserve_exact(capacity).map_err(|_| too_large())?;
            chunk.intensity.try_reserve_exact(capacity).map_err(|_| too_large())?;
            self.chunks.push(chunk);
        }
        let mut base = (0.0f32, 0.0f32);
        let mut at = (0, 0);
        if n > 0 {
            let number = self.chunks.len() - 1;
            let chunk = &mut self.chunks[number];
            at = (number as u32, chunk.mz.len() as u32);
            chunk.mz.extend(spectrum.mz[..n].iter().map(|&m| m as f32));
            chunk.intensity.extend_from_slice(&spectrum.intensity[..n]);
            for (&m, &h) in spectrum.mz.iter().zip(&spectrum.intensity) {
                if h > base.1 {
                    base = (m as f32, h);
                }
            }
        }
        self.total_peaks += n;

        let index = self.len() as u32;
        let slot = (spectrum.polarity.signum() + 1) as usize;
        // In polarity-switching runs the parent is the latest MS1 of the same mode.
        let parent = match spectrum.ms_level {
            2 => self.last_ms1[slot]
                .or_else(|| self.last_ms1.iter().copied().flatten().max())
                .map_or(-1, |i| i as i32),
            _ => -1,
        };
        if spectrum.ms_level == 1 {
            self.last_ms1[slot] = Some(index);
        }
        self.at.push(at);
        self.profile.push(spectrum.profile);
        self.isolation.push(spectrum.isolation);
        self.ion_trap_ms2 += u32::from(spectrum.ms_level == 2 && spectrum.ion_trap);
        let scans = &mut self.scans;
        scans.level.push(spectrum.ms_level);
        scans.rt.push(spectrum.rt_s / 60.0);
        scans.precursor_mz.push(if spectrum.ms_level == 2 {
            spectrum.precursor_mz
        } else {
            0.0
        });
        scans.charge.push(spectrum.charge);
        scans.polarity.push(spectrum.polarity);
        scans.scan.push(spectrum.scan);
        scans.tic.push(spectrum.tic);
        scans.bpi.push(spectrum.bpi);
        scans.bpmz.push(base.0);
        scans.peaks.push(n as u32);
        scans.parent.push(parent);
        Ok(())
    }

    /// `(mz, intensity)` of spectrum `i`, m/z ascending.
    ///
    /// # Panics
    /// If `i >= len()`.
    pub fn peaks(&self, i: usize) -> (&[f32], &[f32]) {
        let n = self.scans.peaks[i] as usize;
        if n == 0 {
            return (&[], &[]);
        }
        let (chunk, start) = self.at[i];
        let chunk = &self.chunks[chunk as usize];
        let range = start as usize..start as usize + n;
        (&chunk.mz[range.clone()], &chunk.intensity[range])
    }

    /// Whether spectrum `i` is declared as profile data.
    ///
    /// # Panics
    /// If `i >= len()`.
    pub fn profile(&self, i: usize) -> bool {
        self.profile[i]
    }

    /// Indices of the spectra of one MS level that have peaks, ascending. These
    /// are the spectra, in order, of that level's prepared set.
    pub fn indices_with_peaks(&self, ms_level: u8) -> Vec<u32> {
        (0..self.len())
            .filter(|&i| self.scans.level[i] == ms_level && self.scans.peaks[i] > 0)
            .map(|i| i as u32)
            .collect()
    }

    pub fn summary(&self) -> RunSummary {
        let count = |level| self.scans.level.iter().filter(|&&l| l == level).count() as u32;
        let (mut mz_min, mut mz_max) = (f32::INFINITY, f32::NEG_INFINITY);
        for i in 0..self.len() {
            let mz = self.peaks(i).0;
            if let (Some(&first), Some(&last)) = (mz.first(), mz.last()) {
                mz_min = mz_min.min(first);
                mz_max = mz_max.max(last);
            }
        }
        let rt_min = self.scans.rt.iter().copied().fold(f32::INFINITY, f32::min);
        let rt_max = self.scans.rt.iter().copied().fold(f32::NEG_INFINITY, f32::max);
        let finite = |v: f32| if v.is_finite() { v } else { 0.0 };
        RunSummary {
            spectra: self.len() as u32,
            ms1: count(1),
            ms2: count(2),
            rt_min: finite(rt_min),
            rt_max: finite(rt_max),
            mz_min: finite(mz_min),
            mz_max: finite(mz_max),
            polarity: match (self.scans.polarity.contains(&1), self.scans.polarity.contains(&-1)) {
                (true, true) => "mixed",
                (true, false) => "positive",
                (false, true) => "negative",
                (false, false) => "unknown",
            },
            profile: self.profile.contains(&true),
            low_resolution_ms2: u64::from(self.ion_trap_ms2) * 2 > u64::from(count(2)),
            instrument: self.instrument.clone(),
            compressed: self.compressed,
        }
    }

    /// Fraction of the intensity within the isolation window of MS2 spectrum
    /// `i`, in the preceding MS1 spectrum, that lies at its precursor m/z.
    /// NaN when unknown: no preceding MS1, precursor or isolation window, or no
    /// peak at the precursor inside the window.
    ///
    /// # Panics
    /// If `i >= len()`.
    pub fn purity(&self, i: usize, tolerance: Tolerance) -> f32 {
        let precursor = self.scans.precursor_mz[i];
        let (Ok(parent), Some([low, high])) = (usize::try_from(self.scans.parent[i]), self.isolation[i]) else {
            return f32::NAN;
        };
        if precursor <= 0.0 {
            return f32::NAN;
        }
        let (mz, intensity) = self.peaks(parent);
        let from = mz.partition_point(|&m| m < low);
        let to = from + mz[from..].partition_point(|&m| m <= high);
        let (mz, intensity) = (&mz[from..to], &intensity[from..to]);

        let (mut own, mut total) = (0.0f64, 0.0f64);
        let mut add = |m: f32, h: f32| {
            if h > 0.0 {
                total += f64::from(h);
                if within(m, precursor, tolerance) {
                    own += f64::from(h);
                }
            }
        };
        if self.profile[parent] {
            let mut centroids = Vec::new();
            centroid(mz, intensity, &mut centroids);
            centroids.into_iter().for_each(|(m, h)| add(m, h));
        } else {
            mz.iter().zip(intensity).for_each(|(&m, &h)| add(m, h));
        }
        if own > 0.0 {
            (own / total) as f32
        } else {
            f32::NAN
        }
    }

    /// Indices of the MS2 spectra, ascending, whose unprocessed peaks contain
    /// every fragment and neutral loss of `query`, and whose precursor matches
    /// if it names one. Spectra without peaks never match.
    pub fn find_spectra(&self, query: &SpectrumQuery) -> Result<Vec<u32>> {
        let positive = |v: &f64| v.is_finite() && *v > 0.0;
        let tolerances = [query.da, query.ppm];
        if !(query
            .fragments
            .iter()
            .chain(query.losses)
            .chain(&query.precursor_mz)
            .all(positive)
            && tolerances.iter().all(|v| v.is_finite() && *v >= 0.0)
            && (0.0..=1.0).contains(&query.min_relative))
        {
            return Err(Error::InvalidParams(
                "a spectrum search needs m/z values above 0, tolerances of at least 0 and a relative intensity in [0, 1]"
                    .into(),
            ));
        }
        let tolerance = |mz: f64| query.da.max(mz * query.ppm * 1e-6);
        let mut found = Vec::new();
        for i in 0..self.len() {
            if self.scans.level[i] != 2 || self.scans.peaks[i] == 0 {
                continue;
            }
            let precursor = f64::from(self.scans.precursor_mz[i]);
            if let Some(wanted) = query.precursor_mz {
                if precursor <= 0.0 || (precursor - wanted).abs() > tolerance(wanted) {
                    continue;
                }
            }
            if !query.losses.is_empty() && precursor <= 0.0 {
                continue;
            }
            let (mz, intensity) = self.peaks(i);
            let floor = query.min_relative * f64::from(intensity.iter().copied().fold(0.0, f32::max));
            let present = |target: f64| {
                let low = target - tolerance(target);
                let from = mz.partition_point(|&m| f64::from(m) < low);
                mz[from..]
                    .iter()
                    .zip(&intensity[from..])
                    .take_while(|&(&m, _)| f64::from(m) <= target + tolerance(target))
                    .any(|(_, &h)| h > 0.0 && f64::from(h) >= floor)
            };
            if query.fragments.iter().all(|&f| present(f))
                && query
                    .losses
                    .iter()
                    .all(|&loss| precursor > loss && present(precursor - loss))
            {
                found.push(i as u32);
            }
        }
        Ok(found)
    }

    /// Intensity within `max(da, mz * ppm * 1e-6)` of `mz` in every MS1
    /// spectrum of the given polarity (0 = all).
    pub fn xic(&self, mz: f64, da: f64, ppm: f64, polarity: i8) -> Result<Xic> {
        let valid = |v: f64| v.is_finite() && v >= 0.0;
        if !(valid(mz) && mz > 0.0 && valid(da) && valid(ppm)) {
            return Err(Error::InvalidParams(
                "an ion chromatogram needs an m/z above 0 and tolerances of at least 0".into(),
            ));
        }
        let window = mz_window(mz, da, ppm);
        let mut xic = Xic::default();
        for i in 0..self.len() {
            if self.scans.level[i] != 1 || (polarity != 0 && self.scans.polarity[i] != polarity) {
                continue;
            }
            xic.index.push(i as u32);
            xic.rt.push(self.scans.rt[i]);
            xic.intensity.push(self.summed(i, window));
        }
        Ok(xic)
    }

    /// Summed intensity of the peaks of spectrum `i` in the m/z range `low..=high`.
    pub(crate) fn summed(&self, i: usize, (low, high): (f64, f64)) -> f32 {
        let (mz, intensity) = self.peaks(i);
        let from = mz.partition_point(|&m| f64::from(m) < low);
        let sum: f64 = mz[from..]
            .iter()
            .zip(&intensity[from..])
            .take_while(|&(&m, _)| f64::from(m) <= high)
            // Not `sum()`: that gives -0.0 for no peaks, and a fold change of -inf.
            .fold(0.0, |total, (_, &h)| total + f64::from(h));
        sum as f32
    }
}

/// The m/z range of an ion chromatogram of `mz`.
pub(crate) fn mz_window(mz: f64, da: f64, ppm: f64) -> (f64, f64) {
    let tolerance = da.max(mz * ppm * 1e-6);
    (mz - tolerance, mz + tolerance)
}
