//! The LC/MS variants of an Agilent MassHunter `.D` (served to the page by the `agilent` module): QqQ runs (multiple reaction monitoring, one record per transition
//! visit) and Q-TOF runs (centroids as flight times, profiles, MS/MS), in either polarity. Formats written in `docs/agenti/agilent.md`; the free reference for the
//! idea of the layout is the `openaraw` crate (Apache-2.0), nothing is copied from it.
//!
//! - `SpectrumFormatID` 3 (QqQ): `points` m/z as `f64`, then `points` intensities as `f32` (the QqQ software of 2006: `f32` m/z, then `i32` or `f32`
//!   intensities, also under format 1: `split_points`); 2 (Q-TOF centroid): the same with FLIGHT TIMES instead of m/z, and `f64` intensities in a GC Q-TOF;
//!   1 with `UncompressedByteCount = 16 + 4·points` (Q-TOF profile, `MSProfile.bin`): `x0`, `dx` (`f64`) and `points` `i32` intensities, as an LZF stream (raw
//!   DEFLATE from the first MassHunter programs) or as a
//!   run-length stream behind a header that is stored as it is (recent MassHunter versions: always the second, with `UncompressedByteCount` 0).
//! - m/z of a time `t`: `(A·(t−T0))² − Σ c_k·clamp(t, tmin, tmax)^p_k`, with the powers `p_k` the set bits of the `ValueUseFlags` of the `Polynomial` step of
//!   `DefaultMassCal.xml`; the coefficients of the scan come from its record in `MSMassCal.bin` (72-byte header, then 84 bytes per scan: `u32` 10, then ten `f64`:
//!   A, T0, tmin, tmax, c0…c5), else (`MassCalOffset` 0) from the default calibration the record names with `CalibrationID`. A scan with
//!   `MassCalOffset` > 0 and no record, or a `CalibrationID` with no default, is `err.file.agilentCalibration`, never computed with other coefficients.

pub use super::lccal::Calibration;
use super::lccal::Miss;
use super::lcprofile::{bad, f64_at, run_length, unpack};
use super::points_check::positions;
use super::scan::ScanRec;
use super::AgilentD;
use crate::error::{Error, Result};
use crate::idxread::ReadAt;
use crate::signal_runs::beside_signal;

/// `ScanType` of a QqQ multiple-reaction-monitoring scan and of a Q-TOF product-ion scan.
pub const SCAN_MRM: i32 = 256;
pub const SCAN_PRODUCT: i32 = 512;
pub const SCAN_LOSS: i32 = 2048;

/// The most bytes a spectrum block may hold, stored or unpacked.
const MAX_BLOCK: u64 = 1 << 26;
/// Bytes one decoded profile point holds at once: the intensity of the stream (4), the flight time, the m/z and the intensity of the spectrum (24).
pub(super) const PROFILE_POINT: usize = 28;

impl AgilentD {
    /// The calibration of the run (a Q-TOF's), from `MSMassCal.bin` and `DefaultMassCal.xml`.
    pub fn with_calibration(mut self, mass_cal: Option<&[u8]>, default_cal: Option<&[u8]>) -> Self {
        self.calibration = Calibration::parse(mass_cal, default_cal);
        self
    }

    /// A QqQ multiple-reaction-monitoring scan: its points are the transitions of the visit, not a spectrum.
    pub(crate) fn is_mrm(&self, r: &ScanRec) -> bool {
        r.scan_type == SCAN_MRM
    }

    /// The scan has a spectrum to list: every scan but a QqQ MRM visit (those make the SRM chromatograms); one without points is an empty spectrum, as msconvert writes it.
    pub(crate) fn has_spectrum(&self, r: &ScanRec) -> bool {
        !self.is_mrm(r)
    }

    fn is_gc_block(r: &ScanRec) -> bool {
        r.format == 1
            && super::peak::gc_width(r).is_some()
            && r.uncompressed.is_none_or(|u| u == r.bytes)
    }

    /// The scan is a profile (`MSProfile.bin` block of the Q-TOF).
    pub(crate) fn is_profile(r: &ScanRec) -> bool {
        (r.format == 1 && !Self::is_gc_block(r)) || Self::is_linear_profile(r)
    }

    /// A QqQ profile block (`8 + 4n` bytes). A single point is 12 bytes, which is also the `12n` layout of a Q-TOF centroid, so one point keeps that reading.
    pub(crate) fn is_linear_profile(r: &ScanRec) -> bool {
        r.format == 2 && r.points >= 2 && r.bytes as u64 == 8 + 4 * r.points as u64
    }

    /// One point of 12 bytes: a profile or a centroid, the record does not say.
    pub(crate) fn is_single(r: &ScanRec) -> bool {
        r.format == 2 && (r.points, r.bytes) == (1, 12) && r.scan_type != SCAN_MRM
    }

    /// The value of the field `name` of the layout that `ScanRec` keeps in `extra`.
    pub fn extra_of_record(&self, r: &ScanRec, name: &str) -> Option<f64> {
        let k = self.extra_names.iter().position(|n| n == name)?;
        r.extra.get(k).copied()
    }

    fn read_block<R: ReadAt>(&self, peak: &mut R, r: &ScanRec) -> Result<Vec<u8>> {
        if r.bytes as u64 > MAX_BLOCK {
            return Err(Error::memory_budget());
        }
        let mut raw = vec![0u8; r.bytes as usize];
        peak.read_at(r.offset, &mut raw)?;
        Ok(raw)
    }

    pub(super) fn to_mz(&self, r: &ScanRec, times: &[f64]) -> Result<Vec<f64>> {
        if self.calibration.is_empty() {
            return Err(bad(format!(
                "scan {}: flight times and no mass calibration (DefaultMassCal.xml)",
                r.id
            )));
        }
        let id = self.extra_of_record(r, "CalibrationID").map(|v| v as i32);
        let own = self
            .extra_of_record(r, "MassCalOffset")
            .is_some_and(|v| v > 0.0);
        let at = Some(r.ordinal);
        let named = |detail: String| {
            Error::new("err.file.agilentCalibration")
                .with("scan", r.id.to_string())
                .with("detail", detail)
        };
        let miss = |m: Miss| match m {
            // another calibration would shift the masses: a named error, not a guess
            Miss::NoRecord => named(format!("scan {}: no record in MSMassCal.bin", r.id)),
            Miss::NoDefault => named(format!(
                "scan {}: CalibrationID {id:?} not in DefaultMassCal.xml",
                r.id
            )),
        };
        if times.is_empty() {
            return Ok(Vec::new());
        }
        let law = self.calibration.law(id, at, own).map_err(miss)?;
        law.mz(times)
            .map_err(|t| bad(format!("scan {}: no m/z for the time {t}", r.id)))
    }

    /// The points of a scan of an LC/MS run (and of a GC/MS one: the 16-byte layout is read as before). Sorted by m/z.
    pub(crate) fn stored_points<R: ReadAt>(
        &self,
        peak: &mut R,
        r: &ScanRec,
    ) -> Result<(Vec<f64>, Vec<f64>)> {
        let n = r.points as usize;
        let (x, y) = match r.format {
            1 if Self::is_gc_block(r) && r.bytes as u64 != r.points as u64 * 8 => {
                super::peak::read_points(peak, r)?
            }
            // a QqQ of the 2006 software: a profile as the first m/z, the step (f32) and `points` i32 intensities; its centroids are read by `split`
            2 if Self::is_linear_profile(r) => self.linear_profile(peak, r)?,
            3 if r.bytes as u64 == r.points as u64 * 8 => self.split(peak, r)?,
            // the GC layout at 8 bytes per point
            1 if Self::is_gc_block(r) => self.split(peak, r)?,
            2 | 3 => {
                // the GC Q-TOF (7200) stores the intensities as f64, the others as f32
                let wide = r.bytes as u64 == r.points as u64 * 16;
                if !wide && r.bytes as u64 != r.points as u64 * 12 {
                    return Err(bad(format!(
                        "scan {}: {} bytes for {} points of format {}",
                        r.id, r.bytes, r.points, r.format
                    )));
                }
                let raw = self.read_block(peak, r)?;
                let x: Vec<f64> = (0..n).map(|i| f64_at(&raw, i * 8)).collect();
                let y: Vec<f64> = (0..n)
                    .map(|i| {
                        // the intensities follow the n × 8 bytes of x
                        if wide {
                            return f64_at(&raw, (n + i) * 8);
                        }
                        let at = n * 8 + i * 4;
                        f32::from_le_bytes([raw[at], raw[at + 1], raw[at + 2], raw[at + 3]]) as f64
                    })
                    .collect();
                positions(r, &x)?;
                (if r.format == 2 { self.to_mz(r, &x)? } else { x }, y)
            }
            1 => self.profile(peak, r)?,
            f => {
                return Err(bad(format!(
                    "scan {}: SpectrumFormatID {f} is not a known layout",
                    r.id
                )))
            }
        };
        if x.iter().chain(&y).any(|v| !v.is_finite()) {
            return Err(bad(format!("scan {}: a value is not a number", r.id)));
        }
        positions(r, &x)?;
        Ok((x, y))
    }

    /// The points of a scan, m/z ascending: the stored ones when they are those of the record (`check_points`).
    pub(crate) fn read_points_ext<R: ReadAt>(
        &self,
        peak: &mut R,
        r: &ScanRec,
    ) -> Result<(Vec<f64>, Vec<f64>)> {
        let (x, y) = self.stored_points(peak, r)?;
        self.check_points(r, &x, &y)?;
        let (x, y) = if Self::is_profile(r) {
            trim_zeros(&x, &y)
        } else {
            (x, y)
        };
        if x.windows(2).all(|w| w[0] <= w[1]) {
            return Ok((x, y));
        }
        let mut ord: Vec<usize> = (0..x.len()).collect();
        crate::sortc::slice_by(&mut ord, |&a, &b| x[a].total_cmp(&x[b]));
        Ok((
            ord.iter().map(|&i| x[i]).collect(),
            ord.iter().map(|&i| y[i]).collect(),
        ))
    }

    /// A QqQ profile of `MSProfile.bin` (see `linear_axis`).
    fn linear_profile<R: ReadAt>(&self, peak: &mut R, r: &ScanRec) -> Result<(Vec<f64>, Vec<f64>)> {
        let n = r.points as usize;
        crate::budget::points_fit(n, PROFILE_POINT, crate::budget::TARGET_BYTES)?;
        let raw = self.read_block(peak, r)?;
        let max_x = self.extra_of_record(r, "MeasuredMassRangeMax");
        let step = self.extra_of_record(r, "SamplingPeriod");
        Ok(linear_axis(&raw, n, max_x, step))
    }

    /// A centroid block of `MSPeak.bin` of 8 bytes per point (see `split_points`).
    fn split<R: ReadAt>(&self, peak: &mut R, r: &ScanRec) -> Result<(Vec<f64>, Vec<f64>)> {
        // the decode and a reorder of an unsorted block must fit the memory of the target before the block is read
        crate::budget::points_fit(
            r.points as usize,
            PROFILE_POINT + 8,
            crate::budget::TARGET_BYTES,
        )?;
        let raw = self.read_block(peak, r)?;
        // the largest intensity as the record states it tells the two widths of number apart
        let top = if r.max_y > 0.0 { r.max_y } else { r.base_value };
        Ok(split_points(&raw, r.points as usize, top, r.format == 3))
    }

    /// A profile block: `x0`, `dx` and `points` intensities (see the module comment); the flight time of point `i` is `x0 + i·dx`.
    fn profile<R: ReadAt>(&self, peak: &mut R, r: &ScanRec) -> Result<(Vec<f64>, Vec<f64>)> {
        let n = r.points as usize;
        let size = 16 + 4 * r.points as u64;
        if r.uncompressed.is_some_and(|u| u as u64 != size) || size > MAX_BLOCK {
            return Err(bad(format!(
                "scan {}: {} unpacked bytes for {} profile points",
                r.id,
                r.uncompressed.unwrap_or(0),
                r.points
            )));
        }
        // a run-length stream of a few bytes may claim millions of points: they must fit the memory of the target before any is decoded
        crate::budget::points_fit(n, PROFILE_POINT, crate::budget::TARGET_BYTES)?;
        let raw = self.read_block(peak, r)?;
        if raw.len() < 20 {
            return Err(bad(format!(
                "scan {}: a profile block of {} bytes",
                r.id,
                raw.len()
            )));
        }
        // the header of a run-length stream: the points in 24 bits, then 0x90
        let head = u32::from_le_bytes([raw[16], raw[17], raw[18], raw[19]]);
        let stored = head == 0x9000_0000 | (n as u32 & 0x00ff_ffff)
            && f64_at(&raw, 0).is_finite()
            && f64_at(&raw, 0) > 0.0;
        let (x0, dx, y): (f64, f64, Vec<i32>) = if stored {
            (f64_at(&raw, 0), f64_at(&raw, 8), run_length(&raw[16..], n)?)
        } else {
            let u = unpack(&raw, size as usize)?;
            let y = (0..n)
                .map(|i| {
                    i32::from_le_bytes([u[16 + 4 * i], u[17 + 4 * i], u[18 + 4 * i], u[19 + 4 * i]])
                })
                .collect();
            (f64_at(&u, 0), f64_at(&u, 8), y)
        };
        // nine points in ten may be zero: only the ones that stay get an m/z, with the two ends, which the record states (`check_points`)
        let inside = beside_signal(&y).filter(|&i| i > 0 && i + 1 < n);
        let ends = (n > 1).then(|| n - 1);
        let (times, y): (Vec<f64>, Vec<f64>) = (0..n.min(1))
            .chain(inside)
            .chain(ends)
            .map(|i| (x0 + i as f64 * dx, f64::from(y[i])))
            .unzip();
        Ok((self.to_mz(r, &times)?, y))
    }
}

impl AgilentD {
    /// userParams of a spectrum of an LC/MS run: the fragmentor voltage of its record and, on a spectrum without a precursor (all-ions MS1), the collision
    /// energy, when it says them; a fragmentation spectrum carries its energy in the activation of its precursor (`ce_of`).
    pub(crate) fn energies_of(&self, s: &crate::mzml::Spectrum) -> Vec<(String, String)> {
        let Some(r) = super::scan::record_of(&self.records, &s.id) else {
            return Vec::new();
        };
        let mut out = Vec::new();
        if let Some(ce) = r
            .collision_energy
            .filter(|_| !self.energy_varies(r))
            .map(f64::abs)
            .filter(|&c| c > 0.0 && s.precursor.is_none())
        {
            out.push(("collision energy".to_string(), format!("{ce}")));
        }
        if r.fragmentor > 0.0 {
            out.push((
                "fragmentor voltage".to_string(),
                format!("{}", r.fragmentor),
            ));
        }
        out
    }
}

#[cfg(test)]
#[path = "lcms_tests.rs"]
pub(crate) mod tests;

/// The points of a QqQ profile block of `8 + 4n` bytes: the first m/z and the step (`f32`), then `n` `i32` intensities. The step is stored with a cut mantissa
/// (0.0999999 for 0.1), so the axis runs from the first m/z to the end of the measured mass range, as msconvert has it. The software of 2006
/// writes no range: the step is then the `SamplingPeriod` of the record when it is the stored one before the cut, else the stored one.
pub(super) fn linear_axis(
    raw: &[u8],
    n: usize,
    max_x: Option<f64>,
    step: Option<f64>,
) -> (Vec<f64>, Vec<f64>) {
    let f = |at: usize| f32::from_le_bytes([raw[at], raw[at + 1], raw[at + 2], raw[at + 3]]);
    let y: Vec<i32> = (0..n)
        .map(|i| {
            i32::from_le_bytes([
                raw[8 + 4 * i],
                raw[9 + 4 * i],
                raw[10 + 4 * i],
                raw[11 + 4 * i],
            ])
        })
        .collect();
    let x0 = f64::from(f(0));
    let max_x = max_x.filter(|m| m.is_finite() && n > 1);
    let cut = f64::from(f(4));
    let step = step.filter(|s| (s - cut).abs() <= 1e-3 * cut);
    let dx = max_x.map_or(step.unwrap_or(cut), |m| (m - x0) / (n - 1) as f64);
    if !(x0.is_finite() && dx.is_finite()) {
        // a damaged axis is not a spectrum: the caller refuses the scan (a value is not a number)
        return (vec![f64::NAN], vec![0.0]);
    }
    // the m/z of a point is single precision, as the instrument software states it
    (
        (0..n)
            .map(|i| f64::from((x0 + i as f64 * dx) as f32))
            .collect(),
        y.into_iter().map(f64::from).collect(),
    )
}

/// Like msconvert, a run of zeros of a profile is cut down to the zero on each side of a non-zero point.
pub(super) fn trim_zeros(x: &[f64], y: &[f64]) -> (Vec<f64>, Vec<f64>) {
    beside_signal(y).map(|i| (x[i], y[i])).unzip()
}

/// The points of a centroid block of `8n` bytes: `n` m/z (`f32`), then `n` intensities, `i32` in the QqQ software of 2006 and `f32` in the GC/TQ one. The
/// record does not say which, but its largest intensity `top` does: the reading whose maximum is `top` is taken, and `ints`
/// when both or neither are.
pub(super) fn split_points(raw: &[u8], n: usize, top: f64, ints: bool) -> (Vec<f64>, Vec<f64>) {
    let word = |k: usize| [raw[4 * k], raw[4 * k + 1], raw[4 * k + 2], raw[4 * k + 3]];
    let x = (0..n).map(|i| f64::from(f32::from_le_bytes(word(i))));
    let real: Vec<f64> = (n..2 * n)
        .map(|k| f64::from(f32::from_le_bytes(word(k))))
        .collect();
    let whole: Vec<f64> = (n..2 * n)
        .map(|k| f64::from(i32::from_le_bytes(word(k))))
        .collect();
    let max = |v: &[f64]| v.iter().copied().fold(0.0, f64::max);
    let fits = |v: &[f64]| v.iter().all(|y| y.is_finite()) && (max(v) - top).abs() <= 1e-3 * top;
    // a count read as `f32` is next to zero: no detector gives it
    let tiny = max(&real) > 0.0 && max(&real) < 1e-30;
    let ints = match (top > 0.0 && fits(&whole), top > 0.0 && fits(&real)) {
        (true, false) => true,
        (false, true) => false,
        _ => ints || tiny,
    };
    let y = if ints { whole } else { real };
    (x.collect(), y)
}
