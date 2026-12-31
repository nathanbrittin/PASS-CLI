//! The S/N of a window, and the apex the search of a followed window finds. An ion trace is flat between its peaks: height and noise are those of
//! `peak1d::find_peak`, over the whole run. An absorbance or an analog signal (a trace with a unit) drifts with the solvent, and below its own zero
//! too: there the height is the one above the line between the edges and the noise the one of `lr_auto_integrate`, so a drift is in neither.

use super::{edges_area, Trace};
use crate::peak1d::{find_peak, Found};
use crate::peakq_lrauto::level_and_noise;

/// Smoothing and points across the peak of the S/N (`peak1d::find_peak` around the window, the defaults of `chrom.transitions@3`).
const SN_SMOOTH: usize = 3;
const SN_POINTS: usize = 3;
/// The S/N under which a window applied to another sample finds no peak there: the `snr_min` of `chrom.transitions@3`.
pub const FOLLOW_SN: f64 = 3.0;

/// A trace that drifts: its values above the background under the peaks, and its noise.
pub(super) struct Drifting {
    pub(super) above: Vec<f64>,
    noise: f64,
}

/// `Drifting` of a trace with a unit, read once; `None` for an ion trace.
pub(super) fn drifting(tr: &Trace) -> Option<&Drifting> {
    if tr.unit.is_empty() {
        return None;
    }
    let read = || {
        let (above, noise) = level_and_noise(&tr.y);
        Drifting { above, noise }
    };
    Some(tr.drift.get_or_init(read))
}

/// The S/N from which a trace has no noise at all, only the rounding of its numbers.
const NOISELESS: f64 = 1e9;

/// The S/N of the window `a..b`; `None` where it says nothing (no point, a trace without noise).
pub(super) fn snr_of(tr: &Trace, a: f64, b: f64) -> Option<f64> {
    let v = match drifting(tr) {
        Some(d) => edges_area(&tr.t, &tr.y, a, b)[1] / d.noise,
        None => {
            let v = search(&tr.t, &tr.y, (a + b) / 2.0, (b - a) / 2.0)?.snr;
            return v.is_finite().then_some(v);
        }
    };
    (v < NOISELESS).then_some(v)
}

/// The peak within `reach` (min) of `at`, at `FOLLOW_SN` or more.
pub(super) fn peak_near(tr: &Trace, at: f64, reach: f64) -> Option<Found> {
    let mut f = match drifting(tr) {
        Some(d) => search(&tr.t, &d.above, at, reach)?,
        None => search(&tr.t, &tr.y, at, reach)?,
    };
    if let Some(d) = drifting(tr) {
        f.snr = f.height / d.noise;
    }
    (f.ok && f.snr.is_finite() && f.snr >= FOLLOW_SN).then_some(f)
}

fn search(t: &[f64], y: &[f64], at: f64, reach: f64) -> Option<Found> {
    find_peak(t, y, Some(at), reach, SN_SMOOTH, SN_POINTS)
}

#[cfg(test)]
#[path = "manint_snr_tests.rs"]
mod tests;
