//! arPLS background of a chromatogram trace (Baek et al., Analyst 140:250, 2015): the engine is `mzlab_picchi::arpls`, here the trace around it.
//! `lam` is the stiffness for a trace of 1000 points and is scaled to the length of this one, so the same run sampled more densely gives the same curve.
//! A constant run at the start or at the end (valve to waste) stays out of the fit; there the baseline keeps the value of the nearest fitted point.

use crate::trace_fondo::gap_runs;
pub use mzlab_picchi::arpls::{DEFAULT_LAM, DEFAULT_RATIO};

/// The trace length `lam` refers to: the penalty of n points is `lam * (n / 1000)^4`.
const LAM_POINTS: f64 = 1000.0;
/// Longer traces are averaged down to this many points at most before the fit.
const MAX_FIT_POINTS: usize = 4000;
/// Fewest points outside the constant runs that a fit needs.
const MIN_POINTS: usize = 10;

/// Baseline of `y` with stiffness `lam` and stop `ratio` (relative change of the weights). `None` for too few points, a value that is not finite or bad parameters.
pub fn arpls_background(y: &[f64], lam: f64, ratio: f64) -> Option<Vec<f64>> {
    let good = |v: f64| v.is_finite() && v > 0.0;
    if !good(lam) || !good(ratio) || y.iter().any(|v| !v.is_finite()) {
        return None;
    }
    let (lead, trail) = gap_runs(y);
    let end = y.len() - trail;
    if end < lead + MIN_POINTS {
        return None;
    }
    let live = &y[lead..end];
    let k = live.len() as f64 / LAM_POINTS;
    let fit = mzlab_picchi::arpls::arpls_curve(live, lam * (k * k * k * k), ratio, MAX_FIT_POINTS);
    if fit.iter().any(|v| !v.is_finite()) {
        return None;
    }
    let mut out = vec![*fit.first()?; lead];
    let last = *fit.last()?;
    out.extend(fit);
    out.resize(y.len(), last);
    Some(out)
}

#[cfg(test)]
#[path = "trace_fondo_arpls_tests.rs"]
mod tests;
