//! Quality measures of an integrated peak and a second way of finding peaks ("prominence + local minimum"), next to the CWT of `peaks`.
//!
//! Reference: MassCube (Yu et al., Nat. Commun. 2025, doi 10.1038/s41467-025-60640-5): peaks are the local maxima of a slightly smoothed
//! trace that stand out by their prominence, the limits sit at the valleys between neighbours, areas are summed on the raw signal. A CWT
//! with ridge lines tends to merge two peaks that overlap; this one separates them wherever the trace has a valley. The measures are
//! numbers to discuss the quality of an integration: they never say "good" or "bad".
//! Everything is O(n) in the points of the peak (the detector is O(n log n) at most in the trace).

/// The peak measures of the page (`qualita.js`): one body for the site `.wasm` and the app `rpc` op `peaks`.
pub mod page_kernels;
pub mod page_kernels_text;
/// The chromatographic candidates of a small XIC (lens and map): CWT peaks a real elution supports.
pub mod candidates;
pub mod local_evidence;

use crate::peaks::{noise_level, parabola_height, savgol, Peak};

/// Measures of one peak between the limits `lo..=hi` of the raw trace.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Quality {
    /// Pearson correlation (-1..1) between the peak and a Gaussian with its apex and its full width at half maximum.
    pub gaussian: f64,
    /// Width of the right half over the width of the left half, both measured at 10 % of the height (1 = symmetric). `None` when the trace
    /// does not come down to 10 % inside the limits.
    pub asymmetry: Option<f64>,
    /// Turning points beyond the apex (changes of direction of the steps larger than the noise) over the points of the peak: 0 = a clean
    /// bell, towards 1 = the trace zigzags.
    pub noise_score: f64,
}

/// The straight baseline between the first and the last point of the limits, at index `i`.
fn base_at(rt: &[f64], y: &[f64], lo: usize, hi: usize, i: usize) -> f64 {
    let span = rt[hi] - rt[lo];
    if span <= 0.0 {
        return y[lo];
    }
    y[lo] + (y[hi] - y[lo]) * (rt[i] - rt[lo]) / span
}

/// Time at which `c` (the baseline-corrected trace) crosses `level` going from `from` towards `to` (indices, either direction), or `None`.
fn crossing(rt: &[f64], c: &[f64], level: f64, from: usize, to: usize) -> Option<f64> {
    let mut i = from;
    while i != to {
        let j = if to > from { i + 1 } else { i - 1 };
        if c[j] <= level {
            let (a, b) = (c[i] - level, c[i] - c[j]);
            let f = if b > 0.0 { a / b } else { 0.0 };
            return Some(rt[i] + (rt[j] - rt[i]) * f);
        }
        i = j;
    }
    None
}

/// Right half over left half of the baseline-corrected peak `c` (apex `k`, height `h`) at 10 % of the height; `None` when a side does not come
/// down to it inside the limits.
fn asym_at(t: &[f64], c: &[f64], k: usize, h: f64) -> Option<f64> {
    match (crossing(t, c, 0.1 * h, k, 0), crossing(t, c, 0.1 * h, k, c.len() - 1)) {
        (Some(a), Some(b)) if t[k] - a > 0.0 => Some((b - t[k]) / (t[k] - a)),
        _ => None,
    }
}

/// `quality(..).asymmetry` alone, for a caller that needs no Gaussian fit (`shape_gates::span_checks`: it keeps the `.wasm` of `chrom.transitions`
/// small).
pub fn asymmetry(rt: &[f64], y: &[f64], lo: usize, hi: usize) -> Option<f64> {
    let n = y.len().min(rt.len());
    if n < 3 || lo >= hi || hi >= n {
        return None;
    }
    let c: Vec<f64> = (lo..=hi).map(|i| y[i] - base_at(rt, y, lo, hi, i)).collect();
    let k = (0..c.len()).fold(0, |k, j| if c[j] > c[k] { j } else { k });
    (c[k] > 0.0).then(|| asym_at(&rt[lo..=hi], &c, k, c[k])).flatten()
}

/// Quality measures of the peak between `lo` and `hi` (inclusive) of the raw trace `y` at times `rt`.
/// `noise` is the noise of the whole trace (`peaks::noise_level`); 0 = take it from the points of the peak.
pub fn quality(rt: &[f64], y: &[f64], lo: usize, hi: usize, noise: f64) -> Quality {
    let n = y.len().min(rt.len());
    if n < 3 || lo >= hi || hi >= n {
        return Quality { gaussian: 0.0, asymmetry: None, noise_score: 0.0 };
    }
    let c: Vec<f64> = (lo..=hi).map(|i| y[i] - base_at(rt, y, lo, hi, i)).collect();
    let t = &rt[lo..=hi];
    let m = c.len();
    let mut k = 0;
    for j in 0..m {
        if c[j] > c[k] {
            k = j;
        }
    }
    let h = c[k];
    if h <= 0.0 {
        return Quality { gaussian: 0.0, asymmetry: None, noise_score: 0.0 };
    }
    // full width at half maximum; a side that does not come down inside the limits counts as its mirror image
    let (l, r) = (crossing(t, &c, h / 2.0, k, 0), crossing(t, &c, h / 2.0, k, m - 1));
    let fwhm = match (l, r) {
        (Some(a), Some(b)) => b - a,
        (Some(a), None) => 2.0 * (t[k] - a),
        (None, Some(b)) => 2.0 * (b - t[k]),
        (None, None) => t[m - 1] - t[0],
    };
    let sigma = (fwhm / 2.354_820_045).max((t[m - 1] - t[0]) * 1e-6).max(1e-12);
    let g: Vec<f64> = t.iter().map(|x| h * libm::exp(-((x - t[k]).powi(2)) / (2.0 * sigma * sigma))).collect();
    let (mc, mg) = (c.iter().sum::<f64>() / m as f64, g.iter().sum::<f64>() / m as f64);
    let (mut sxy, mut sxx, mut syy) = (0.0, 0.0, 0.0);
    for j in 0..m {
        let (a, b) = (c[j] - mc, g[j] - mg);
        sxy += a * b;
        sxx += a * a;
        syy += b * b;
    }
    let gaussian = if sxx > 0.0 && syy > 0.0 { (sxy / (sxx * syy).sqrt()).clamp(-1.0, 1.0) } else { 0.0 };
    let asymmetry = asym_at(t, &c, k, h);
    // turning points: steps smaller than the noise do not change the direction
    let sigma_n = if noise > 0.0 { noise } else { noise_level(&y[lo..=hi]) };
    let (mut dir, mut turns) = (0i8, 0usize);
    for j in 1..m {
        let d = y[lo + j] - y[lo + j - 1];
        if d.abs() <= sigma_n {
            continue;
        }
        let s = if d > 0.0 { 1 } else { -1 };
        if dir != 0 && s != dir {
            turns += 1;
        }
        dir = s;
    }
    let noise_score = (turns.saturating_sub(1)) as f64 / (m - 2).max(1) as f64;
    Quality { gaussian, asymmetry, noise_score }
}

/// How wide a peak is at half its height, the numbers a shape gate judges: the scans in an unbroken run around the apex at or over half the
/// baseline-corrected height, and the full width at half maximum in the unit of `rt` (a side that does not come down inside the limits counts as
/// its mirror image, as in `quality`). `(0, 0.0)` when the limits hold no peak.
pub fn half_width(rt: &[f64], y: &[f64], lo: usize, hi: usize) -> (usize, f64) {
    let n = y.len().min(rt.len());
    if n < 3 || lo >= hi || hi >= n {
        return (0, 0.0);
    }
    let c: Vec<f64> = (lo..=hi)
        .map(|i| y[i] - base_at(rt, y, lo, hi, i))
        .collect();
    let t = &rt[lo..=hi];
    let m = c.len();
    let k = (0..m).fold(0, |k, j| if c[j] > c[k] { j } else { k });
    let h = c[k];
    if h <= 0.0 {
        return (0, 0.0);
    }
    let (mut a, mut b) = (k, k);
    while a > 0 && c[a - 1] >= h / 2.0 {
        a -= 1;
    }
    while b + 1 < m && c[b + 1] >= h / 2.0 {
        b += 1;
    }
    let fwhm = match (
        crossing(t, &c, h / 2.0, k, 0),
        crossing(t, &c, h / 2.0, k, m - 1),
    ) {
        (Some(l), Some(r)) => r - l,
        (Some(l), None) => 2.0 * (t[k] - l),
        (None, Some(r)) => 2.0 * (r - t[k]),
        (None, None) => t[m - 1] - t[0],
    };
    (b - a + 1, fwhm)
}

/// Half width (points) of the window that measures the scatter of the raw points around a maximum.
const LOCAL_NOISE_HALF: usize = 4;

#[derive(Debug, Clone, Copy)]
pub struct ProminenceParams {
    /// A peak must stand out of its valleys by at least `snr` times the noise.
    pub snr: f64,
    /// ... and by at least this fraction of the highest point of the trace.
    pub rel_prominence: f64,
    pub min_scans: usize,
    /// The outer limits stop where the trace falls below this fraction of the apex (0.001; the old 0.05 left 12 % of a clean Gaussian out of its area).
    pub frac: f64,
    /// Window of the light Savitzky-Golay smoothing used to find the maxima (odd).
    pub smooth: usize,
    /// ... and by at least this many times the scatter of the raw points around the smoothed ones near the maximum (counting noise grows
    /// with the height), so that a ripple on the top or the shoulder of one peak is not a peak of its own; 0 = off.
    pub local_snr: f64,
}

impl Default for ProminenceParams {
    fn default() -> Self {
        ProminenceParams { snr: 5.0, rel_prominence: 0.01, min_scans: 3, frac: 0.001, smooth: 5, local_snr: 0.0 }
    }
}

/// For every point, the lowest value from it to the nearest strictly higher point on its left (`rev` = false) or right, ends included; one pass
/// with a stack, the same minima as walking out from each point.
pub(crate) fn reach_min(ys: &[f64], rev: bool) -> Vec<f64> {
    let n = ys.len();
    let mut out = vec![0.0; n];
    let mut stack: Vec<(f64, f64)> = Vec::new();
    for t in 0..n {
        let i = if rev { n - 1 - t } else { t };
        let mut m = ys[i];
        while let Some(&(v, vm)) = stack.last() {
            if v > ys[i] {
                break;
            }
            m = m.min(vm);
            stack.pop();
        }
        out[i] = m;
        stack.push((ys[i], m));
    }
    out
}

/// Peaks of the trace by prominence and local minima, sorted by decreasing height. `Peak.snr` = prominence over the noise; `Peak.area` is
/// summed on the RAW signal above the straight line between the two limits (trapezoid, RT in minutes); a limit shared with the next peak is
/// a valley and counts as a drop line down to the level of the other limit.
pub fn detect_prominence(rt: &[f64], y: &[f64], p: ProminenceParams) -> Vec<Peak> {
    detect_above(rt, y, p, 0.0)
}

/// `detect_prominence` with the maxima searched, and their heights judged, above the level `zero` (0 or less).
pub(crate) fn detect_above(rt: &[f64], y: &[f64], p: ProminenceParams, zero: f64) -> Vec<Peak> {
    let n = y.len().min(rt.len());
    if n < 7 || !y.iter().any(|&v| v > zero) {
        return Vec::new();
    }
    let ys: Vec<f64> = savgol(&y[..n], p.smooth, 2).into_iter().map(|v| (v - zero).max(0.0)).collect();
    let noise = noise_level(&y[..n]).max(1e-9);
    // local maxima and their prominence
    let (left_min, right_min) = (reach_min(&ys, false), reach_min(&ys, true));
    // under zero the highest point says little (one deep dip lifts it all): the tallest peak is the measure there
    let top = if zero < 0.0 {
        (0..n).map(|j| ys[j] - left_min[j].max(right_min[j])).fold(0.0, f64::max)
    } else {
        ys.iter().copied().fold(0.0, f64::max)
    };
    let need = (p.snr * noise).max(p.rel_prominence * top);
    let mut cand: Vec<(usize, f64)> = Vec::new();
    for j in 1..n - 1 {
        if !(ys[j] > ys[j - 1] && ys[j] >= ys[j + 1] && ys[j] > 0.0) {
            continue;
        }
        // lowest point between the apex and the next higher point on each side (or the trace end)
        let (left, rm) = (left_min[j], right_min[j]);
        let prom = ys[j] - left.max(rm);
        if prom < need {
            continue;
        }
        if p.local_snr <= 0.0 {
            cand.push((j, prom));
            continue;
        }
        let (a, b) = (j.saturating_sub(LOCAL_NOISE_HALF), (j + LOCAL_NOISE_HALF + 1).min(n));
        let local = ((a..b).map(|i| (y[i] - zero - ys[i]).powi(2)).sum::<f64>() / (b - a) as f64).sqrt();
        if prom >= p.local_snr * local {
            cand.push((j, prom));
        }
    }
    let mut out = Vec::new();
    for (idx, &(apex, prom)) in cand.iter().enumerate() {
        let h = ys[apex];
        let mut lo = apex;
        let left_stop = if idx > 0 { Some(valley(&ys, cand[idx - 1].0, apex)) } else { None };
        while lo > 0 && ys[lo - 1] > p.frac * h && ys[lo - 1] <= ys[lo] + 1e-12 && left_stop.is_none_or(|v| lo > v) {
            lo -= 1;
        }
        if let Some(v) = left_stop {
            lo = lo.max(v);
        }
        let mut hi = apex;
        let right_stop = if idx + 1 < cand.len() { Some(valley(&ys, apex, cand[idx + 1].0)) } else { None };
        while hi < n - 1 && ys[hi + 1] > p.frac * h && ys[hi + 1] <= ys[hi] + 1e-12 && right_stop.is_none_or(|v| hi < v) {
            hi += 1;
        }
        if let Some(v) = right_stop {
            hi = hi.min(v);
        }
        let (lo2, hi2) = (lo, hi);
        if hi2 - lo2 + 1 < p.min_scans {
            continue;
        }
        // a limit that IS the valley shared with a neighbour (not merely next to one) sits on a valley, not on the baseline: the baseline there is a vertical drop to the level of the other limit
        let (mut yl, mut yh) = (y[lo2], y[hi2]);
        match (left_stop == Some(lo2), right_stop == Some(hi2)) {
            (true, false) => yl = yh,
            (false, true) => yh = yl,
            (true, true) => {
                yl = yl.min(yh);
                yh = yl;
            }
            _ => {}
        }
        let span = rt[hi2] - rt[lo2];
        let seg: Vec<f64> = (lo2..=hi2)
            .map(|i| (y[i] - if span > 0.0 { yl + (yh - yl) * (rt[i] - rt[lo2]) / span } else { yl }).max(0.0))
            .collect();
        let area = (1..seg.len()).map(|i| (seg[i] + seg[i - 1]) / 2.0 * (rt[lo2 + i] - rt[lo2 + i - 1])).sum();
        out.push(Peak { apex_i: apex, height: parabola_height(rt, &ys, apex) + zero, area, lo: lo2, hi: hi2, n_scans: hi2 - lo2 + 1, snr: prom / noise });
    }
    crate::sortc::by(&mut out, |a, b| crate::sortc::desc_nan_last(a.height, b.height));
    out
}

/// Index of the lowest point of `ys` strictly between the apexes `a` and `b` (the first one on a tie).
fn valley(ys: &[f64], a: usize, b: usize) -> usize {
    let mut v = a + 1;
    for i in a + 1..b {
        if ys[i] < ys[v] {
            v = i;
        }
    }
    v
}

#[cfg(test)]
#[path = "peakq_tests.rs"]
mod tests;
