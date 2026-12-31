//! `peaks.find_peak` of mzFinder for one trace: smoothing, the peak around a time (or the highest one), noise
//! from the far points, edges, points across the peak, area (linear baseline removed, counts x s), FWHM (s, interpolated at half height) and S/N. Used for the MRM traces.

use crate::peakq_lr::near_idx;

#[path = "peak1d_whole.rs"]
mod whole;
pub use whole::{auto, cut, whole};

/// The peak of a trace.
#[derive(Debug, Clone, Copy)]
pub struct Found {
    pub apex_rt: f64,
    pub height: f64,
    pub area: f64,
    pub fwhm: f64,
    pub snr: f64,
    pub points: usize,
    pub left: f64,
    pub right: f64,
    pub ok: bool,
}

/// Which trace the noise of the S/N is read on: the raw one (default: height over the noise the points really have) or the smoothed one (the
/// old reading, 1.6-1.8 times too high at smoothing 3).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SnrBasis {
    Raw,
    Smoothed,
}

impl SnrBasis {
    /// `"raw"` or `"smoothed"`.
    pub fn parse(s: &str) -> Option<SnrBasis> {
        match s {
            "raw" => Some(SnrBasis::Raw),
            "smoothed" => Some(SnrBasis::Smoothed),
            _ => None,
        }
    }
}

/// The estimator named beside every S/N of this module.
pub const SNR_ESTIMATOR: &str =
    "smoothed height over 1.4826 MAD of the raw trace far from the peak (SD of its spikes when the floor is almost constant)";

fn median(v: &[f64]) -> f64 {
    crate::signal::median_or(v, 0.0)
}

/// 1-2-1 (k = 3) or 1-4-6-4-1 (k = 5) smoothing; the edges keep the weight of the points they have.
pub fn smooth(y: &[f64], k: usize) -> Vec<f64> {
    let n = y.len();
    if k <= 1 || n < k {
        return y.to_vec();
    }
    let mut out = vec![0.0; n];
    if k == 3 {
        out[0] = (2.0 * y[0] + y[1]) / 3.0;
        for i in 1..n - 1 {
            out[i] = ((y[i - 1] + 2.0 * y[i]) + y[i + 1]) / 4.0;
        }
        out[n - 1] = (y[n - 2] + 2.0 * y[n - 1]) / 3.0;
        return out;
    }
    if n < 5 {
        let w = [1.0, 4.0, 6.0, 4.0, 1.0];
        for (i, slot) in out.iter_mut().enumerate() {
            let (mut num, mut den) = (0.0, 0.0);
            for (j, &wj) in w.iter().enumerate() {
                let p = i as isize + j as isize - 2;
                if p >= 0 && (p as usize) < n {
                    num += wj * y[p as usize];
                    den += wj;
                }
            }
            *slot = num / den;
        }
        return out;
    }
    out[0] = ((6.0 * y[0] + 4.0 * y[1]) + y[2]) / 11.0;
    out[1] = (((4.0 * y[0] + 6.0 * y[1]) + 4.0 * y[2]) + y[3]) / 15.0;
    for i in 2..n - 2 {
        out[i] = ((((y[i - 2] + 4.0 * y[i - 1]) + 6.0 * y[i]) + 4.0 * y[i + 1]) + y[i + 2]) / 16.0;
    }
    out[n - 2] = (((y[n - 4] + 4.0 * y[n - 3]) + 6.0 * y[n - 2]) + 4.0 * y[n - 1]) / 15.0;
    out[n - 1] = ((y[n - 3] + 4.0 * y[n - 2]) + 6.0 * y[n - 1]) / 11.0;
    out
}

/// Raw points in a row above the level of the trace that are a peak, not noise, where the noise is read without the MAD.
pub(crate) const PEAK_RUN: usize = 5;
/// The way up and down of one peak is 2 heights; two peaks that touch, or the noise of a small one, make it up to twice that.
const PEAK_TRAVEL: f64 = 4.0;

/// The items outside the peaks of `y`: a run of at least `run` true ones is a peak when the trace goes up and down in it at most `PEAK_TRAVEL` heights
/// in all; a burst of noise goes up and down many times. `up[i]` speaks of the point `i` (`lead` 1) or of the step from `i` to `i + 1` (`lead` 0).
pub(crate) fn outside_peaks(y: &[f64], up: &[bool], run: usize, lead: usize) -> Vec<bool> {
    let mut keep = vec![true; up.len()];
    let mut i = 0;
    for g in up.chunk_by(|a, b| a == b) {
        let end = i + g.len();
        let part = &y[i.saturating_sub(lead)..(end + 1).min(y.len())];
        let travel: f64 = part.windows(2).map(|w| (w[1] - w[0]).abs()).sum();
        let top = part.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let low = part.iter().copied().fold(f64::INFINITY, f64::min);
        if g[0] && g.len() >= run && travel <= PEAK_TRAVEL * (top - low) {
            keep[i..end].fill(false);
        }
        i = end;
    }
    keep
}

/// Baseline and noise of `ys` (the raw trace `y` or its smoothed copy): median and 1.4826 MAD of the points far from the apex (all of them when
/// fewer than 10). Where most points are at the same level (a counting trace that is zero between its peaks) the MAD is 0 and the noise is the SD
/// of the points outside the other peaks of the trace (`PEAK_RUN`): a tall isomer in the channel is signal, it never hides a smaller peak.
fn noise_of(rt: &[f64], ys: &[f64], y: &[f64], ia: usize, rt_tol: f64) -> (f64, f64) {
    let mut far: Vec<usize> = (0..rt.len())
        .filter(|&i| (rt[i] - rt[ia]).abs() > rt_tol.max(0.3))
        .collect();
    if far.len() < 10 {
        far = (0..ys.len()).collect();
    }
    let refv: Vec<f64> = far.iter().map(|&i| ys[i]).collect();
    let base = median(&refv);
    let mad = median(&refv.iter().map(|v| (v - base).abs()).collect::<Vec<_>>());
    let mut noise = 1.4826 * mad;
    if noise == 0.0 {
        let raw: Vec<f64> = far.iter().map(|&i| y[i]).collect();
        let level = median(&raw);
        let up: Vec<bool> = raw.iter().map(|v| *v > level).collect();
        let quiet: Vec<f64> = (refv.iter().zip(outside_peaks(&raw, &up, PEAK_RUN, 1)))
            .filter_map(|(v, keep)| keep.then_some(*v))
            .collect();
        let n = quiet.len().max(1) as f64;
        let m = quiet.iter().sum::<f64>() / n;
        noise = (quiet.iter().map(|v| (v - m).powi(2)).sum::<f64>() / n).sqrt();
    }
    (
        base,
        if noise == 0.0 {
            crate::smallint::least_noise(y)
        } else {
            noise
        },
    )
}

/// Spikes over an almost constant floor that make it a noisy trace, and how many counts over the floor they start.
const SPIKES: usize = 3;
const SPIKE_COUNTS: f64 = 5.0;
/// Minutes around the apex where a stretch over the floor belongs to the peak itself.
const OWN: f64 = 0.1;

/// The noise of a trace with spikes over a floor that moves by less than one count (`noise`): the MAD reads the floor alone there, and a burst of noise had
/// an S/N of thousands. It is the SD of the trace without its peaks: the stretches over the floor at the apex, or with a lobe of `PEAK_RUN` points.
fn burst_noise(rt: &[f64], y: &[f64], ia: usize, noise: f64) -> Option<f64> {
    let count = crate::smallint::least_noise(y);
    if noise >= count {
        return None;
    }
    let floor = median(y) + SPIKE_COUNTS * count;
    let mut quiet = Vec::with_capacity(y.len());
    let (mut spikes, mut end) = (0, 0);
    for g in y.chunk_by(|a, b| (*a > floor) == (*b > floor)) {
        let start = end;
        end += g.len();
        if g[0] > floor {
            let widths = lobes(g, floor);
            let own = rt[start] <= rt[ia] + OWN && rt[end - 1] >= rt[ia] - OWN;
            if own || widths.iter().any(|w| *w >= PEAK_RUN) {
                continue;
            }
            spikes += widths.len();
        }
        quiet.extend_from_slice(g);
    }
    if spikes < SPIKES {
        return None;
    }
    let n = quiet.len() as f64;
    let m = quiet.iter().sum::<f64>() / n;
    Some((quiet.iter().map(|v| (v - m).powi(2)).sum::<f64>() / n).sqrt())
}

/// The points of each lobe of a stretch over `floor`: a new one starts at a valley under half of the lower of its two tops.
fn lobes(y: &[f64], floor: f64) -> Vec<usize> {
    let mut widths = Vec::new();
    let (mut from, mut top, mut valley) = (0, y[0], 0);
    for i in 1..y.len() {
        if y[i] <= y[valley] {
            valley = i;
        } else if y[valley] - floor < 0.5 * (y[i].min(top) - floor) {
            widths.push(valley - from);
            (from, top, valley) = (valley, y[i], i);
        } else if y[i] > top {
            (top, valley) = (y[i], i);
        }
    }
    widths.push(y.len() - from);
    widths
}

/// Edges of the peak: walk down until the signal is under `thr` or goes up again (ripples in the upper half are ignored).
fn edges(ys: &[f64], ia: usize, thr: f64, top: f64, noise: f64) -> (usize, usize) {
    let (mut l, mut r) = (ia, ia);
    while l > 0 && ys[l - 1] > thr && (ys[l - 1] <= ys[l] * 1.05 + noise || ys[l] > top) {
        l -= 1;
    }
    while r + 1 < ys.len() && ys[r + 1] > thr && (ys[r + 1] <= ys[r] * 1.05 + noise || ys[r] > top)
    {
        r += 1;
    }
    (l, r)
}

/// How the edges of a peak are walked: `edges` or `valleys`.
type Walk = fn(&[f64], usize, f64, f64, f64) -> (usize, usize);

/// A climb over the lowest point is a valley from this many times the noise.
const CLIMB: f64 = 4.0;

/// `edges` for a trace with hundreds of points per peak (UV): each point is measured against the lowest one so far, not against the one before. Else a slow
/// climb, small at every point, takes the walk over the next peak, and one step of noise stops it on the flank.
pub(crate) fn valleys(ys: &[f64], ia: usize, thr: f64, top: f64, noise: f64) -> (usize, usize) {
    let walk = |next: &dyn Fn(usize) -> Option<usize>| {
        let (mut i, mut low) = (ia, ia);
        while let Some(j) = next(i).filter(|&j| ys.get(j).is_some_and(|v| *v > thr)) {
            if ys[i] <= top && ys[j] > ys[low] * 1.05 + CLIMB * noise {
                return low;
            }
            i = j;
            if ys[i] <= ys[low] {
                low = i;
            }
        }
        i
    };
    (walk(&|i| i.checked_sub(1)), walk(&|i| Some(i + 1)))
}

/// Contiguous raw scans around the apex above `lim`.
fn points_across(y: &[f64], ia: usize, lim: f64) -> usize {
    let lo = ia.saturating_sub(1);
    let hi = (ia + 1).min(y.len() - 1);
    let mut best = lo;
    for i in lo..=hi {
        if y[i] > y[best] {
            best = i;
        }
    }
    let (mut a, mut b) = (best, best);
    while a > 0 && y[a - 1] >= lim {
        a -= 1;
    }
    while b + 1 < y.len() && y[b + 1] >= lim {
        b += 1;
    }
    b - a + 1
}

/// Area (counts x s) of `y` over `l..=r` above the straight line between its ends.
fn area_of(rt: &[f64], y: &[f64], l: usize, r: usize) -> f64 {
    if r <= l {
        return 0.0;
    }
    let span = (rt[r] - rt[l]).max(1e-9);
    let f = |i: usize| (y[i] - (y[l] + (y[r] - y[l]) * (rt[i] - rt[l]) / span)).max(0.0);
    (l..r)
        .map(|i| 0.5 * (f(i) + f(i + 1)) * (rt[i + 1] - rt[i]))
        .sum::<f64>()
        * 60.0
}

/// The area (counts x s) of a peak found here measured over its edges against `base` (`baseline::integrate`), and the part of the trace under
/// that line; `None` for `Edges`, whose area is the one `find_peak` gives (the line between the edges, clipped at 0).
pub fn area_against(
    rt: &[f64],
    y: &[f64],
    f: &Found,
    base: crate::baseline::Baseline,
) -> Option<(f64, f64)> {
    base.line_at(0.0)?;
    let n = rt.len().min(y.len());
    let (l, r) = (near_idx(&rt[..n], f.left), near_idx(&rt[..n], f.right));
    let z = crate::baseline::floor(&y[..n]);
    let line = |t| base.at(t, z).unwrap_or(0.0);
    let v = crate::baseline::integrate_held(rt, y, l, r, line, base.corner(z));
    Some((v.area * 60.0, v.below * 60.0))
}

/// Time where `ys` crosses `half` between the point `i` (at or above it) and its outer neighbour `o`, by linear interpolation; `rt[i]` when
/// `o` is outside the trace or not below `half` (a point-wise FWHM is 15 % short at 1.5 points per sigma).
fn crossing(rt: &[f64], ys: &[f64], i: usize, o: usize, half: f64) -> f64 {
    match ys.get(o) {
        Some(&yo) if yo < half && ys[i] > yo => {
            rt[i] + (ys[i] - half) / (ys[i] - yo) * (rt[o] - rt[i])
        }
        _ => rt[i],
    }
}

/// FWHM (s) of `ys` between the points `l` and `r`: its first and last crossing of `half`, 0 with fewer than two points over it.
fn width(rt: &[f64], ys: &[f64], (l, r): (usize, usize), half: f64) -> f64 {
    let above: Vec<usize> = (l..=r).filter(|&i| ys[i] >= half).collect();
    match (above.first(), above.last()) {
        (Some(&a), Some(&b)) if above.len() >= 2 => {
            (crossing(rt, ys, b, b + 1, half) - crossing(rt, ys, a, a.wrapping_sub(1), half)) * 60.0
        }
        _ => 0.0,
    }
}

/// `find_peak(rt, y, rt_center, rt_tol, smooth_k, min_points)`; `None` for an empty trace or no point in the window. S/N on the raw trace.
pub fn find_peak(
    rt: &[f64],
    y: &[f64],
    center: Option<f64>,
    rt_tol: f64,
    smooth_k: usize,
    min_points: usize,
) -> Option<Found> {
    find_peak_basis(rt, y, center, rt_tol, smooth_k, min_points, SnrBasis::Raw)
}

/// `find_peak` with the trace the S/N noise is read on chosen; the edges always use the noise of the smoothed trace, so only `snr` differs.
pub fn find_peak_basis(
    rt: &[f64],
    y: &[f64],
    center: Option<f64>,
    rt_tol: f64,
    smooth_k: usize,
    min_points: usize,
    basis: SnrBasis,
) -> Option<Found> {
    let (Some(&a), Some(&b)) = (rt.first(), rt.last()) else {
        return None;
    };
    let span = center.map_or((a, b), |c| (c - rt_tol, c + rt_tol));
    let one = Search {
        t: rt,
        y,
        smooth_k,
        min_points,
        basis,
        walk: edges,
    };
    one.find_in(span, rt_tol)
}

/// Up to `max` peaks of a trace, highest first: the highest of the trace, then the highest of what is left on each side of it; a peak counts with
/// `min_points` points across and S/N ≥ `snr_min`. Resolved peaks of one trace (isomers at one m/z) each come out once.
pub fn peaks(
    t: &[f64],
    y: &[f64],
    smooth_k: usize,
    min_points: usize,
    snr_min: f64,
    max: usize,
) -> Vec<Found> {
    peaks_basis(t, y, smooth_k, min_points, snr_min, max, SnrBasis::Raw)
}

/// `peaks` with the trace the S/N noise is read on chosen (`find_peak_basis`).
pub fn peaks_basis(
    t: &[f64],
    y: &[f64],
    smooth_k: usize,
    min_points: usize,
    snr_min: f64,
    max: usize,
    basis: SnrBasis,
) -> Vec<Found> {
    peaks_counted(t, y, smooth_k, min_points, snr_min, max, basis).0
}

/// The settings of one search over a trace.
pub(crate) struct Search<'a> {
    pub t: &'a [f64],
    pub y: &'a [f64],
    pub smooth_k: usize,
    pub min_points: usize,
    pub basis: SnrBasis,
    pub walk: Walk,
}

impl Search<'_> {
    /// `find_peak_basis` with the apex searched among the points of `lo..=hi`, both ends included as given: `c - tol` rounded above `lo` for a
    /// fifth of the spans `peaks_counted` asked as a centre and a tolerance, so the first or last point of the run was left out and the falling
    /// flank of a peak cut off by the run's start was reported as a peak of its own.
    fn find_in(&self, (lo, hi): (f64, f64), rt_tol: f64) -> Option<Found> {
        let (rt, y) = (self.t, self.y);
        let ymax = y.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        if rt.len() < 3 || rt.len() != y.len() || ymax <= 0.0 {
            return None;
        }
        let ys = smooth(y, self.smooth_k);
        let ia =
            (0..rt.len())
                .filter(|&i| rt[i] >= lo && rt[i] <= hi)
                .fold(None::<usize>, |b, i| match b {
                    Some(j) if ys[j] >= ys[i] => Some(j),
                    _ => Some(i),
                })?;
        if ys[ia] <= 0.0 {
            return None;
        }
        let (base, noise) = noise_of(rt, &ys, y, ia, rt_tol);
        let height = ys[ia] - base;
        let sn_noise = match self.basis {
            SnrBasis::Raw => {
                let noise = noise_of(rt, y, y, ia, rt_tol).1;
                noise.max(burst_noise(rt, y, ia, noise).unwrap_or(0.0))
            }
            SnrBasis::Smoothed => noise,
        };
        let thr = base + (0.01 * height).max(noise);
        let (l, r) = (self.walk)(&ys, ia, thr, base + 0.5 * height, noise);
        let points = points_across(y, ia, base + 0.05 * height);
        let half = base + height / 2.0;
        let fwhm = width(rt, &ys, (l, r), half);
        Some(Found {
            apex_rt: rt[ia],
            height,
            area: area_of(rt, y, l, r),
            fwhm,
            snr: height / sn_noise,
            points,
            left: rt[l],
            right: rt[r],
            ok: points >= self.min_points,
        })
    }

    /// The best candidate inside the span `lo..hi` with the span (`None`: nothing there). It depends on the span alone, so it is read once per span;
    /// out of line so the `.wasm` carries one copy of `find_in` for the three places that ask.
    #[inline(never)]
    fn candidate(&self, lo: f64, hi: f64) -> Option<(f64, f64, Found)> {
        self.find_in((lo, hi), (hi - lo) / 2.0).map(|f| (lo, hi, f))
    }
}

/// `peaks_basis` and the number of spikes skipped: candidates with S/N of at least `snr_min` but fewer than `min_points` points across (a detector
/// glitch, an electrospray spike). A candidate without the points cuts away only its own extent, so the peaks on its two sides are still found;
/// one with the points but an S/N under the minimum is the highest of what is left, so the rest of its span is noise and leaves the search with it
/// (cutting every noise bump one by one took 14 s on 7200 points). A low S/N one is not counted, nor is the flank of a peak already taken.
pub fn peaks_counted(
    t: &[f64],
    y: &[f64],
    smooth_k: usize,
    min_points: usize,
    snr_min: f64,
    max: usize,
    basis: SnrBasis,
) -> (Vec<Found>, usize) {
    let one = Search {
        t,
        y,
        smooth_k,
        min_points,
        basis,
        walk: edges,
    };
    counted(&one, snr_min, max)
}

/// `peaks_counted` with the settings of `one`.
pub(crate) fn counted(one: &Search, snr_min: f64, max: usize) -> (Vec<Found>, usize) {
    let t = one.t;
    let (Some(&a), Some(&b)) = (t.first(), t.last()) else {
        return (Vec::new(), 0);
    };
    let candidate = |lo: f64, hi: f64| one.candidate(lo, hi);
    let (mut spans, mut out, mut skipped) = (Vec::from_iter(candidate(a, b)), Vec::new(), 0);
    while out.len() < max && !spans.is_empty() {
        let mut best = 0;
        for (i, (_, _, f)) in spans.iter().enumerate() {
            if f.height > spans[best].2.height {
                best = i;
            }
        }
        let (lo, hi, f) = spans.remove(best);
        // an apex on the first or last point of its span is the flank of a peak already taken (or cut off by the end of the trace): cut it away, not counted
        let mut inside = t.iter().filter(|t| **t >= lo && **t <= hi);
        let ends = (inside.clone().next(), inside.next_back());
        let flank = ends.0 == Some(&f.apex_rt) || ends.1 == Some(&f.apex_rt);
        let rejected = !f.ok || f.snr < snr_min;
        let spike = !f.ok && f.snr >= snr_min;
        if f.ok && f.snr < snr_min {
            continue;
        }
        // the extent of the candidate leaves the search, accepted or not (it holds at least its apex point, so every round ends a point shorter)
        let (l, r) = (f.left.min(f.apex_rt), f.right.max(f.apex_rt));
        let eps = 1e-9;
        if l - eps > lo {
            spans.extend(candidate(lo, l - eps));
        }
        if r + eps < hi {
            spans.extend(candidate(r + eps, hi));
        }
        if !flank {
            if !rejected {
                out.push(f);
            } else if spike {
                skipped += 1;
            }
        }
    }
    (out, skipped)
}
