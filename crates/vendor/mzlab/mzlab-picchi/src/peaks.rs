//! Peak picking on one trace: a line-by-line port of `ionfamily.detect_peaks` of the Python engine
//! (AsLS/SNIP baseline, Savitzky-Golay, CWT with Ricker wavelets, ridge lines, limits at 5% of the apex).
//! The Python engine is the reference: any difference in the limits is a difference of logic, not of tolerance.

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Peak {
    pub apex_i: usize,
    /// Height of the parabola through the apex (on the smoothed trace).
    pub height: f64,
    /// Area of the baseline-corrected trace between the limits (trapezoid, RT in minutes).
    pub area: f64,
    pub lo: usize,
    pub hi: usize,
    pub n_scans: usize,
    pub snr: f64,
}

pub const MIN_SCANS_RELIABLE: usize = 6;

use crate::signal::{
    asls_baseline, asls_baseline_tall, cwt_ricker, interp, median_in, snip_baseline, solve3,
};
pub use crate::signal::{noise_level, savgol};

/// The quadratic fit over `i ± 2` of `_parabola_apex`, on the stack: the points relative to the apex time, the normal matrix, the coefficients and the
/// apex of the parabola clamped to the points.
pub struct Quad {
    pub xs: [f64; 5],
    pub len: usize,
    pub ata: [f64; 9],
    pub c: [f64; 3],
    pub xa: f64,
    pub height: f64,
}

/// What the fit around an index gives.
pub enum Fit {
    /// Fewer than 3 points in the window.
    Short,
    /// Singular normal matrix or a parabola that does not close downwards.
    Flat,
    Peak(Quad),
}

/// `_parabola_apex(rt, y, i)` up to the apex: the least squares parabola over `i ± 2`.
pub fn quad_fit(rt: &[f64], y: &[f64], i: usize) -> Fit {
    let n = y.len();
    let a = i.saturating_sub(2);
    let b = (i + 3).min(n);
    if b - a < 3 {
        return Fit::Short;
    }
    let len = b - a;
    let mut xs = [0.0; 5];
    for (x, t) in xs.iter_mut().zip(&rt[a..b]) {
        *x = t - rt[i];
    }
    // ata[j][k] is the sum of x^(j+k): the five power sums, each added up in point order, fill the nine entries
    let mut m = [0.0; 5];
    let mut aty = [0.0; 3];
    for (x, &yy) in xs[..len].iter().zip(&y[a..b]) {
        // explicit products, not `powi(j)`: a runtime exponent goes through the platform's routine, and the 3 x 3 solve amplifies its last bit (Windows native vs wasm)
        let (x2, x3) = (x * x, x * x * x);
        let pw = [1.0, *x, x2, x3, x2 * x2];
        for (mj, p) in m.iter_mut().zip(pw) {
            *mj += p;
        }
        for (j, t) in aty.iter_mut().enumerate() {
            *t += pw[j] * yy;
        }
    }
    let ata = [m[0], m[1], m[2], m[1], m[2], m[3], m[2], m[3], m[4]];
    let Some(c) = solve3(ata, aty) else {
        return Fit::Flat;
    };
    if c[2] >= 0.0 {
        return Fit::Flat;
    }
    let xa = (-c[1] / (2.0 * c[2])).clamp(xs[0], xs[len - 1]);
    let height = c[0] + c[1] * xa + c[2] * xa * xa;
    Fit::Peak(Quad {
        xs,
        len,
        ata,
        c,
        xa,
        height,
    })
}

/// Height of the quadratic fit around index `i` (the second moment is not needed here), as `_parabola_apex`.
pub fn parabola_height(rt: &[f64], y: &[f64], i: usize) -> f64 {
    match quad_fit(rt, y, i) {
        Fit::Peak(q) => q.height,
        _ => y[i],
    }
}

/// Trapezoid area of `y.max(0)` over `x` between the indices `lo` and `hi` (inclusive), the terms summed in order.
fn trapz_pos(y: &[f64], x: &[f64], lo: usize, hi: usize) -> f64 {
    (lo + 1..=hi)
        .map(|i| (y[i].max(0.0) + y[i - 1].max(0.0)) / 2.0 * (x[i] - x[i - 1]))
        .sum()
}

struct Ridge {
    pos: Vec<usize>,
    val: Vec<f64>,
    scale: Vec<usize>,
    last_scale: usize,
}

#[derive(Debug, Clone, Copy)]
pub struct Params {
    pub snr: f64,
    pub min_scans: usize,
    pub frac: f64,
    pub smooth: usize,
    /// true = AsLS baseline (default), false = SNIP.
    pub asls: bool,
    /// true (default): the AsLS lambda and the widest wavelet follow the width of the tallest peak in points (`width_scale`); false = the fixed
    /// lambda 1e5 and widths up to 12 of the Python engine, which cut a peak wider than about 5 points of sigma.
    pub scale_to_width: bool,
}

impl Default for Params {
    fn default() -> Self {
        Params {
            snr: 5.0,
            min_scans: 3,
            frac: 0.05,
            smooth: 5,
            asls: true,
            scale_to_width: true,
        }
    }
}

/// Result of the peak picking with the intermediate traces (`ionfamily.detect_peaks` returns them too).
#[derive(Debug, Clone, Default)]
pub struct Detection {
    /// Baseline-corrected trace (not clipped).
    pub yc: Vec<f64>,
    /// Smoothed, non-negative corrected trace.
    pub ys: Vec<f64>,
    pub noise: f64,
    pub peaks: Vec<Peak>,
}

/// Peaks of the trace (rt in minutes, y), sorted by decreasing height like the Python engine.
pub fn detect_peaks(rt: &[f64], y: &[f64], params: Params) -> Vec<Peak> {
    detect_full(rt, y, params).peaks
}

/// `detect_peaks` with the corrected and smoothed traces and the noise level.
/// `unique(round(geomspace(1, max(3, min(n/6, 12)), 7), 2))`: the widths of the wavelet scales.
fn scale_widths(n: usize, k: f64) -> Vec<f64> {
    let stop = (n as f64 / 6.0).min(12.0 * k).max(3.0);
    let mut widths: Vec<f64> = (0..7)
        .map(|i| {
            let g = if i == 0 {
                1.0
            } else if i == 6 {
                stop
            } else {
                libm::exp(libm::log(stop) * i as f64 / 6.0)
            };
            (g * 100.0).round_ties_even() / 100.0
        })
        .collect();
    widths.dedup();
    widths
}

/// Ridge lines over the scales: the local maxima of each scale joined when they stay close, with the value over the noise of their scale
/// (`noise` where it is known, else the spread of the coefficients).
fn ridge_lines(c: &[Vec<f64>], widths: &[f64], noise: Option<f64>) -> Vec<Ridge> {
    let (nw, n) = (widths.len(), c[0].len());
    let peaks_per_scale: Vec<Vec<usize>> = (0..nw)
        .map(|i| {
            (1..n - 1)
                .filter(|&j| c[i][j] > c[i][j - 1] && c[i][j] >= c[i][j + 1] && c[i][j] > 0.0)
                .collect()
        })
        .collect();
    // one buffer for the two medians of every scale
    let mut scratch = Vec::new();
    let scale_noise: Vec<f64> = (0..nw)
        .map(|i| {
            if let Some(noise) = noise {
                return noise;
            }
            let m = median_in(c[i].iter().copied(), &mut scratch);
            (median_in(c[i].iter().map(|v| (v - m).abs()), &mut scratch) * 1.4826).max(1e-12)
        })
        .collect();
    let mut ridges: Vec<Ridge> = Vec::new();
    // (last position, ridge) of the ridges that can still be joined at the scale being read, by position
    let mut open: Vec<(usize, usize)> = Vec::new();
    for (i, mx) in peaks_per_scale.iter().enumerate() {
        open.clear();
        open.extend(ridges.iter().enumerate().filter_map(|(k, r)| {
            if r.last_scale + 1 == i || r.last_scale + 2 == i {
                Some((*r.pos.last().unwrap(), k))
            } else {
                None
            }
        }));
        crate::sortc::by(&mut open, |a, b| a.cmp(b));
        let reach = (widths[i] / 2.0).max(1.0);
        // positions are integers: the bisection takes a margin of one, the exact test below decides
        let margin = reach.ceil() as usize + 1;
        for &pos in mx {
            let from = open.partition_point(|&(last, _)| last < pos.saturating_sub(margin));
            // the first ridge, in creation order, that is close enough and has not taken a position of this scale yet
            let hit = open[from..]
                .iter()
                .take_while(|&&(last, _)| last <= pos + margin)
                .filter(|&&(last, k)| {
                    ridges[k].last_scale != i && (last as f64 - pos as f64).abs() <= reach
                })
                .map(|&(_, k)| k)
                .min();
            if let Some(k) = hit {
                let r = &mut ridges[k];
                r.pos.push(pos);
                r.val.push(c[i][pos] / scale_noise[i]);
                r.scale.push(i);
                r.last_scale = i;
            } else {
                ridges.push(Ridge {
                    pos: vec![pos],
                    val: vec![c[i][pos] / scale_noise[i]],
                    scale: vec![i],
                    last_scale: i,
                });
            }
        }
    }
    ridges
}

/// The apexes `(index, ridge SNR, width)` that the ridges support, in order of position.
fn ridge_apexes(
    ridges: &[Ridge],
    widths: &[f64],
    ys: &[f64],
    noise: f64,
    snr: f64,
) -> Vec<(usize, f64, f64)> {
    let n = ys.len();
    let mut found: Vec<(usize, f64, f64)> = Vec::new();
    let mut taken: Vec<usize> = Vec::new();
    for r in ridges {
        if r.pos.len() < 3 {
            continue;
        }
        let mut k = 0;
        for (j, v) in r.val.iter().enumerate() {
            if *v > r.val[k] {
                k = j;
            }
        }
        if r.val[k] < snr {
            continue;
        }
        let w = widths[r.scale[k]];
        let c0 = r.pos[k] as f64;
        let a = ((c0 - w).trunc().max(0.0)) as usize;
        let b = (((c0 + w).trunc() + 1.0).max(0.0) as usize).min(n);
        let mut apex = a;
        for j in a..b {
            if ys[j] > ys[apex] {
                apex = j;
            }
        }
        if ys[apex] < snr * noise {
            continue;
        }
        if taken
            .iter()
            .any(|&t| (apex as f64 - t as f64).abs() <= (w / 2.0).max(1.0))
        {
            continue;
        }
        taken.push(apex);
        found.push((apex, r.val[k], w));
    }
    crate::sortc::by(&mut found, |a, b| {
        a.0.cmp(&b.0).then(crate::sortc::asc_nan_last(a.1, b.1))
    });
    found
}

/// The last index of the walk down from the apex along `path`: it stops under `floor` and at a valley, which is a rise over the lowest point met;
/// in the upper half of the peak, flat at its top, a rise of `ripple` is none.
fn border(
    ys: &[f64],
    apex: usize,
    path: impl Iterator<Item = usize>,
    floor: f64,
    ripple: f64,
) -> usize {
    let mut low = apex;
    for j in path {
        let rise = if ys[low] > ys[apex] / 2.0 {
            ripple
        } else {
            0.0
        };
        if ys[j] <= floor || ys[j] > ys[low] + rise + 1e-12 {
            break;
        }
        if ys[j] <= ys[low] + 1e-12 {
            low = j;
        }
    }
    low
}

/// Borders, area and height of each apex; the peaks with fewer scans than `min_scans` are dropped; by decreasing height.
fn peaks_of(
    found: Vec<(usize, f64, f64)>,
    rt: &[f64],
    yc: &[f64],
    ys: &[f64],
    noise: f64,
    params: &Params,
) -> Vec<Peak> {
    let n = ys.len();
    let mut peaks: Vec<Peak> = Vec::new();
    for (apex, rsn, _w) in found {
        let h = ys[apex];
        let floor = params.frac * h;
        // the ripple of the noise on a peak of many points is not a valley (the Python engine stops there); where peaks fill the run the noise is
        // overestimated, so a quarter of the height always is one
        let ripple = if params.scale_to_width {
            (5.0 * noise).min(h / 4.0)
        } else {
            0.0
        };
        let lo = border(ys, apex, (0..apex).rev(), floor, ripple);
        let hi = border(ys, apex, apex + 1..n, floor, ripple);
        let lo2 = lo.saturating_sub(1);
        let hi2 = (hi + 1).min(n - 1);
        let hh = parabola_height(rt, ys, apex);
        let area = trapz_pos(yc, rt, lo2, hi2);
        let ns = hi2 - lo2 + 1;
        if ns < params.min_scans {
            continue;
        }
        // two apexes with only ripple between them are one peak: the taller stays
        if let Some(q) = peaks
            .last()
            .filter(|q| ripple > 0.0 && q.hi >= apex && lo2 <= q.apex_i)
        {
            if q.height >= hh {
                continue;
            }
            peaks.pop();
        }
        peaks.push(Peak {
            apex_i: apex,
            height: hh,
            area,
            lo: lo2,
            hi: hi2,
            n_scans: ns,
            snr: rsn,
        });
    }
    crate::sortc::by(&mut peaks, |a, b| {
        crate::sortc::desc_nan_last(a.height, b.height)
    });
    peaks
}

/// How many times wider than the 3 points of sigma the fixed lambda and widths were tuned on the tallest peak of `y` is (1 = not wider): the
/// half-height width of the smoothed trace above its median, over 2.355 sigma. The AsLS lambda grows with its 4th power (Eilers and Boelens
/// 2005: lambda scales with the 4th power of the sampling density) and the widest wavelet with the factor itself.
pub fn width_scale(y: &[f64]) -> f64 {
    let ys = savgol(y, 5, 2);
    let med = median_in(ys.iter().copied(), &mut Vec::new());
    let Some(apex) = (0..ys.len()).max_by(|&a, &b| ys[a].total_cmp(&ys[b])) else {
        return 1.0;
    };
    let half = (ys[apex] + med) / 2.0;
    let (mut lo, mut hi) = (apex, apex);
    while lo > 0 && ys[lo - 1] > half {
        lo -= 1;
    }
    while hi + 1 < ys.len() && ys[hi + 1] > half {
        hi += 1;
    }
    let sigma = (hi - lo + 1) as f64 / 2.355;
    (sigma / 3.0).max(1.0)
}

pub fn detect_full(rt: &[f64], y: &[f64], params: Params) -> Detection {
    let n = y.len();
    if n < 7 || !y.iter().any(|&v| v > 0.0) {
        return Detection::default();
    }
    if params.scale_to_width && rt.len() == n {
        let g = group_of(y);
        if g > 1 {
            // where peaks fill the run their flanks pass for noise, more so with fewer points each: a search that finds none is done again on every point
            let d = detect_grouped(rt, y, params, g);
            if !d.peaks.is_empty() {
                return d;
            }
        }
    }
    search(rt, y, params)
}

/// The search on the points as they are.
fn search(rt: &[f64], y: &[f64], params: Params) -> Detection {
    let n = y.len();
    if n < 7 || !y.iter().any(|&v| v > 0.0) {
        return Detection::default();
    }
    let k = if params.scale_to_width {
        width_scale(y)
    } else {
        1.0
    };
    let base = if params.asls {
        asls_baseline(y, 1e5 * k.powi(4), 0.01, 10, 160)
    } else {
        snip_baseline(y, 20)
    };
    let yc: Vec<f64> = (0..n).map(|i| y[i] - base[i]).collect();
    let ys: Vec<f64> = savgol(&yc, params.smooth, 2)
        .into_iter()
        .map(|v| v.max(0.0))
        .collect();
    let noise = noise_level(&yc).max(1e-9);
    let widths = scale_widths(n, k);
    let c = cwt_ricker(&ys, &widths);
    let ridges = ridge_lines(&c, &widths, None);
    let found = ridge_apexes(&ridges, &widths, &ys, noise, params.snr);
    let peaks = peaks_of(found, rt, &yc, &ys, noise, &params);
    if params.scale_to_width
        && let Some(d) = search_full_run(rt, y, &params, k, &peaks)
    {
        return d;
    }
    Detection {
        yc,
        ys,
        noise,
        peaks,
    }
}

/// The noise of a run full of peaks.
#[path = "peaks_crowded.rs"]
mod crowded;
use crowded::search_full_run;

/// The averaging of a dense trace before the search.
#[path = "peaks_group.rs"]
mod group;
pub use group::detect_beside_bands;
use group::{detect_grouped, group_of};

#[cfg(test)]
#[path = "peaks_tests.rs"]
mod tests;
