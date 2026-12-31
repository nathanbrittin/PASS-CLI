//! A trace read fast has hundreds of points per peak: neighbours are averaged before the search of `peaks.rs`, and the peaks found go back to the
//! points of the trace. `group_of` chooses how many for the general search, `detect_beside_bands` for the narrow peaks of a UV trace.

use super::*;

/// Points a trace keeps at least when neighbours are averaged before the search.
const DENSE: usize = 500;
/// Under this many points the narrowest peak decides alone: the search at full density still finds the peaks, it only loses a part of the wide ones.
const SHORT: usize = 7_500;
/// The fewest points worth averaging: under 3 the search at full density still follows the peaks.
const PAYS: usize = 3;

/// How many neighbouring points `detect_full` averages into one: a run read fast has hundreds of points per peak, and then the borders stop at the
/// ripple of the noise, the baseline of a long trace climbs the peaks and the wavelets take a time that grows with the square of the points.
/// The narrow peaks keep 3 points of sigma, so a long run of peaks of a few points is searched as it is (1). Two peaks narrower than all the others
/// (a valve that turns, the injection) do not decide for a long run: they keep at least one point across their half height.
pub(super) fn group_of(y: &[f64]) -> usize {
    let most = y.len() / DENSE;
    if most < PAYS {
        return 1;
    }
    let widths: Vec<usize> = widths_of(y).into_iter().map(|(w, _)| w).collect();
    let usual = widths[if widths.len() < 8 || y.len() < SHORT {
        0
    } else {
        2
    }];
    let g = points_of(usual).min(widths[0]).min(most);
    if g < PAYS {
        1
    } else {
        g
    }
}

/// Points to average so that a peak `width` points wide at half height keeps 3 points of sigma.
fn points_of(width: usize) -> usize {
    (width as f64 / 2.355 / 3.0) as usize
}

/// The widths at half height, in points, of the peaks that stand clear of the noise (the highest point of each of 64 parts of the trace), narrowest
/// first; `true` where that point is the end of its part, so it can be the flank of a peak. Never empty.
fn widths_of(y: &[f64]) -> Vec<(usize, bool)> {
    let sure = 20.0 * noise_level(y);
    let mut widths: Vec<(usize, bool)> = Vec::new();
    // where peaks fill the run, or are all weak, none stands clear of the noise: the tallest speaks for them
    let mut tallest = (0.0, (0, false));
    for (k, part) in y.chunks(y.len().div_ceil(64)).enumerate() {
        let low = part.iter().copied().fold(f64::INFINITY, f64::min);
        let top = (0..part.len()).fold(0, |a, i| if part[i] > part[a] { i } else { a });
        let height = part[top] - low;
        if height <= sure && height <= tallest.0 {
            continue;
        }
        let (half, at) = ((part[top] + low) / 2.0, k * y.len().div_ceil(64) + top);
        let after = y[at..].iter().take_while(|&&v| v > half).count();
        let before = y[..at].iter().rev().take_while(|&&v| v > half).count();
        let width = (before + after, top == 0 || top + 1 == part.len());
        if height > tallest.0 {
            tallest = (height, width);
        }
        // a spike of one or two points is not a peak
        if height > sure && width.0 >= 3 {
            widths.push(width);
        }
    }
    if widths.is_empty() {
        widths.push(tallest.1);
    }
    crate::sortc::ord(&mut widths);
    widths
}

/// `detect_full` on the means of `g` neighbouring points, brought back to the points of the trace: areas are those of the means.
pub(super) fn detect_grouped(rt: &[f64], y: &[f64], params: Params, g: usize) -> Detection {
    let n = y.len();
    let mean = |v: &[f64]| -> Vec<f64> {
        v.chunks(g)
            .map(|c| c.iter().sum::<f64>() / c.len() as f64)
            .collect()
    };
    let (rg, yg) = (mean(rt), mean(y));
    let mut d = search(&rg, &yg, params);
    if d.yc.is_empty() {
        return d;
    }
    let base: Vec<f64> = yg.iter().zip(&d.yc).map(|(a, b)| a - b).collect();
    d.yc = (0..n).map(|i| y[i] - interp(rt[i], &rg, &base)).collect();
    d.ys = savgol(&d.yc, params.smooth, 2)
        .into_iter()
        .map(|v| v.max(0.0))
        .collect();
    d.noise = noise_level(&d.yc).max(1e-9);
    // the 5 means of the search flatten a peak of 2 points of sigma: its height is read on a window of the width of 2
    let top = savgol(&d.yc, 2 * g + 1, 2);
    for p in &mut d.peaks {
        let first = p.apex_i * g;
        p.apex_i =
            (first..(first + g).min(n)).fold(first, |a, i| if d.ys[i] > d.ys[a] { i } else { a });
        p.height = (first..(first + g).min(n)).fold(0.0, |a: f64, i| a.max(top[i]));
        (p.lo, p.hi) = (p.lo * g, (p.hi * g + g - 1).min(n - 1));
        p.n_scans = p.hi - p.lo + 1;
    }
    d
}

/// The fewest points that `detect_beside_bands` leaves in a trace: the fixed widths already cut a peak of 6 points of sigma.
const FEW: usize = 150;

/// The narrow peaks of a trace that may also hold broad bands. The widths of the search stay fixed, since the tallest peak can be a band and must not
/// rescale them; a dense trace is averaged first by the width of its narrower peaks (the lower quarter), so they keep about 3 points of sigma.
pub fn detect_beside_bands(rt: &[f64], y: &[f64]) -> Vec<Peak> {
    let fixed = Params {
        scale_to_width: false,
        ..Params::default()
    };
    let all = widths_of(y);
    let whole: Vec<usize> = (all.iter().filter(|w| !w.1).map(|w| w.0)).collect();
    let usual = whole.get(whole.len() / 4).unwrap_or(&all[0].0);
    let least = whole.first().unwrap_or(usual);
    match points_of(*usual).min(*least).min(y.len() / FEW) {
        0 | 1 => detect_full(rt, y, fixed).peaks,
        g => detect_grouped(rt, y, fixed, g).peaks,
    }
}
