//! Peaks that fill a run from start to end leave no flat part to read the noise on: the first differences and the wavelet coefficients of `search`
//! then measure the flanks. Here the noise comes from the fast ripple of the trace and from how high its valleys stay over the baseline.

use super::*;

/// The least part of the run that the peaks found here must cover at half height (one every 13 sigma): under it the run has flat parts and the
/// ordinary search stands.
const FULL: f64 = 0.18;
/// The fewest peaks that fill a run, and the longest stretch without an apex, in median distances between them: one peak lost, not two.
const MANY: usize = 8;
const GAP: usize = 3;
/// The least height of the median peak over the tallest: single ions smoothed by the detector fill a run too, with humps of every height.
const EVEN: f64 = 0.3;
/// The least median width at half height, in points: spikes of a point or two are single ions, not peaks.
const WIDE: usize = 6;
/// The least noise over the tallest point: a trace without noise still has marks of the baseline fit in its valleys.
const LEAST: f64 = 0.004;
/// Noise of a Ricker coefficient over the one of a point, at every scale: the square root of 3/4 sqrt(pi).
const RICKER_NOISE: f64 = 1.153;

/// White noise from the fourth differences, which a peak of 3 points of sigma or more hardly moves.
fn ripple_of(y: &[f64]) -> f64 {
    let d = y
        .windows(5)
        .map(|w| (w[0] - 4.0 * w[1] + 6.0 * w[2] - 4.0 * w[3] + w[4]).abs());
    1.4826 * median_in(d, &mut Vec::new()) / 70f64.sqrt()
}

/// Whether no stretch of the `n` points without an apex is longer than `gap` median distances between two.
fn closed(mut apexes: Vec<usize>, n: usize, gap: usize) -> bool {
    apexes.extend([0, n - 1]);
    crate::sortc::ord(&mut apexes);
    let mut gaps: Vec<usize> = apexes.windows(2).map(|w| w[1] - w[0]).collect();
    crate::sortc::ord(&mut gaps);
    gaps[gaps.len() - 1] <= gap * gaps[gaps.len() / 2]
}

/// Whether the trace goes up and down often enough, and slowly enough, for peaks to fill the run: a quick look that spares most traces the search.
fn may_be_full(ys: &[f64]) -> bool {
    let (low, top) = (ys.iter()).fold((f64::INFINITY, 0.0f64), |(l, t), &v| (l.min(v), t.max(v)));
    let above = ys.iter().filter(|&&v| v > low + 0.1 * (top - low)).count();
    if (above as f64) < 0.25 * ys.len() as f64 {
        return false;
    }
    let swing = EVEN / 2.0 * (top - low);
    let mut tops = Vec::new();
    let (mut rising, mut last) = (true, 0);
    for (i, &v) in ys.iter().enumerate() {
        if (v > ys[last]) == rising {
            last = i;
        } else if (v - ys[last]).abs() > swing {
            if rising {
                tops.push(last);
            }
            (rising, last) = (!rising, i);
        }
    }
    // a small top may be missed here
    tops.len() + 1 >= MANY && tops.len() * 2 * WIDE <= ys.len() && closed(tops, ys.len(), 2 * GAP)
}

/// The search on a run full of peaks; `None` where they do not fill it or are fewer than the `known` ones. `k` is the `width_scale` of `y`.
pub(super) fn search_full_run(
    rt: &[f64],
    y: &[f64],
    params: &Params,
    k: f64,
    known: &[Peak],
) -> Option<Detection> {
    let n = y.len();
    if !params.asls || !may_be_full(&savgol(y, params.smooth, 2)) {
        return None;
    }
    // on every point: the 160 means of the ordinary baseline are longer than the valleys and put it halfway up the peaks
    let base = asls_baseline_tall(y, 1e5 * k.powi(4), 0.01, 10, n, f64::INFINITY);
    let yc: Vec<f64> = y.iter().zip(&base).map(|(a, b)| a - b).collect();
    let ys: Vec<f64> = (savgol(&yc, params.smooth, 2).into_iter())
        .map(|v| v.max(0.0))
        .collect();
    let ripple = ripple_of(&yc).max(1e-9);
    let widths = scale_widths(n, k);
    let c = cwt_ricker(&ys, &widths);
    // slow noise ripples as smoothly as peaks do: the lower part of the trace, between the peaks, tells how high it goes over the baseline
    let mut low = ys.clone();
    crate::sortc::by(&mut low, f64::total_cmp);
    let noise = low[n / 4].max(ripple).max(LEAST * low[n - 1]);
    let ridges = ridge_lines(&c, &widths, Some(noise * RICKER_NOISE));
    let found = ridge_apexes(&ridges, &widths, &ys, noise, params.snr);
    let peaks = peaks_of(found, rt, &yc, &ys, noise, params);
    let half_width = |p: &Peak| {
        let half = ys[p.apex_i] / 2.0;
        let after = ys[p.apex_i..].iter().take_while(|&&v| v > half).count();
        after
            + (ys[..p.apex_i].iter().rev())
                .take_while(|&&v| v > half)
                .count()
    };
    let mut half: Vec<usize> = peaks.iter().map(half_width).collect();
    let covered: usize = half.iter().sum();
    crate::sortc::ord(&mut half);
    let even = peaks.first()?.height * EVEN <= peaks[peaks.len() / 2].height;
    let wide = half[half.len() / 2] >= WIDE;
    // the ordinary search may count ripples of the noise and split a few tops
    let least = known.first().map_or(0.0, |p| p.height * EVEN / 2.0);
    let known = known.iter().filter(|p| p.height >= least).count();
    let apexes = peaks.iter().map(|p| p.apex_i).collect();
    let full = peaks.len() >= MANY
        && peaks.len() * 10 >= known * 9
        && even
        && wide
        && covered as f64 >= FULL * n as f64
        && closed(apexes, n, GAP);
    full.then_some(Detection {
        yc,
        ys,
        noise,
        peaks,
    })
}
