//! The whole peak of a jagged trace. The walk of `edges` stops at the first ripple of a flank, so on a counting trace with many points `find_peak` keeps a
//! part of the peak, a different one in every injection. Here the limits go on over a ripple that the noise explains, and stop at a real valley, where the
//! peak is lost in the noise, or at the limits of the automatic integration (`lr_auto_integrate`), whose line on the background gives the area.

use super::{near_idx, noise_of, smooth, Found};
use crate::peakq_lrauto::{lr_auto_integrate, LrAuto, LrAutoParams};

/// A climb of the smoothed trace over its lowest point is a valley from this many times the noise of the trace there; under it, it is a ripple.
const CLIMB: f64 = 4.0;
/// Points where the noise of the trace at one point is read, on the side away from the peak: the curve of a sharp top would pass for noise.
const NEAR: usize = 14;

/// The automatic integration of the whole trace, once for all the peaks of `whole`.
pub fn auto(rt: &[f64], y: &[f64]) -> LrAuto {
    let ends = (rt.first().copied(), rt.last().copied());
    let (a, b) = (ends.0.unwrap_or(0.0), ends.1.unwrap_or(0.0));
    lr_auto_integrate(rt, y, a, b, LrAutoParams::default())
}

/// The raw trace, the one smoothed on 3 points and the one smoothed on the width of a peak.
struct Traces<'a>(&'a [f64], Vec<f64>, Vec<f64>);

impl Traces<'_> {
    /// The noise of the smoothed trace at `i`: for white noise the residual of the 1-2-1 smoothing has its SD (1.2533 times the mean deviation).
    fn noise(&self, i: usize, up: bool) -> f64 {
        let near = if up {
            i..(i + NEAR + 1).min(self.0.len())
        } else {
            i.saturating_sub(NEAR)..i + 1
        };
        let n = near.len() as f64;
        1.2533 * near.map(|j| (self.0[j] - self.1[j]).abs()).sum::<f64>() / n
    }

    /// Where a limit at `from` really is, going to `end`: a real valley, or where the peak is lost: under `out` as soon as it goes up again, under `gone` at once.
    fn limit(&self, from: usize, end: usize, (out, gone): (f64, f64)) -> usize {
        let Traces(_, ys, wide) = self;
        let (mut i, mut low) = (from, from);
        while i != end && wide[i] > gone {
            let next = if end > i { i + 1 } else { i - 1 };
            if wide[i] <= out && wide[next] >= wide[i] {
                return i;
            }
            i = next;
            if ys[i] < ys[low] {
                low = i;
            } else if ys[i] - ys[low] > (0.05 * ys[low]).max(CLIMB * self.noise(low, end > from)) {
                return low;
            }
        }
        i
    }
}

/// Gives `f` (`find_peak` with `rt_tol` and `smooth_k`) the limits, the area and the FWHM of its whole peak; apex, height, S/N and points stay. Nothing
/// changes when the automatic integration has no peak there, or has its top outside `span`, where the apex was searched: `f` is the flank of a neighbour.
pub fn whole(
    rt: &[f64],
    y: &[f64],
    auto: &LrAuto,
    span: (f64, f64),
    (rt_tol, smooth_k): (f64, usize),
    f: &mut Found,
) {
    let at = |t: f64| near_idx(rt, t);
    let ia = at(f.apex_rt);
    let holds = |p: &&crate::peakq_lrauto::LrAutoPeak| {
        p.lo <= ia && ia <= p.hi && span.0 <= rt[p.apex] && rt[p.apex] <= span.1
    };
    let Some(p) = auto.peaks.iter().find(holds) else {
        return;
    };
    let ys = smooth(y, smooth_k);
    let (base, noise) = noise_of(rt, &ys, y, ia, rt_tol);
    let raw = noise_of(rt, y, y, ia, rt_tol).1;
    let level = |noise: f64| base + (0.01 * f.height).max(noise);
    let stop = (level(raw.max(noise)), level(noise));
    // half the width of the peak in points: the window of the automatic integration spans many peaks of a trace of single counts
    let cycle = (rt[rt.len() - 1] - rt[0]) * 60.0 / (rt.len() - 1) as f64;
    let half = ((f.fwhm / cycle / 2.0) as usize).clamp(2, auto.half.max(2));
    let wide = crate::peaks::savgol(y, 2 * half + 1, 2);
    let t = Traces(y, smooth(y, 3), wide);
    let (l0, r0) = (at(f.left), at(f.right));
    let l = if p.lo < l0 {
        t.limit(l0, p.lo, stop)
    } else {
        p.lo
    };
    let r = if p.hi > r0 {
        t.limit(r0, p.hi, stop)
    } else {
        p.hi
    };
    cut(rt, y, auto, (l, r), (rt_tol, smooth_k), f);
}

/// Gives `f` the limits `l` and `r` (points), with the area from the background line of the automatic integration that holds the apex and the FWHM inside
/// them; nothing changes when there is no such peak or no area is left.
pub fn cut(
    rt: &[f64],
    y: &[f64],
    auto: &LrAuto,
    (l, r): (usize, usize),
    (rt_tol, smooth_k): (f64, usize),
    f: &mut Found,
) {
    let ia = near_idx(rt, f.apex_rt);
    let Some(p) = auto.peaks.iter().find(|p| p.lo <= ia && ia <= p.hi) else {
        return;
    };
    let ys = smooth(y, smooth_k);
    let base = noise_of(rt, &ys, y, ia, rt_tol).0;
    let slope = (p.base_hi - p.base_lo) / (rt[p.hi] - rt[p.lo]).max(1e-9);
    let v = crate::baseline::integrate(rt, y, l, r, |t| p.base_lo + slope * (t - rt[p.lo]));
    let area = (v.area + v.below) * 60.0;
    if r > l && area > 0.0 {
        (f.left, f.right, f.area) = (rt[l], rt[r], area);
        f.fwhm = super::width(rt, &ys, (l, r), base + f.height / 2.0);
    }
}
