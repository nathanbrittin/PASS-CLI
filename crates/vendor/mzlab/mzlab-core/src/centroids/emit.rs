//! From regions to centroids: the threshold of the mode, the m/z, the value, the flags.

use super::detect::Group;
use super::shoulder;
use super::{Buf, Centroid, Mode, Params, ASYMMETRIC, MERGED, SATURATED, TRUNCATED};

/// Accepts a region: counts mode needs Z = (A - F) / sqrt(A + F) >= k, at least 3 counts above the background and two non-zero bins; continuous mode
/// needs the smoothed apex k sigma over the background.
fn passes(buf: &Buf, p: &Params, sigma: f64, g: &Group) -> bool {
    let (area, back) = sums(buf, p, g);
    let nz = buf.v[g.lo..=g.hi].iter().filter(|&&v| v > 0.0).count();
    match p.mode {
        Mode::Counts => {
            let z = if area + back > 0.0 {
                (area - back) / (area + back).sqrt()
            } else {
                0.0
            };
            z >= p.k && area - back >= 3.0 && nz >= 2
        }
        Mode::Continuous => buf.s[g.apex] - buf.b[g.apex] >= p.k * sigma,
    }
}

/// Raw sum and background sum of the region (counts mode: in counts, otherwise in intensity).
fn sums(buf: &Buf, p: &Params, g: &Group) -> (f64, f64) {
    let u = if p.mode == Mode::Counts { p.unit } else { 1.0 };
    (
        buf.v[g.lo..=g.hi].iter().sum::<f64>() / u,
        buf.b[g.lo..=g.hi].iter().sum::<f64>() / u,
    )
}

/// Apex by a parabola through the three smoothed points around the maximum.
pub(super) fn apex_x(buf: &Buf, j: usize) -> f64 {
    if j == 0 || j + 1 >= buf.s.len() {
        return buf.x[j];
    }
    let den = buf.s[j - 1] - 2.0 * buf.s[j] + buf.s[j + 1];
    if den >= 0.0 {
        return buf.x[j];
    }
    let d = (0.5 * (buf.s[j - 1] - buf.s[j + 1]) / den).clamp(-1.0, 1.0);
    buf.x[j]
        + d * if d > 0.0 {
            buf.x[j + 1] - buf.x[j]
        } else {
            buf.x[j] - buf.x[j - 1]
        }
}

/// Weighted centroid of (y - background)+ over the symmetric window [c - w/2, c + w/2], bins cut by the border count in proportion; `skip` leaves out
/// the bins at the saturation level.
pub(super) fn centroid_at(
    buf: &Buf,
    p: &Params,
    c: f64,
    skip: Option<f64>,
    half: f64,
) -> Option<f64> {
    let (lo, hi) = (c - half, c + half);
    let (mut sw, mut swm) = (0.0, 0.0);
    // Only bins within one step of the window can overlap it; the others add nothing, so the sums are the same as over the whole grid.
    let (first, last) = if buf.sorted {
        (
            buf.x.partition_point(|&x| x < lo - p.step),
            buf.x.partition_point(|&x| x <= hi + p.step),
        )
    } else {
        (0, buf.x.len())
    };
    for i in first..last {
        let (a, b) = (buf.x[i] - 0.5 * p.step, buf.x[i] + 0.5 * p.step);
        let frac = ((b.min(hi) - a.max(lo)) / p.step).clamp(0.0, 1.0);
        if frac <= 0.0 || skip.is_some_and(|t| buf.v[i] >= t) {
            continue;
        }
        let wt = (buf.v[i] - buf.b[i]).max(0.0) * frac;
        sw += wt;
        swm += wt * buf.x[i];
    }
    (sw > 0.0).then(|| swm / sw)
}

/// Gaussian interpolation through the three raw points around the highest one (high resolution), when all three are positive and S/N >= 10.
fn gaussian(buf: &Buf, sigma: f64, apex: usize) -> Option<f64> {
    let m = (apex.saturating_sub(1)..=(apex + 1).min(buf.v.len() - 1)).fold(apex, |m, i| {
        if buf.v[i] > buf.v[m] {
            i
        } else {
            m
        }
    });
    if m == 0
        || m + 1 >= buf.v.len()
        || buf.v[m - 1] <= 0.0
        || buf.v[m] <= 0.0
        || buf.v[m + 1] <= 0.0
        || (buf.v[m] - buf.b[m]) / sigma < 10.0
    {
        return None;
    }
    let (a, b, c) = (
        libm::log(buf.v[m - 1]),
        libm::log(buf.v[m]),
        libm::log(buf.v[m + 1]),
    );
    let den = a - 2.0 * b + c;
    if den >= 0.0 {
        return None;
    }
    let d = 0.5 * (a - c) / den;
    Some(
        buf.x[m]
            + d * if d > 0.0 {
                buf.x[m + 1] - buf.x[m]
            } else {
                buf.x[m] - buf.x[m - 1]
            },
    )
}

/// The highest intensity a flat top of this scan can have: the one of the scans of the estimate (at most 64), or the one of the scan when it is higher. A
/// scan that was not sampled can pass the others, and its points over their maximum are the top of a peak, not a flat one. 0 = not known.
fn ceiling(buf: &Buf, p: &Params) -> f64 {
    if p.vmax > 0.0 {
        buf.v.iter().copied().fold(p.vmax, f64::max)
    } else {
        0.0
    }
}

/// True when three or more consecutive raw bins of the region are within 1 % of the `ceiling` and span at least 0.15 FWHM: the top
/// of an unsaturated Gaussian within 1 % of its maximum spans at most 0.12 FWHM, so the tallest peak of a densely sampled file is not taken for a flat top.
fn saturated(buf: &Buf, p: &Params, ceiling: f64, g: &Group) -> bool {
    if ceiling <= 0.0 {
        return false;
    }
    let t = 0.99 * ceiling;
    let mut start = None;
    for j in g.lo..=g.hi {
        if buf.v[j] < t {
            start = None;
            continue;
        }
        let a = *start.get_or_insert(j);
        if j - a >= 2 && buf.x[j] - buf.x[a] >= 0.15 * p.w_at(buf.x[a]) {
            return true;
        }
    }
    false
}

/// A single peak is at most this many times the FWHM expected at its m/z at half height (measured as `params::fwhms` measures the isolated
/// peaks: smoothed signal over its background); a wider one holds two peaks the scan cannot separate. On synthetic singles with the width
/// estimated from the file, SNR 50 and 1000, none passes it (`tests_merged.rs`).
const MERGED_WIDTH: f64 = 1.12;

/// Width at half height of the region around its apex (smoothed signal over its background, crossings interpolated); `None` when a side never
/// falls to half within the region.
pub(super) fn half_width(buf: &Buf, g: &Group) -> Option<f64> {
    let net = |j: usize| buf.s[j] - buf.b[j];
    let half = 0.5 * net(g.apex);
    if half <= 0.0 {
        return None;
    }
    let cross =
        |a: usize, b: usize| buf.x[a] + (half - net(a)) / (net(b) - net(a)) * (buf.x[b] - buf.x[a]);
    let left = (g.lo..g.apex)
        .rev()
        .find(|&j| net(j) < half)
        .map(|j| cross(j, j + 1))?;
    let right = (g.apex + 1..=g.hi)
        .find(|&j| net(j) < half)
        .map(|j| cross(j, j - 1))?;
    Some(right - left)
}

/// Adjacent regions that share one flat top at the saturation level are one peak: smoothing a plateau leaves a maximum at each of its edges.
fn merge_plateaus(buf: &Buf, ceiling: f64, groups: &[Group]) -> Vec<Group> {
    let t = 0.99 * ceiling;
    let mut out: Vec<Group> = Vec::with_capacity(groups.len());
    for g in groups {
        if let Some(last) = out.last_mut() {
            let (a, b) = (last.apex.min(g.apex), last.apex.max(g.apex));
            if ceiling > 0.0
                && g.lo <= last.hi + 1
                && b > a + 1
                && buf.v[a + 1..b].iter().all(|&v| v >= t)
            {
                let apex = if buf.s[g.apex] > buf.s[last.apex] {
                    g.apex
                } else {
                    last.apex
                };
                *last = Group {
                    apex,
                    lo: last.lo.min(g.lo),
                    hi: last.hi.max(g.hi),
                    members: last.members + g.members,
                };
                continue;
            }
        }
        out.push(g.clone());
    }
    out
}

/// Centre of a saturated peak: the middle of the flat top, then the weighted centroid of the unsaturated bins in a window as wide as the flat top plus w
/// (symmetric around the centre, repeated twice).
fn saturated_centre(buf: &Buf, p: &Params, ceiling: f64, g: &Group) -> Option<f64> {
    let t = 0.99 * ceiling;
    let top: Vec<usize> = (g.lo..=g.hi).filter(|&j| buf.v[j] >= t).collect();
    let (a, b) = (*top.first()?, *top.last()?);
    let half = 0.5 * (buf.x[b] - buf.x[a]) + 0.5 * p.w_at(buf.x[a]);
    let mut c = 0.5 * (buf.x[a] + buf.x[b]);
    for _ in 0..2 {
        c = centroid_at(buf, p, c, Some(t), half).unwrap_or(c);
    }
    Some(c)
}

fn one(buf: &Buf, p: &Params, (sigma, ceiling): (f64, f64), g: &Group, out: &mut Vec<Centroid>) {
    if !passes(buf, p, sigma, g) {
        return;
    }
    let nz = buf.v[g.lo..=g.hi].iter().filter(|&&v| v > 0.0).count();
    let truncated = g.lo == 0 || g.hi + 1 == buf.v.len();
    if truncated && nz < 3 {
        return;
    }
    let mut flags = if truncated { TRUNCATED } else { 0 };
    let sat = saturated(buf, p, ceiling, g);
    let x0 = apex_x(buf, g.apex);
    let w = p.w_at(x0);
    let mz = if sat {
        flags |= SATURATED;
        saturated_centre(buf, p, ceiling, g).unwrap_or(x0)
    } else if p.hr() {
        gaussian(buf, sigma, g.apex)
            .or_else(|| centroid_at(buf, p, x0, None, 0.5 * w))
            .unwrap_or(x0)
    } else {
        centroid_at(buf, p, x0, None, 0.5 * w).unwrap_or(x0)
    };
    if (mz - x0).abs() > 0.25 * w {
        flags |= ASYMMETRIC;
    }
    // with the model, a peak of fewer than 5 points per FWHM has no width at half height to compare (one point more or less is 20 % of it)
    let sampled = p.wm.is_none() || p.wb_at(buf, g.apex) >= 5;
    if !sat
        && sampled
        && half_width(buf, g).is_some_and(|w| w > MERGED_WIDTH * p.w_at(buf.x[g.apex]))
    {
        flags |= MERGED;
    }
    let mut area: f64 = buf.v[g.lo..=g.hi].iter().sum();
    let height = buf.s[g.apex];
    let mut shoulders = Vec::new();
    if g.members == 1 && !sat {
        shoulders = shoulder::find(buf, p, sigma, g, x0, area);
    }
    area -= shoulders.iter().map(|s| s.area).sum::<f64>();
    out.push(Centroid {
        mz,
        // one unit per spectrum: a saturated peak of a high-resolution scan keeps its height (the ceiling, a lower bound) and the SATURATED flag
        value: if p.area { area } else { height },
        area,
        height,
        flags,
    });
    out.extend(shoulders);
}

pub(super) fn emit(buf: &Buf, p: &Params, sigma: f64, groups: &[Group]) -> Vec<Centroid> {
    let mut out = Vec::new();
    let ceiling = ceiling(buf, p);
    for g in &merge_plateaus(buf, ceiling, groups) {
        one(buf, p, (sigma, ceiling), g, &mut out);
    }
    out
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::{gaussian, Buf};

    // The site's wasm takes `ln` from libm, a native build from the system library: the centroid m/z written to the mzML
    // is the same on every face only if the Gaussian apex uses libm everywhere (the grid sits on 0 so no last bit is rounded away).
    #[test]
    fn the_gaussian_apex_gives_the_bits_of_libm_on_every_face() {
        for n in 1..5000u32 {
            let (a, b, c) = (
                f64::from(n) * 0.731 + 40.0,
                f64::from(n) * 1.917 + 9000.0,
                f64::from(n) * 0.613 + 30.0,
            );
            let buf = Buf {
                x: vec![-1.0, 0.0, 1.0],
                v: vec![a, b, c],
                b: vec![0.0; 3],
                ..Buf::default()
            };
            let (la, lb, lc) = (libm::log(a), libm::log(b), libm::log(c));
            let want = 0.5 * (la - lc) / (la - 2.0 * lb + lc);
            assert_eq!(
                gaussian(&buf, 1.0, 1).unwrap().to_bits(),
                want.to_bits(),
                "apex of {a} {b} {c}"
            );
        }
    }
}
