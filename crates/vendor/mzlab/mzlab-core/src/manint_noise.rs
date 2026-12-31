//! The `noise` column group of the manual-integration table: what the noise region a window names holds (usable scans, SD about the straight line fitted in it,
//! flags). The SD is the one behind `sn_zone` (`peakq_lr::noise_sd`); the flags say when that S/N is undefined or the region is a poor one. Nothing here
//! changes an area, a baseline or `sn_zone`. The `noise_flag` words: `few_scans` (fewer than 5), `constant` (no S/N: the SD is 0), `nonfinite` (a time or value
//! in the region is not a number), `spike` (a point farther than 6 robust sigma from the fitted line: a peak may be inside) and `gaps` (a step between scans over 3
//! times the median step).

use crate::numfmt::sci;
use crate::peakq_lr::noise_sd;

/// The fewest scans `noise_sd` accepts.
pub const MIN_SCANS: usize = 5;
/// The header cells of the group.
pub const NOISE_HEAD: &str = ",noise_scans,noise_sd,noise_flag";

/// What a noise region holds.
#[derive(Debug, Default, PartialEq)]
pub struct Region {
    /// Scans with a finite time and value between the two ends.
    pub scans: usize,
    /// SD (n - 1) about the fitted line; `None` when it is undefined (see the flags) or 0.
    pub sd: Option<f64>,
    pub flags: Vec<&'static str>,
}

/// The facts of the stretch [a, b] (either order) of a trace.
pub fn region(xs: &[f64], ys: &[f64], a: f64, b: f64) -> Region {
    let (lo, hi) = (a.min(b), a.max(b));
    let mut r = Region::default();
    let (mut px, mut py) = (Vec::new(), Vec::new());
    for (&x, &y) in xs.iter().zip(ys) {
        if !(x >= lo && x <= hi) {
            continue;
        }
        if x.is_finite() && y.is_finite() {
            px.push(x);
            py.push(y);
        } else {
            r.flags.push("nonfinite");
        }
    }
    r.flags.dedup();
    r.scans = px.len();
    let mut dt: Vec<f64> = px.windows(2).map(|w| w[1] - w[0]).collect();
    crate::sortc::slice_by(&mut dt, |a, b| a.total_cmp(b));
    let gaps = !dt.is_empty() && dt[dt.len() - 1] > 3.0 * dt[dt.len() / 2];
    if !r.flags.is_empty() {
        if gaps {
            r.flags.push("gaps");
        }
        return r;
    }
    if r.scans < MIN_SCANS {
        r.flags.push("few_scans");
        if gaps {
            r.flags.push("gaps");
        }
        return r;
    }
    let Some(sd) = noise_sd(xs, ys, lo, hi).filter(|v| v.is_finite()) else {
        r.flags.push("nonfinite"); // a time outside the region that is not a number: the estimator refuses the whole trace
        return r;
    };
    if sd == 0.0 {
        r.flags.push("constant");
        if gaps {
            r.flags.push("gaps");
        }
        return r;
    }
    r.sd = Some(sd);
    let n = px.len() as f64;
    let (mx, my) = (px.iter().sum::<f64>() / n, py.iter().sum::<f64>() / n);
    let sxx: f64 = px.iter().map(|x| (x - mx) * (x - mx)).sum();
    let k = if sxx > 0.0 {
        px.iter()
            .zip(&py)
            .map(|(x, y)| (x - mx) * (y - my))
            .sum::<f64>()
            / sxx
    } else {
        0.0
    };
    let mut res: Vec<f64> = px
        .iter()
        .zip(&py)
        .map(|(x, y)| (y - (my + k * (x - mx))).abs())
        .collect();
    crate::sortc::slice_by(&mut res, |a, b| a.total_cmp(b));
    let mad = 1.4826 * res[res.len() / 2];
    let scale = py.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    if res[res.len() - 1] > 6.0 * mad && res[res.len() - 1] > 64.0 * f64::EPSILON * scale {
        // not rounding error of the line fit
        r.flags.push("spike");
    }
    if gaps {
        r.flags.push("gaps");
    }
    r
}

/// The three cells (with the leading commas) of a row: empty without a noise region.
pub fn cells(xs: &[f64], ys: &[f64], zone: Option<[f64; 2]>) -> String {
    let Some(z) = zone else {
        return ",,,".into();
    };
    let r = region(xs, ys, z[0], z[1]);
    let sd = r.sd.map_or(String::new(), |v| sci(v, 5));
    format!(",{},{},{}", r.scans, sd, r.flags.join(";"))
}

#[cfg(test)]
#[path = "manint_noise_tests.rs"]
mod tests;
