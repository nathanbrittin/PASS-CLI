//! The tallest peak of a trace in a window, with the `quant targets` integrator. The peaks are those of the whole trace (`peaks_of`) and the window only
//! chooses among them (`tallest_of`), so a caller with many windows on one trace finds the peaks once.

use super::{Hit, SECONDS};
use crate::json::round;
use crate::peakq::{half_width, quality};
use crate::peakq_lrauto::{lr_auto_integrate, LrAuto, LrAutoParams, LrAutoPeak, Split};
use crate::smallint::rounded_one;

/// The tallest peak of a trace between `x0` and `x1`, how many peaks the window holds, the half window used and whether the apex sits on the first
/// or last scan of the window (the peak may go on outside it). The one function behind the `quant targets` numbers and the `raw xic` ones.
pub fn tallest(
    rt: &[f64],
    y: &[f64],
    x0: f64,
    x1: f64,
    smooth_half: usize,
    valley_pct: f64,
) -> (Option<Hit>, usize, usize, bool) {
    tallest_of(&peaks_of(rt, y, smooth_half, valley_pct), rt, y, x0, x1)
}

/// Every peak of a trace, for `tallest_of`: the engine reads the whole trace whatever the window, so one answer serves every window on it.
pub fn peaks_of(rt: &[f64], y: &[f64], smooth_half: usize, valley_pct: f64) -> LrAuto {
    let lp = LrAutoParams {
        half: smooth_half,
        valley: valley_pct / 100.0,
        snr: 0.0,
        min_pts: 2,
        despike: true,
        split: Split::Drop,
    };
    lr_auto_integrate(rt, y, f64::NEG_INFINITY, f64::INFINITY, lp)
}

/// `tallest` from the peaks of the trace already found (`peaks_of`).
pub fn tallest_of(
    r: &LrAuto,
    rt: &[f64],
    y: &[f64],
    x0: f64,
    x1: f64,
) -> (Option<Hit>, usize, usize, bool) {
    let (a, b) = (x0.min(x1), x0.max(x1));
    let mut best: Option<&LrAutoPeak> = None;
    let mut found = 0;
    for pk in r
        .peaks
        .iter()
        .filter(|k| rt[k.apex] >= a && rt[k.apex] <= b)
    {
        found += 1;
        if best.is_none_or(|b| pk.height > b.height) {
            best = Some(pk);
        }
    }
    let Some(pk) = best else {
        return (None, 0, r.half, false);
    };
    let inside = |i: &usize| rt[*i] >= x0 && rt[*i] <= x1;
    let edge = (0..rt.len()).find(inside) == Some(pk.apex)
        || (0..rt.len()).rev().find(inside) == Some(pk.apex);
    (Some(hit_of(rt, y, pk, r.noise)), found, r.half, edge)
}

/// One peak of `lr_auto_integrate` as a `Hit`, its numbers rounded as the answers print them: what the shape gates of every surface judge
/// (`shape_gates::ShapeGates::lr_checks` for `peak auto-lr` and `peak table --auto`).
pub fn hit_of(rt: &[f64], y: &[f64], pk: &LrAutoPeak, noise: f64) -> Hit {
    let q = quality(rt, y, pk.lo, pk.hi, noise);
    let (half_pts, fwhm) = half_width(rt, y, pk.lo, pk.hi);
    Hit {
        area: rounded_one(pk.area * SECONDS),
        height: rounded_one(pk.height),
        sn: round(pk.sn, 2),
        rt: rt[pk.apex],
        points: pk.hi - pk.lo + 1,
        shape: round(q.gaussian, 3),
        start_rt: rt[pk.lo],
        end_rt: rt[pk.hi],
        half_pts,
        fwhm_s: round(fwhm * SECONDS, 2),
        asym: q.asymmetry.map(|a| round(a, 2)),
    }
}
