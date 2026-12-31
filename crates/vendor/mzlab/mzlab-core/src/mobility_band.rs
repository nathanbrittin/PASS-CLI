//! The points of one band of ion mobility (`docs/agenti/mobility-map.md`): the chromatogram of an ion (`mobility-trace/1`) or the spectrum
//! (`mobility-spectrum/1`) without the ions of the same m/z that have another mobility. Scans are read one at a time (`each_scan`).

use super::{bad, each_scan, half_window, head, Ask};
use crate::error::Result;
use crate::idxread::ReadAt;
use crate::json::round;
use crate::routes::{Query, Routes};
use crate::source::Scansioni;

pub(super) const TRACE: &str = "mobility-trace/1";
pub(super) const SPECTRUM: &str = "mobility-spectrum/1";

/// Points of two scans closer than this are one point of the detector: the temperature moves the masses of a frame by less, and the bins of a
/// time-of-flight detector are farther apart.
const SAME_PPM: f64 = 2.0;
/// Points held before those of one m/z are added.
const HELD: usize = 1 << 20;

/// Two ends of a range of the request, in order; an end that is not given is open.
fn range(q: &Query, a: &str, b: &str) -> Result<(f64, f64)> {
    let end = |name: &str, open: f64| match q.num(name)? {
        None => Ok(open),
        Some(v) if v.is_finite() => Ok(v),
        Some(v) => Err(bad(name, v)),
    };
    let (x, y) = (end(a, f64::NEG_INFINITY)?, end(b, f64::INFINITY)?);
    Ok((x.min(y), x.max(y)))
}

/// `/api/mobility` with `of`: `trace` (the ion `mz` with `tol` or `ppm`, every ion without it) or `spectrum` (`mz0`, `mz1`). `mob0`..`mob1`, both
/// included, is the band in the unit of the file; without it the whole ramp.
pub(super) fn route<R: ReadAt, S: Scansioni + ?Sized>(
    r: &Routes<R>,
    q: &Query,
    src: &mut S,
    of: &str,
) -> Result<String> {
    let (ask, band) = (Ask::of(q)?, range(q, "mob0", "mob1")?);
    let ion = match (of, q.num("mz")?) {
        ("trace", Some(mz)) => Some((mz, half_window(q, mz)?)),
        ("trace" | "spectrum", _) => None,
        _ => return Err(bad("of", of)),
    };
    let window = match ion {
        Some((mz, tol)) => (mz - tol, mz + tol),
        None if of == "trace" => (f64::NEG_INFINITY, f64::INFINITY),
        None => range(q, "mz0", "mz1")?,
    };
    let (mut rt, mut y, mut points, mut limit) = (vec![], vec![], vec![], HELD);
    let seen = each_scan(r, src, &ask, &mut |_, sc, p| {
        let all = p.mz.iter().zip(&p.y).zip(p.mob.iter().cycle());
        let own = all.filter(|((m, _), v)| {
            **m >= window.0 && **m <= window.1 && **v >= band.0 && **v <= band.1
        });
        if of == "trace" {
            rt.push(sc.rt);
            y.push(own.map(|((_, y), _)| *y).sum::<f64>());
            return;
        }
        points.extend(own.map(|((m, y), _)| (*m, *y)).filter(|p| p.1 > 0.0));
        if points.len() > limit {
            join(&mut points);
            limit = HELD.max(2 * points.len());
        }
    })?;
    let mut o = head(if of == "trace" { TRACE } else { SPECTRUM }, &ask, &seen);
    if let Some((mz, tol)) = ion {
        o.raw(",\"mz\":").num(mz);
        o.raw(",\"tol\":").num(round(tol, 6));
    }
    for (name, v) in [(",\"mob0\":", band.0), (",\"mob1\":", band.1)] {
        o.raw(name);
        match v.is_finite() {
            true => o.num(v),
            false => o.raw("null"),
        };
    }
    if of == "trace" {
        o.raw(",\"rt\":").rounded(&rt, 5);
    } else {
        join(&mut points);
        let mz: Vec<f64> = points.iter().map(|p| p.0).collect();
        y = points.iter().map(|p| p.1).collect();
        o.raw(",\"mz\":").rounded(&mz, 5);
    }
    o.raw(",\"y\":").levels(&y).raw("}");
    Ok(o.0)
}

/// Sorts the points by m/z and adds those within `SAME_PPM` of the first of a group, at the mean m/z weighted by the intensity.
fn join(points: &mut Vec<(f64, f64)>) {
    crate::sortc::slice_by(points, |a, b| a.0.total_cmp(&b.0));
    let mut start = f64::NEG_INFINITY;
    points.dedup_by(|b, a| {
        if start == f64::NEG_INFINITY {
            start = a.0;
        }
        if b.0 - start > start * SAME_PPM * 1e-6 {
            start = b.0;
            return false;
        }
        // equal masses keep their value to the last bit
        if a.0 != b.0 {
            a.0 = (a.0 * a.1 + b.0 * b.1) / (a.1 + b.1);
        }
        a.1 += b.1;
        true
    });
}

#[cfg(test)]
#[allow(clippy::indexing_slicing)]
mod tests {
    use super::join;

    #[test]
    fn points_of_one_bin_are_added_and_bins_stay_apart() {
        let mut p = vec![(600.0, 1.0), (500.0, 3.0), (600.0006, 2.0), (600.005, 4.0)];
        join(&mut p);
        assert_eq!(p.len(), 3);
        assert_eq!((p[0], p[2]), ((500.0, 3.0), (600.005, 4.0)));
        assert!((p[1].0 - 600.0004).abs() < 1e-9 && p[1].1 == 3.0);
    }
}
