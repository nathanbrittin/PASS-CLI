//! The ion mobility of many ions of a file in one call (`mobility-rows/1`, `docs/agenti/mobility-map.md`): each ion with its own time window, for the
//! rows of a feature table. The apex, the width and the CCS of an ion are those of its mobilogram (`mobility_map`), whatever the other ions are.

use super::chosen;
use super::tops::Tops;
use crate::ccs::{Curve, Gas};
use crate::error::{Error, Result};
use crate::idxread::{ReadAt, Scan};
use crate::json::{round, Out, Value};
use crate::mobility_axis::{apex, Rows};
use crate::routes::{Query, Routes};
use crate::source::Scansioni;
use std::collections::BTreeMap;

/// One ion of the request: `[id, mz, rt0, rt1, z]`, `z` 0 for a charge that is not known. With `lo, hi` after them (null = open) only the points with
/// lo <= mobility < hi are read, so bands that share an end add up to the whole.
struct Ion {
    id: u32,
    mz: f64,
    rt: (f64, f64),
    z: u32,
    band: (f64, f64),
}

/// What is known of an ion: `[mobility, width, ccs]` at its apex, its chromatogram in the window and, on request, the ends between its tops.
struct Found {
    apex: [Option<f64>; 3],
    trace: Vec<(f64, f64)>,
    ends: Vec<f64>,
}

impl Found {
    /// The area of the chromatogram (intensity times minutes; the intensity of a window of one scan), its height and the time of the highest scan.
    fn area(&self) -> [f64; 3] {
        let pairs = self.trace.iter().zip(self.trace.iter().skip(1));
        let area = pairs.map(|(a, b)| (b.0 - a.0) * (a.1 + b.1) / 2.0).sum();
        let mut top = (0.0, 0.0);
        for p in &self.trace {
            if p.1 > top.1 {
                top = *p;
            }
        }
        [
            if self.trace.len() > 1 { area } else { top.1 },
            top.1,
            top.0,
        ]
    }
}

/// The points of a scan by m/z, each with the position of its mobility in `ramp`.
struct Points {
    unit: &'static str,
    curve: Option<Curve>,
    ramp: Vec<f64>,
    mz: Vec<f64>,
    y: Vec<f64>,
    at: Vec<u32>,
}

fn bad(name: &str) -> Error {
    Error::new("err.request.badValue")
        .with("name", name)
        .with("value", "")
}

fn ions(text: &str) -> Result<Vec<Ion>> {
    let v = crate::json::parse(text.as_bytes()).map_err(|_| bad("ions"))?;
    let one = |r: &Value| -> Option<Ion> {
        let (five, band) = r.arr().split_at_checked(5)?;
        let n: Vec<f64> = five.iter().filter_map(Value::f64).collect();
        let [id, mz, a, b, z] = <[f64; 5]>::try_from(n).ok()?;
        let band = match band {
            [] => (f64::NEG_INFINITY, f64::INFINITY),
            [lo, hi] => (
                lo.f64().unwrap_or(f64::NEG_INFINITY),
                hi.f64().unwrap_or(f64::INFINITY),
            ),
            _ => return None,
        };
        let whole = |x: f64, most: f64| x >= 0.0 && x <= most && x.fract() == 0.0;
        if !whole(id, f64::from(u32::MAX)) || !whole(z.abs(), 1000.0) || !(mz > 0.0 && a <= b) {
            return None;
        }
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)] // whole numbers in range
        Some(Ion {
            id: id as u32,
            mz,
            rt: (a, b),
            z: z.abs() as u32,
            band,
        })
    };
    v.arr()
        .iter()
        .map(|r| one(r).ok_or_else(|| bad("ions")))
        .collect()
}

fn points<S: Scansioni + ?Sized>(src: &mut S, sc: &Scan) -> Result<Option<Points>> {
    let Some(p) = src.mobility_points(sc)? else {
        return Ok(None);
    };
    let mut place: BTreeMap<u64, u32> = BTreeMap::new();
    let (mut ramp, mut of) = (Vec::new(), Vec::with_capacity(p.mz.len()));
    for m in p.mob.iter().cycle().take(p.mz.len()) {
        // the steps come one after the other: most points have the mobility of the point before
        let at = match (ramp.last(), of.last()) {
            (Some(l), Some(k)) if *l == *m => *k,
            _ => *place.entry(m.to_bits()).or_insert_with(|| {
                ramp.push(*m);
                u32::try_from(ramp.len() - 1).unwrap_or(0)
            }),
        };
        of.push(at);
    }
    let mut order: Vec<usize> = (0..p.mz.len().min(p.y.len())).collect();
    let mz = |i: usize| p.mz.get(i).copied().unwrap_or(0.0);
    crate::sortc::slice_by(&mut order, |a, b| mz(*a).total_cmp(&mz(*b)));
    let take = |v: &[f64]| order.iter().filter_map(|i| v.get(*i).copied()).collect();
    Ok(Some(Points {
        unit: p.unit,
        curve: p.curve,
        mz: take(&p.mz),
        y: take(&p.y),
        at: order.iter().filter_map(|i| of.get(*i).copied()).collect(),
        ramp,
    }))
}

/// The signal of `ion` in the scans `at`, read into `held`; `None` for an ion without a point, or in another unit than `unit` (the first ion sets it).
fn one(
    ion: &Ion,
    at: &[(&Scan, &Option<Points>)],
    q: &Ways,
    unit: &mut &'static str,
    curve: &mut Option<Curve>,
) -> Option<Found> {
    let (own, cal) = at
        .iter()
        .find_map(|(_, p)| p.as_ref().map(|p| (p.unit, p.curve)))?;
    if unit.is_empty() {
        *unit = own;
    }
    if own != *unit {
        return None;
    }
    // one run has one calibration
    *curve = curve.or(cal);
    let tol = ion.mz * q.ppm * 1e-6;
    let (mut sums, mut trace, mut points) = (Rows::new(1), Vec::new(), Vec::new());
    for (sc, p) in at {
        let Some(p) = p.as_ref().filter(|p| p.unit == own) else {
            continue;
        };
        let from = p.mz.partition_point(|m| *m < ion.mz - tol);
        let near = p.mz.iter().zip(&p.y).zip(&p.at).skip(from);
        let near = near.take_while(|x| (*x.0 .0 - ion.mz).abs() <= tol);
        let near = near.filter_map(|((_, y), at)| Some((*p.ramp.get(*at as usize)?, *y)));
        let near: Vec<(f64, f64)> = near
            .filter(|x| x.0 >= ion.band.0 && x.0 < ion.band.1)
            .collect();
        let n = u32::try_from(trace.len()).unwrap_or(u32::MAX);
        let ramp = p.ramp.iter().map(|m| (None, *m, 0.0));
        sums.add_scan(n, ramp.chain(near.iter().map(|x| (Some(0), x.0, x.1))));
        trace.push((sc.rt, near.iter().map(|x| x.1).sum()));
        if q.tops.is_some() {
            points.push(near);
        }
    }
    let axis = sums.finish(usize::MAX);
    let a = apex(&axis.mob, &axis.sums)?;
    let ccs = crate::ccs::at(own, *curve, q.gas, a.mob, ion.mz, ion.z).filter(|_| ion.z > 0);
    let ends = q.tops.as_ref().map(|t| t.ends(&axis, &points));
    Some(Found {
        apex: [Some(a.mob), a.width, ccs],
        trace,
        ends: ends.unwrap_or_default(),
    })
}

/// How the ions are read, and what the answer says of them.
struct Ways {
    ppm: f64,
    gas: Gas,
    area: bool,
    tops: Option<Tops>,
}

impl Ways {
    fn of(q: &Query) -> Result<Ways> {
        let ppm = q.num("ppm")?.unwrap_or(20.0);
        if !(ppm.is_finite() && ppm > 0.0) {
            return Err(bad("ppm"));
        }
        Ok(Ways {
            ppm,
            gas: Gas::of(q)?,
            area: q.get("area") == Some("1"),
            tops: (q.get("tops") == Some("1"))
                .then(|| Tops::of(q))
                .transpose()?,
        })
    }
}

/// `/api/mobility` with `ions` (a JSON list of `[id, mz, rt0, rt1, z]`, times in minutes, `lo, hi` after them for a band), `ppm` (20), `gas`, `temp`,
/// `level` (1). The answer has `[id, mobility, width, ccs]` for each ion with a signal, in the order of the request; `width` and `ccs` can be null. With
/// `calibration` in it the CCS is that of the run's own calibration, and `gas` and `temp` have no part in it. With `area=1` the area, the height and the time of the apex of the chromatogram follow; with `tops=1` (`valley`, `top`) the list of the ends between the
/// separate tops of the mobilogram, empty for one top.
pub fn route<R: ReadAt, S: Scansioni + ?Sized>(
    r: &Routes<R>,
    q: &Query,
    src: &mut S,
) -> Result<String> {
    let ions = ions(q.get("ions").unwrap_or("[]"))?;
    let (ways, level) = (Ways::of(q)?, q.level());
    // by the start of the window, so that a scan is read once and dropped when no later ion can need it
    let mut order: Vec<usize> = (0..ions.len()).collect();
    let start = |i: usize| ions.get(i).map_or(0.0, |x| x.rt.0);
    crate::sortc::slice_by(&mut order, |a, b| start(*a).total_cmp(&start(*b)));
    let mut held: BTreeMap<usize, Option<Points>> = BTreeMap::new();
    let mut found: Vec<Option<Found>> = ions.iter().map(|_| None).collect();
    let (mut unit, mut curve) = ("", None);
    for i in order {
        let Some(ion) = ions.get(i) else { continue };
        let scans = chosen(r, level, ion.rt)?;
        let first = scans.first().copied().unwrap_or(0);
        held.retain(|k, _| *k >= first);
        for k in &scans {
            if let (false, Some(sc)) = (held.contains_key(k), r.idx.scans.get(*k)) {
                held.insert(*k, points(src, sc)?);
            }
        }
        let at = scans.iter();
        let at: Vec<_> = at
            .filter_map(|k| Some((r.idx.scans.get(*k)?, held.get(k)?)))
            .collect();
        if let Some(f) = found.get_mut(i) {
            *f = one(ion, &at, &ways, &mut unit, &mut curve);
        }
    }
    if unit.is_empty() && !ions.is_empty() {
        return Err(Error::new("err.mobility.none"));
    }
    let mut o = Out::default();
    o.raw("{\"schema\":\"mobility-rows/1\",\"unit\":").str(unit);
    o.raw(",\"ppm\":").num(ways.ppm);
    ways.gas.write(&mut o);
    if let Some(c) = curve {
        c.write(o.raw(",\"calibration\":"));
    }
    o.raw(",\"rows\":[");
    let rows = ions.iter().zip(&found);
    let rows = rows.filter_map(|(i, f)| Some((i, f.as_ref()?)));
    for (n, (ion, f)) in rows.enumerate() {
        o.raw(if n > 0 { ",[" } else { "[" }).int(i64::from(ion.id));
        for (v, digits) in f.apex.iter().zip([6, 6, 3]) {
            o.raw(",");
            match v {
                Some(v) => o.num(round(*v, digits)),
                None => o.raw("null"),
            };
        }
        if ways.area {
            for (v, digits) in f.area().iter().zip([6, 6, 6]) {
                o.raw(",").num(round(*v, digits));
            }
        }
        if ways.tops.is_some() {
            o.raw(",[");
            for (k, v) in f.ends.iter().enumerate() {
                o.raw(if k > 0 { "," } else { "" }).num(*v);
            }
            o.raw("]");
        }
        o.raw("]");
    }
    o.raw("]}");
    Ok(o.0)
}
