//! The map routes of the session over unit-resolution centroid files, from their indexes: `api/map`, `api/mapsnap`, `api/mappunti`,
//! `api/mappunti3d` (`_map`, `_map_points`, `_map_sticks` of `mzlab/api_aiuti.py`), for unit-resolution and high-resolution files, centroids
//! or profile points. `Ok(None)` = Python's: a parameter that Python must reject with its own error.

use std::collections::HashMap;
use std::sync::Arc;

use base64::Engine;

use crate::error::Result;
use crate::idxread::ReadAt;
use crate::iteminfo::group_is_hr;
use crate::json::Value;
use crate::jsonb::{floats, opt, text, Obj};
use crate::mapgrid::{diff_tolerant_scaled, map_cells, map_cells_hr, psum32, py_round, rt_groups, session_grid, subtract_constant, Grid, Point};
use crate::originroute::ItemMeta;
use crate::routes::{Query, Routes};

const STICKS_MAX: usize = 200_000;
/// The cells of a region follow the canvas (width x height at up to twice the pixel ratio): at most 2048 x 1024 `f32` cells = 8 MB.
const REGION_RT_MAX: i64 = 2048;
const REGION_MZ_MAX: i64 = 1024;

type Table<R> = HashMap<u32, Routes<R>>;

/// What the page asks of `api/map`.
struct Ask {
    level: u8,
    mean: bool,
    bg: bool,
    stretch: Option<(f64, f64)>,
    /// (rt0, rt1, mz0, mz1, nrt, nmz) of a region; None = the grid of the session.
    region: Option<(f64, f64, f64, f64, usize, usize)>,
    /// `mzscale=log` was asked; in force (cells of equal ppm) only for a region of a file read as high resolution.
    log: bool,
}

fn number(q: &Query, k: &str) -> Option<f64> {
    q.num(k).ok().flatten()
}

fn index(q: &Query, k: &str) -> Option<i64> {
    q.some(k)?.parse().ok()
}

fn b64(bytes: &[u8]) -> Value {
    Value::Str(base64::engine::general_purpose::STANDARD.encode(bytes))
}

fn f32s(a: &[f32]) -> Value {
    Value::Str(crate::mapgrid::f32_b64(a))
}

/// Every file of the session has its index (an item without a route is an MRM file).
fn indexed<R: ReadAt>(items: &[ItemMeta], routes: &Table<R>) -> bool {
    items.iter().all(|it| routes.contains_key(&it.slot) || !it.full)
}

fn route<'a, R: ReadAt>(items: &[ItemMeta], routes: &'a mut Table<R>, k: i64) -> Option<&'a mut Routes<R>> {
    let it = items.get(usize::try_from(k).ok()?)?;
    routes.get_mut(&it.slot)
}

/// The m/z window the method declares, for the survey scans of a unit-resolution file (centroids have points only where there is a peak, so the peaks alone
/// would move the axis from file to file); empty for MS2, high resolution and an index that does not say.
pub(crate) fn declared_survey_window<R: ReadAt>(r: &Routes<R>, level: u8) -> Vec<f64> {
    match r.idx.declared_window() {
        Some((lo, hi)) if level == 1 && !group_is_hr(&r.idx.scans, true) => vec![lo, hi],
        _ => vec![],
    }
}

/// `Session.grid(level)` over the files of the session.
fn grid_of<R: ReadAt>(items: &[ItemMeta], routes: &mut Table<R>, level: u8) -> Result<Grid> {
    let (mut rts, mut mzs, mut hr) = (Vec::new(), Vec::new(), false);
    for it in items {
        let Some(r) = routes.get_mut(&it.slot) else { continue };
        let at: Vec<f64> = r.idx.scans.iter().filter(|s| s.level == level).map(|s| s.rt).collect();
        if at.is_empty() {
            continue;
        }
        hr |= group_is_hr(&r.idx.scans, level == 1);
        rts.push(at.iter().copied().fold(f64::INFINITY, f64::min));
        rts.push(at.iter().copied().fold(f64::NEG_INFINITY, f64::max));
        if let Some(si) = r.idx.section_of(level, None) {
            if let Some((lo, hi)) = r.idx.mz_range(si)? {
                mzs.extend([lo, hi]);
            }
            mzs.extend(declared_survey_window(r, level));
        }
    }
    Ok(session_grid(&rts, &mzs, hr))
}

fn parse_ask(q: &Query, with_ref: bool) -> Option<Ask> {
    let mean = match q.some("agg").unwrap_or(if with_ref { "mean" } else { "max" }) {
        "max" => false,
        "mean" => true,
        _ => return None,
    };
    if !matches!(q.some("mzscale").unwrap_or("lin"), "lin" | "log") {
        return None;
    }
    let bg = matches!(q.get("bg"), Some("1" | "true"));
    let stretch = match (q.some("bgrt0"), q.some("bgrt1")) {
        (Some(a), Some(b)) => Some((a.parse().ok()?, b.parse().ok()?)),
        _ => None,
    };
    let region = if q.some("rt0").is_some() {
        let (rt0, rt1, mz0, mz1) = (number(q, "rt0")?, number(q, "rt1")?, number(q, "mz0")?, number(q, "mz1")?);
        if !([rt0, rt1, mz0, mz1].into_iter().all(f64::is_finite)
            && (rt1 - rt0).is_finite() && rt1 > rt0 && mz1 > mz0 && mz0 > 0.0) {
            return None;
        }
        let axis = |k: &str, top: i64| q.get(k).map_or(Some(400), |v| v.parse::<i64>().ok()).map(|v| v.clamp(1, top) as usize);
        Some((rt0, rt1, mz0, mz1, axis("nrt", REGION_RT_MAX)?, axis("nmz", REGION_MZ_MAX)?))
    } else {
        None
    };
    Some(Ask { level: q.level(), mean, bg, stretch, region, log: q.some("mzscale") == Some("log") })
}

/// The map of file `k` on the grid `g` (`mz1` = end of the m/z axis), with the background taken away when asked.
fn one_map<R: ReadAt>(r: &mut Routes<R>, a: &Ask, g: &Grid, mz1: f64) -> Result<Arc<Vec<f32>>> {
    let m = match a.region {
        Some(_) => Arc::new(r.region_map_for(a.level, (g.rt0, g.rt1), g.nrt, (g.mz0, mz1), (g.nmz, a.log), a.mean, a.bg && a.stretch.is_none())?),
        None => r.ion_map(a.level, g, a.mean)?,
    };
    if !(a.bg || a.stretch.is_some()) {
        return Ok(m);
    }
    let bg = match a.stretch {
        Some(s) => r.stretch_background(a.level, s, (g.mz0, mz1), (g.nmz, a.log))?,
        None => r.run_background(a.level, (g.mz0, mz1), (g.nmz, a.log), a.mean)?,
    };
    Ok(Arc::new(subtract_constant(&m, g.nmz, &bg)))
}

/// `_map_factor`: the normalisation of a whole map before a comparison.
fn norm_factor<R: ReadAt>(r: &mut Routes<R>, a: &Ask, sg: &Grid, norm: &str) -> Result<f32> {
    if norm != "max" && norm != "tic" {
        return Ok(1.0);
    }
    let m = r.ion_map(a.level, sg, a.mean)?;
    let t = if norm == "max" { m.iter().copied().fold(0.0f32, f32::max) as f64 } else { psum32(&m) as f64 };
    Ok(if t > 0.0 { ((if norm == "max" { 1.0 } else { 1000.0 }) / t) as f32 } else { 1.0 })
}

fn extent_value(e: Option<((f64, f64), (f64, f64))>, window: Vec<f64>) -> Value {
    match e {
        Some((rt, mz)) => {
            let mz = window.iter().fold(mz, |(lo, hi), &w| (lo.min(w), hi.max(w)));
            Obj::new().put("rt", floats(&[rt.0, rt.1])).put("mz", floats(&[mz.0, mz.1])).done()
        }
        None => Obj::new().put("rt", Value::Null).put("mz", Value::Null).done(),
    }
}

/// The JSON of a map: the grid (with `dlog` for cells of equal ppm), what was asked, and (on the grid of the session) the extent of the data.
fn map_head(a: &Ask, g: &Grid, mz1: f64, hr: bool) -> Obj {
    let mut o = Obj::new().n("rt0", g.rt0).n("rt1", g.rt1).i("nrt", g.nrt as i64).n("mz0", g.mz0);
    o = if a.region.is_none() { o.n("dmz", g.dmz).i("nmz", g.nmz as i64) } else { o.n("mz1", mz1).i("nmz", g.nmz as i64) };
    if a.region.is_some() {
        o = if a.log { o.n("dlog", libm::log(mz1 / g.mz0) / g.nmz as f64) } else { o.n("dmz", g.dmz) };
    }
    o = o.i("level", a.level as i64).b("region", a.region.is_some()).put("agg", text(if a.mean { "mean" } else { "max" })).b("log", a.log);
    o.b("bg", a.bg || a.stretch.is_some()).put("bgstretch", a.stretch.map_or(Value::Null, |s| floats(&[s.0, s.1]))).b("hr", hr)
}

/// `api/map`: grid of the session or a region, optionally minus a reference file; `extent=1` (whole grid, no reference) gives the head and the extent only.
fn map<R: ReadAt>(items: &[ItemMeta], routes: &mut Table<R>, q: &Query) -> Result<Option<String>> {
    let (Some(k), refk) = (index(q, "k"), index(q, "ref")) else { return Ok(None) };
    if q.some("ref").is_some() && refk.is_none() {
        return Ok(None);
    }
    let Some(mut a) = parse_ask(q, refk.is_some()) else { return Ok(None) };
    if q.get("warm") == Some("1") && a.region.is_none() && !a.mean {
        // the page asks a file to get ready for its whole-file map while it is idle: the per-scan cells are built, nothing is sent
        let g = grid_of(items, routes, a.level)?;
        let Some(r) = route(items, routes, k) else { return Ok(None) };
        if q.get("steps") == Some("1") && let Some((share, _)) = r.step_scan_cells(a.level, &g)? {
            return Ok(Some(crate::jsonb::write(&Obj::new().b("warm", true).n("share", share).done())));
        }
        let built = r.warm_scan_cells(a.level, &g)?;
        return Ok(Some(crate::jsonb::write(&Obj::new().b("warm", built).done())));
    }
    let Some(r) = route(items, routes, k) else { return Ok(None) };
    let hr = group_is_hr(&r.idx.scans, a.level == 1);
    let (g, mz1) = match a.region {
        Some((rt0, rt1, mz0, mz1, nrt, nmz)) => {
            a.log &= hr;
            let (m0, m1, n) = if hr { (mz0, mz1, map_cells_hr(mz0, mz1, nmz, a.log)) } else { map_cells(mz0, mz1, nmz) };
            (Grid { rt0, rt1, nrt, mz0: m0, dmz: (m1 - m0) / n as f64, nmz: n }, m1)
        }
        None => {
            a.log = false;
            let g = grid_of(items, routes, a.level)?;
            (g, g.mz0 + g.nmz as f64 * g.dmz)
        }
    };
    let Some(r) = route(items, routes, k) else { return Ok(None) };
    if q.get("extent") == Some("1") && a.region.is_none() && refk.is_none() {
        // the page fixes the whole view from where every open file has data: the head and the extent only, no map is built or sent
        let o = map_head(&a, &g, mz1, hr).put("extent", extent_value(r.data_extent(a.level)?, declared_survey_window(r, a.level)));
        return Ok(Some(crate::jsonb::write(&o.done())));
    }
    // `steps=1`: a very long file gives the map of the peaks read so far with their `share` and the m/z `reached`, and the page asks again; the last answer is the plain one
    let share = if q.get("steps") == Some("1") && a.region.is_none() && !a.mean && refk.is_none() { r.step_scan_cells(a.level, &g)? } else { None };
    if let Some((share, reached)) = share {
        let m = r.map_so_far(a.level, &g, mz1, a.bg && a.stretch.is_none())?;
        let o = map_head(&a, &g, mz1, hr).put("extent", extent_value(r.data_extent(a.level)?, declared_survey_window(r, a.level)));
        return Ok(Some(crate::jsonb::write(&o.n("share", share).n("reached", reached).put("data", f32s(&m)).done())));
    }
    let mut m = one_map(r, &a, &g, mz1)?;
    let mut o = map_head(&a, &g, mz1, hr);
    if a.region.is_none() {
        o = o.put("extent", extent_value(r.data_extent(a.level)?, declared_survey_window(r, a.level)));
    }
    if let Some(rk) = refk {
        let norm = q.get("norm").unwrap_or("abs");
        // without a region `g` already is the grid of the session
        let sg = if a.region.is_none() { g } else { grid_of(items, routes, a.level)? };
        let rttol = number(q, "rttol").unwrap_or(0.1);
        let w = py_round(rttol / ((g.rt1 - g.rt0) / g.nrt as f64).max(1e-9)).max(0.0) as usize;
        let mut wm = 0;
        if a.log {
            let mztol = match q.num("mztol") {
                Ok(v) => v.unwrap_or(5.0),
                Err(_) => return Ok(None),
            };
            let dlog = libm::log(mz1 / g.mz0) / g.nmz as f64;
            wm = py_round(mztol * 1e-6 / dlog.max(1e-12)).clamp(0.0, 20.0) as usize;
        }
        let Some(rr) = route(items, routes, rk) else { return Ok(None) };
        let b = one_map(rr, &a, &g, mz1)?;
        let fb = norm_factor(rr, &a, &sg, norm)?;
        let Some(r) = route(items, routes, k) else { return Ok(None) };
        let fa = norm_factor(r, &a, &sg, norm)?;
        m = Arc::new(diff_tolerant_scaled(&m, fa, &b, fb, (g.nrt, g.nmz), (w, wm)));
        o = o.i("ref", rk).n("rttol", rttol).i("w", w as i64).i("wm", wm as i64);
    }
    Ok(Some(crate::jsonb::write(&o.put("data", f32s(&m)).done())))
}

fn cascade_ask(q: &Query) -> Option<(Ask, usize)> {
    if let Some(level) = q.get("level") {
        level.parse::<std::num::NonZeroU8>().ok()?;
    }
    let n = q.some("n").map_or(Some(15), |v| v.parse::<usize>().ok())?;
    if !(1..=100).contains(&n) {
        return None;
    }
    if q.get("fig").is_some_and(|f| cfg!(not(feature = "cascade-figure")) || f != "svg") {      // the engine .wasm has no figure (size limit)
        return None;
    }
    let bounds = ["rt0", "rt1", "mz0", "mz1"];
    if bounds.iter().any(|k| q.get(k).is_some()) && bounds.iter().any(|k| q.some(k).is_none()) {
        return None;
    }
    let mut a = parse_ask(q, false)?;
    if let Some((_, _, lo, hi, _, _)) = a.region && a.log && !(hi / lo).is_finite() {
        return None;
    }
    a.bg = q.get("bg") != Some("0");
    Some((a, n))
}

/// Validate the same cascade parameters as the route before opening a file.
pub fn valid_cascade_query(q: &Query) -> bool {
    cascade_ask(q).is_some()
}

/// `api/mapcascade`: the chromatogram cascade of file `k`: the top `n` m/z columns of its map (background taken away unless `bg=0`), each with its trace over RT.
/// Same grid, region and cells as `api/map` (`rt0..mz1`, `nrt`, `nmz`, `mzscale`, `agg`), so the channels are the ridges of the map the person sees.
fn cascade<R: ReadAt>(items: &[ItemMeta], routes: &mut Table<R>, q: &Query) -> Result<Option<String>> {
    let Some(k) = index(q, "k") else { return Ok(None) };
    let Some((mut a, n)) = cascade_ask(q) else { return Ok(None) };
    let Some(r) = route(items, routes, k) else { return Ok(None) };
    let hr = group_is_hr(&r.idx.scans, a.level == 1);
    let (g, mz1) = match a.region {
        Some((rt0, rt1, mz0, mz1, nrt, nmz)) => {
            a.log &= hr;
            let (m0, m1, c) = if hr { (mz0, mz1, map_cells_hr(mz0, mz1, nmz, a.log)) } else { map_cells(mz0, mz1, nmz) };
            (Grid { rt0, rt1, nrt, mz0: m0, dmz: (m1 - m0) / c as f64, nmz: c }, m1)
        }
        None => {
            a.log = false;
            let g = grid_of(items, routes, a.level)?;
            (g, g.mz0 + g.nmz as f64 * g.dmz)
        }
    };
    let Some(r) = route(items, routes, k) else { return Ok(None) };
    let m = one_map(r, &a, &g, mz1)?;
    let dlog = if a.log { libm::log(mz1 / g.mz0) / g.nmz as f64 } else { 0.0 };
    // A single separation applies to the whole grid. Use the coarsest relative
    // cell (the low end for a linear grid) and the map's 15 ppm HR width.
    let relative = if a.log { libm::expm1(dlog) } else { g.dmz / g.mz0 };
    let sep = cascade_separation(hr, relative);
    let picks = crate::mapcascade::pick(&m, g.nrt, g.nmz, n, sep);
    let centre = |j: usize| if a.log { g.mz0 * libm::exp((j as f64 + 0.5) * dlog) } else { g.mz0 + (j as f64 + 0.5) * g.dmz };
    let dt = (g.rt1 - g.rt0) / g.nrt as f64;
    let chans: Vec<Value> = picks
        .iter()
        .map(|p| {
            let trace: Vec<f32> = (0..g.nrt).map(|i| m[i * g.nmz + p.col]).collect();
            Obj::new().n("mz", centre(p.col)).n("height", p.height as f64).n("rt_apex", g.rt0 + (p.row as f64 + 0.5) * dt).i("col", p.col as i64).put("data", f32s(&trace)).done()
        })
        .collect();
    #[cfg(feature = "cascade-figure")]
    if q.get("fig") == Some("svg") {
        let rt = r.idx.section_of(a.level, r.pol).map_or(Ok(&[][..]), |si| r.idx.arrays(si).map(|x| x.rt.as_slice()))?;
        let sampled = sampled_rows(rt, &g, a.region.is_some());
        return crate::mapcascade::figure::from_grid(&m, (g.nrt, g.nmz), &picks, &centre, (g.rt0, g.rt1), hr, &sampled)
            .map(Some)
            .map_err(|_| crate::error::Error::new("err.request.badValue").with("name", "fig"));
    }
    let mut o = map_head(&a, &g, mz1, hr).i("n", n as i64).i("sep", sep as i64).put("channels", Value::Arr(chans));
    if q.get("sampled") == Some("1") {
        let rt = match r.idx.section_of(a.level, r.pol) {
            Some(si) => r.idx.arrays(si)?.rt.as_slice(),
            None => &[],
        };
        o = o.put("sampled", b64(&sampled_rows(rt, &g, a.region.is_some())));
    }
    Ok(Some(crate::jsonb::write(&o.done())))
}

/// One byte per RT row, independent of channel intensity and background subtraction.
fn sampled_rows(rt: &[f64], g: &Grid, region: bool) -> Vec<u8> {
    let mut sampled = vec![0; g.nrt];
    let span = g.rt1 - g.rt0;
    let span = if region { span } else { span.max(1e-9) };
    for &t in rt {
        if !region || (t >= g.rt0 && t < g.rt1) {
            sampled[crate::mapcells::scan_bin(t, g.rt0, span, g.nrt)] = 1;
        }
    }
    sampled
}

/// `api/mapsnap`: the local maximum near a click, `{}` when there is none.
fn snap<R: ReadAt>(items: &[ItemMeta], routes: &mut Table<R>, q: &Query) -> Result<Option<String>> {
    let (Some(k), Some(rt), Some(mz)) = (index(q, "k"), number(q, "rt"), number(q, "mz")) else { return Ok(None) };
    let Some(r) = route(items, routes, k) else { return Ok(None) };
    let found = r.snap(q.level(), rt, mz, number(q, "dmz").unwrap_or(1.0), number(q, "drt").unwrap_or(0.2), number(q, "wm").unwrap_or(1.0).max(0.0))?;
    let o = found.map_or_else(Obj::new, |(rt, mz)| Obj::new().n("rt", rt).n("mz", mz));
    Ok(Some(crate::jsonb::write(&o.done())))
}

fn median(v: &[f64]) -> f64 {
    crate::signal::median_or(v, f64::NAN)
}

/// The marked points "rt,mz;rt,mz;..."; None when one is not two numbers.
fn parse_points(s: &str) -> Option<Vec<(f64, f64)>> {
    let mut out = Vec::new();
    for p in s.split(';').filter(|p| !p.trim().is_empty()) {
        let (rt, mz) = p.split_once(',')?;
        out.push((rt.trim().parse().ok()?, mz.trim().parse().ok()?));
    }
    Some(out)
}

/// `map_measure` on this file: intensity at the apex (A) and S/N from the XIC of `c ± tol`.
fn measure<R: ReadAt>(r: &mut Routes<R>, level: u8, rt: f64, c: f64, tol: f64) -> Result<(f64, Option<f64>)> {
    let (rts, ya) = r.xic_arrays(c, tol, level)?;
    if rts.is_empty() {
        return Ok((0.0, None));
    }
    let i = rts.iter().enumerate().fold(0, |b, (j, v)| if (v - rt).abs() < (rts[b] - rt).abs() { j } else { b });
    let ia = ya[i];
    let med = median(&ya);
    let mad = median(&ya.iter().map(|v| (v - med).abs()).collect::<Vec<_>>()) * 1.4826;
    Ok((ia, (mad > 0.0).then(|| (ia - med) / mad)))
}

/// `api/mappunti`: the measures of the marked points, in groups of RT.
fn marked<R: ReadAt>(items: &[ItemMeta], routes: &mut Table<R>, q: &Query) -> Result<Option<String>> {
    let (Some(k), level) = (index(q, "k"), q.level()) else { return Ok(None) };
    let refk = index(q, "ref");
    let Some(pts) = parse_points(q.get("pts").unwrap_or("")) else { return Ok(None) };
    let ppm = number(q, "ppm").unwrap_or(0.0);
    let win = |mz: f64| if ppm > 0.0 { (mz, mz * ppm * 1e-6) } else { (py_round(mz) + 0.3, 0.5) };
    let Some(r) = route(items, routes, k) else { return Ok(None) };
    let mut rows = Vec::new();
    for &(rt, mz) in &pts {
        let (c, tol) = win(mz);
        let (ia, sn) = measure(r, level, rt, c, tol)?;
        rows.push(Point { rt, mz, ia, ib: None, sn, g: 0, dm: 0.0 });
    }
    if let Some(rk) = refk {
        let Some(rr) = route(items, routes, rk) else { return Ok(None) };
        for p in rows.iter_mut() {
            let (c, tol) = win(p.mz);
            let (rb, yb) = rr.xic_arrays(c, tol, level)?;
            p.ib = Some((0..rb.len()).filter(|&i| (rb[i] - p.rt).abs() <= 0.1).map(|i| yb[i]).fold(None, |m: Option<f64>, v| Some(m.map_or(v, |m| m.max(v)))).unwrap_or(0.0));
        }
    }
    rt_groups(&mut rows, number(q, "grp").unwrap_or(0.05));
    let out = rows.iter().map(|p| {
        let d = p.ib.map(|b| p.ia - b);
        let ratio = p.ib.filter(|&b| b != 0.0).map(|b| p.ia / b);
        Obj::new().n("rt", p.rt).n("mz", p.mz).n("ia", p.ia).put("ib", opt(p.ib)).put("sn", opt(p.sn)).i("g", p.g as i64).n("dm", p.dm).put("d", opt(d)).put("ratio", opt(ratio)).done()
    });
    Ok(Some(crate::jsonb::write(&Obj::new().put("rows", Value::Arr(out.collect())).done())))
}

/// `api/mappunti3d`: the true points of a region for the sticks of the 3D viewer.
fn sticks<R: ReadAt>(items: &[ItemMeta], routes: &mut Table<R>, q: &Query) -> Result<Option<String>> {
    let (Some(k), Some(rt0), Some(rt1), Some(mz0), Some(mz1)) = (index(q, "k"), number(q, "rt0"), number(q, "rt1"), number(q, "mz0"), number(q, "mz1")) else { return Ok(None) };
    let cap = match q.get("max") {
        None => STICKS_MAX,
        Some(v) => match v.parse::<i64>() {
            Ok(v) => v.clamp(1, STICKS_MAX as i64) as usize,
            Err(_) => return Ok(None),
        },
    };
    if !(rt1 > rt0 && mz1 > mz0) {
        return Ok(None);
    }
    let level = q.level();
    let Some(r) = route(items, routes, k) else { return Ok(None) };
    let s = r.sticks(level, (rt0, rt1), (mz0, mz1), cap)?;
    let o = Obj::new().i("k", k).i("level", level as i64).n("rt0", rt0).n("rt1", rt1).n("mz0", mz0).n("mz1", mz1).i("n", s.rt.len() as i64).i("total", s.total as i64);
    let mut mz = Vec::with_capacity(s.mz.len() * 8);
    s.mz.iter().for_each(|v| mz.extend_from_slice(&v.to_le_bytes()));
    Ok(Some(crate::jsonb::write(&o.put("rt", f32s(&s.rt)).put("mz", b64(&mz)).put("inten", f32s(&s.inten)).done())))
}

/// `api/maptiles`: the cells of the view from the pyramid of tiles of file `k` (rows = groups of 2^`tile_level` scans, cells of `dmz` Da from `mz0`).
fn tiles<R: ReadAt>(items: &[ItemMeta], routes: &mut Table<R>, q: &Query) -> Result<Option<String>> {
    let (Some(k), Some(rt0), Some(rt1), Some(mz0), Some(mz1)) = (index(q, "k"), number(q, "rt0"), number(q, "rt1"), number(q, "mz0"), number(q, "mz1")) else { return Ok(None) };
    if !(rt1 > rt0 && mz1 > mz0 && mz0 >= 0.0) {
        return Ok(None);
    }
    let axis = |k: &str, top: i64| q.get(k).map_or(Some(400), |v| v.parse::<i64>().ok()).map(|v| v.clamp(1, top) as usize);
    let (Some(nrt), Some(nmz)) = (axis("nrt", REGION_RT_MAX), axis("nmz", REGION_MZ_MAX)) else { return Ok(None) };
    let level = q.level();
    let Some(r) = route(items, routes, k) else { return Ok(None) };
    let Some(v) = r.tile_view(level, (rt0, rt1), (mz0, mz1), nrt, nmz)? else { return Ok(None) };
    let w = crate::maptiles::cell_width(v.tile_level);
    let o = Obj::new().i("k", k).i("level", level as i64).i("tile_level", v.tile_level as i64).i("step", 1i64 << v.tile_level).i("row0", v.row0 as i64).i("nrt", v.rows as i64).i("nmz", v.cols as i64);
    let o = o.n("mz0", v.col0 as f64 * w).n("dmz", w).put("rt", floats(&v.rt)).put("data", f32s(&v.data));
    Ok(Some(crate::jsonb::write(&o.done())))
}

/// Answer for one of the map routes, or `None` when Python must answer.
pub fn map_route<R: ReadAt>(path: &str, items: &[ItemMeta], routes: &mut Table<R>, q: &Query) -> Result<Option<String>> {
    if !matches!(path, "/api/map" | "/api/mapsnap" | "/api/mappunti" | "/api/mappunti3d" | "/api/maptiles" | "/api/mapcascade") || !indexed(items, routes) {
        return Ok(None);
    }
    match path {
        "/api/map" => map(items, routes, q),
        "/api/mapsnap" => snap(items, routes, q),
        "/api/mappunti" => marked(items, routes, q),
        "/api/maptiles" => tiles(items, routes, q),
        "/api/mapcascade" => cascade(items, routes, q),
        _ => sticks(items, routes, q),
    }
}

fn cascade_separation(hr: bool, relative: f64) -> usize {
    if hr && relative > 0.0 && relative <= 15e-6 / 2.0 { 2 } else { 0 }
}

#[test]
fn nominal_cells_keep_separated_hr_channels() {
    let m = [0.0, 5.0, 0.0, 3.0, 0.0];
    assert_eq!(crate::mapcascade::pick(&m, 1, 5, 15, cascade_separation(true, 0.1 / 100.0)).len(), 2);
    assert_eq!(cascade_separation(true, libm::expm1(5e-6)), 2);
    assert_eq!(cascade_separation(false, 5e-6), 0);
    assert_eq!(crate::mapcascade::pick(&m, 1, 5, 15, cascade_separation(true, 1.0)).len(), 2);
    assert_eq!(crate::mapcascade::pick(&m, 1, 5, 15, cascade_separation(true, 0.01 / 1500.0)).len(), 1);
}

#[test]
fn cascade_validates_explicit_levels() {
    assert!(valid_cascade_query(&Query::parse("level=2")));
    for bad in ["level=", "level=0", "level=256", "level=MS1"] {
        assert!(!valid_cascade_query(&Query::parse(bad)), "{bad}");
    }
}

#[test]
fn cascade_region_requires_all_four_bounds() {
    assert!(valid_cascade_query(&Query::parse("bg=0")));
    assert!(valid_cascade_query(&Query::parse(
        "rt0=1&rt1=2&mz0=300&mz1=400"
    )));
    for partial in [
        "rt0=0&rt1=1&mz0=1e-310&mz1=1e308&mzscale=log&bg=0",
        "rt0=-inf&rt1=inf&mz0=120&mz1=260&bg=0",
        "rt0=1&rt1=2&mz0=300&mz1=inf",
        "rt0=-1e308&rt1=1e308&mz0=120&mz1=260",
        "mz0=300&mz1=400&bg=0",
        "rt1=2",
        "rt0=&rt1=2&mz0=300&mz1=400",
        "rt0=1&rt1=2&mz0=300",
    ] {
        assert!(!valid_cascade_query(&Query::parse(partial)), "{partial}");
    }
}

#[test]
fn cascade_counts_scans_even_without_signal() {
    let g = Grid { rt0: 1.0, rt1: 6.0, nrt: 5, mz0: 100.0, dmz: 1.0, nmz: 2 };
    let rt = [0.5, 2.0, 2.5, 4.0, 6.0];
    assert_eq!(sampled_rows(&rt, &g, true), [0, 1, 0, 1, 0]);
    assert_eq!(sampled_rows(&rt, &g, false), [1, 1, 0, 1, 1]);
}
