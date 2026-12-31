//! `/api/spectrum` with a background (`bgk`): the mean spectrum of a window minus the mean spectrum of another window, of the same file or of
//! another one (`App.spectrum` with `bg`, `Item.spectrum`, `differenza.subtract_spectrum`). The answer is drawn as lines (`diff`), never as a
//! profile. `Ok(None)` = Python's (a request it must refuse, a profile level the index cannot answer). A second background window
//! (`bgrt2`, `bgrt3`: before and after a peak) joins the first as one mean of all their scans; `bgev=1` adds the `bg` evidence (windows, scans,
//! lines clipped below zero, factor, tolerance).

use crate::error::{Error, Result};
use crate::hrpeaks::{hr_peaks, Made};
use crate::idxread::ReadAt;
use crate::iteminfo::hr_profile;
use crate::json::Out;
use crate::linejoin::Together;
use crate::nominalbin::{self, Rule};
use crate::profspec::{rint, window_tail};
use crate::routes::{Query, Routes};
use crate::specpeaks::{merge_unit, nominal};
use crate::spectrum::Binned;
use std::collections::BTreeMap;

/// What a request with a background asks (everything the file of the background needs from the main one).
pub struct DiffReq {
    level: u8,
    window: (f64, f64),
    /// `sid=N`: the one scan of the window to subtract from (`Opts::only`); the background keeps all of its scans.
    only: Option<usize>,
    precursor: Option<f64>,
    filt: Option<String>,
    bin: f64,
    hr_flag: bool,
    tol: f64,
    bg_k: usize,
    bg_window: (f64, f64),
    /// The second background window, if any (`bgrt2`, `bgrt3`).
    bg_window2: Option<(f64, f64)>,
    /// `bgev=1`: the answer carries the `bg` evidence member.
    ev: bool,
    factor: f64,
    /// `bgtol`; without it 5 ppm, or the tolerance of the file for the peaks of a profile.
    ppm: Option<f64>,
    clip: bool,
    /// `rebin` and `mzoff` of the request: each side is cut into bins (its own offset taken off) BEFORE the subtraction.
    rebin: Option<(Rule, Option<String>)>,
}

impl DiffReq {
    /// Item number of the background file (`bgk`).
    pub fn bg_k(&self) -> usize {
        self.bg_k
    }

    fn tol_ppm(&self, m: &Mean) -> f64 {
        self.ppm.unwrap_or(m.points.map_or(5.0, |p| p.1))
    }
}

/// The mean spectrum of a window, whether its cells were those of high resolution, and whether they were those of unit-resolution centroids.
pub struct Mean {
    b: Option<Binned>,
    hr_on: bool,
    unit: bool,
    /// The points of a high-resolution profile: the step of their grid and the tolerance of the file (ppm).
    points: Option<(f64, f64)>,
}

/// The share of the highest peak under which a peak of a profile is not listed (`profspec`).
const LEAST: f64 = 0.002;

impl Mean {
    /// Are the lines of one ion found by their exact m/z (ppm), not by the nominal mass?
    fn exact(&self) -> bool {
        self.hr_on || self.points.is_some()
    }
    /// The lines to subtract. The centroid of one ion moves between scans by more than a cell, so at unit resolution its cells are joined first, as
    /// the plain mean does: the strongest cell alone is only a part of the ion. A high-resolution profile gives its peaks, from `least` of the highest.
    fn lines(&self, least: f64) -> (Vec<f64>, Vec<f64>) {
        match &self.b {
            Some(b) if self.points.is_some() => {
                let (step, ppm) = self.points.unwrap_or_default();
                let made = Made { scans: b.n.max(1), ppm: if b.n > 1 { ppm } else { 0.0 }, own: b.own.as_ref() };
                hr_peaks(&b.mz, &b.y, step, made, least)
            }
            Some(b) if self.unit => merge_unit(&b.mz, &b.y),
            Some(b) => (b.mz.clone(), b.y.clone()),
            None => (vec![], vec![]),
        }
    }
}

impl<R: ReadAt> Routes<R> {
    /// `None` = not this case (no background asked, or a request Python must answer).
    pub fn diff_request(&mut self, q: &Query) -> Result<Option<DiffReq>> {
        let Some(bg_k) = q.some("bgk").and_then(|v| v.trim().parse::<usize>().ok()) else { return Ok(None) };
        let (Some(rt0), Some(rt1), Some(b0), Some(b1)) = (q.num("rt0")?, q.num("rt1")?, q.num("bgrt0")?, q.num("bgrt1")?) else { return Ok(None) };
        let level = q.level();
        let hr_flag = q.get("hr") != Some("0");
        let precursor = q.num("precursor")?;
        let (tol, _) = self.window_tol(level, precursor, hr_flag);
        let rebin = match q.some("rebin") {
            Some(t) => {
                let rule = Rule::parse(t).ok_or_else(|| Error::new("err.spectrum.rebin").with("value", t.to_string()))?;
                Some((rule, q.some("mzoff").map(String::from)))
            }
            None => None,
        };
        Ok(Some(DiffReq {
            level,
            window: (rt0.min(rt1), rt0.max(rt1)),
            only: q.get("sid").and_then(|v| v.parse().ok()),
            precursor,
            filt: q.some("filt").map(String::from),
            bin: q.num("bin")?.unwrap_or(0.1),
            hr_flag,
            tol,
            bg_k,
            bg_window: (b0.min(b1), b0.max(b1)),
            bg_window2: match (q.num("bgrt2")?, q.num("bgrt3")?) {
                (Some(a), Some(b)) => Some((a.min(b), a.max(b))),
                _ => None,
            },
            ev: q.get("bgev") == Some("1"),
            factor: q.num("bgf")?.unwrap_or(1.0),
            ppm: q.num("bgtol")?,
            clip: q.get("bgclip").unwrap_or("1") == "1",
            rebin,
        }))
    }

    /// `Item.ptol` and whether the centroids of the level are read as high resolution (`Item.hr_on`).
    fn window_tol(&self, level: u8, precursor: Option<f64>, hr_flag: bool) -> (f64, bool) {
        let scans = &self.idx.scans;
        let profile = scans.iter().filter(|s| s.level == level).any(|s| s.profile);
        let hr = hr_profile(scans, level == 1, hr_flag);
        let on = hr.on && !profile;
        match precursor {
            Some(p) if level > 1 && p != 0.0 && on => (crate::hrroutes::precursor_tol(p, hr.ppm), on),
            _ => (0.6, on),
        }
    }

    /// `Item._binned` of a window with the tolerance on the precursor given: `None` = Python's.
    pub fn mean_window(&mut self, r: &DiffReq, (lo, hi): (f64, f64), filt: Option<&str>) -> Result<Option<Mean>> {
        let Some((cell, hr_on)) = self.cell_rule(r)? else { return Ok(None) };
        let args = (r.precursor, r.tol);
        let hr = hr_profile(&self.idx.scans, r.level == 1, r.hr_flag);
        let points = match cell {
            Cell::Step(step) if hr.on => Some((step, hr.ppm)),
            _ => None,
        };
        Ok(Some(Mean { points, b: self.binned_lines(r.level, (lo, hi), args, filt, |m| cell.of(m), cell.join())?, hr_on, unit: matches!(cell, Cell::Bin(_)) }))
    }

    /// The mean background: one window, or the two windows as one mean of all their scans (`n` = both counts summed; the scan counts apart).
    fn mean_bg(&mut self, r: &DiffReq) -> Result<Option<(Mean, [usize; 2])>> {
        let Some(a) = self.mean_window(r, r.bg_window, None)? else { return Ok(None) };
        let n1 = a.b.as_ref().map_or(0, |b| b.n);
        let Some(w2) = r.bg_window2 else { return Ok(Some((a, [n1, 0]))) };
        let Some(b) = self.mean_window(r, w2, None)? else { return Ok(None) };
        let Some((cell, _)) = self.cell_rule(r)? else { return Ok(None) };
        let n2 = b.b.as_ref().map_or(0, |b| b.n);
        Ok(Some((Mean { b: merge(a.b, b.b, cell), ..a }, [n1, n2])))
    }

    /// How the peaks of a level are cut into cells (profile step, 3 ppm log cells at high resolution, `bin` Da), and whether that is high resolution.
    fn cell_rule(&mut self, r: &DiffReq) -> Result<Option<(Cell, bool)>> {
        let level = r.level;
        let pool_profile = {
            let of: Vec<_> = self.idx.scans.iter().filter(|s| s.level == level).collect();
            if of.is_empty() { self.idx.scans.iter().any(|s| s.profile) } else { of.iter().any(|s| s.profile) }
        };
        if pool_profile {
            let Some((_, step)) = self.profile_level(level)? else { return Ok(None) };
            return Ok(Some((Cell::Step(step), false)));
        }
        let (_, hr_on) = self.window_tol(level, r.precursor, r.hr_flag);
        let ppm = hr_profile(&self.idx.scans, level == 1, r.hr_flag).ppm;
        if hr_on {
            return Ok(Some((Cell::Log(libm::log1p(3e-6f64), ppm), true)));
        }
        Ok((r.bin > 0.0).then_some((Cell::Bin(r.bin), false)))
    }
}

/// The cell of an m/z (see `cell_rule`).
#[derive(Clone, Copy)]
enum Cell {
    Step(f64),
    /// The log width of a cell and the tolerance (ppm) of the pieces of one ion.
    Log(f64, f64),
    Bin(f64),
}

impl Cell {
    fn of(self, m: f64) -> i64 {
        match self {
            Cell::Step(s) => rint(s)(m),
            Cell::Log(c, _) => (libm::log(m.max(1e-9)) / c).floor() as i64,
            Cell::Bin(b) => (m / b).floor() as i64,
        }
    }
    fn join(self) -> Option<f64> {
        if let Cell::Log(_, ppm) = self { Some(ppm) } else { None }
    }
}

/// Two mean spectra of the same cells as the mean of all their scans: each cell's sum is `y * n` on each side, its m/z the intensity-weighted mean
/// (the plain mean when the sum is not positive), as one window over both would give.
fn merge(a: Option<Binned>, b: Option<Binned>, cell: Cell) -> Option<Binned> {
    let (a, b) = match (a, b) {
        (Some(a), Some(b)) => (a, b),
        (a, b) => return a.or(b),
    };
    let n = a.n + b.n;
    if n == 0 {
        return Some(a);
    }
    let mut cells: BTreeMap<i64, (crate::analysis::Acc, [bool; 2])> = BTreeMap::new();
    for (i, side) in [&a, &b].into_iter().enumerate() {
        for (&m, &v) in side.mz.iter().zip(&side.y) {
            let c = cells.entry(cell.of(m)).or_default();
            c.0.add(v * side.n as f64, m);
            c.1[i] = true;
        }
    }
    let (mut mz, mut y): (Vec<f64>, Vec<f64>) = cells.values().map(|c| (c.0.mz(), c.0.sy / n as f64)).unzip();
    if let Some(ppm) = cell.join() {
        // the two means, seen as two scans: an ion on the border of a cell can be on one side in each
        let mut t = Together::default();
        for (k, c) in cells.values().enumerate() {
            (0..2).filter(|&i| c.1[i]).for_each(|i| t.see(i, k));
        }
        (mz, y) = t.join(&mz, &y, ppm);
    }
    let mut sel = a.sel;
    sel.extend(b.sel);
    let mut scan_ids = a.scan_ids;
    scan_ids.extend(b.scan_ids);
    Some(Binned { mz, y, n, sel, in_win: vec![], scan_ids, no: None, own: a.own.or(b.own) })
}

/// The background of `req`: from the file `bg`, else the main file.
fn background<R: ReadAt>(main: &mut Routes<R>, bg: Option<&mut Routes<R>>, req: &DiffReq) -> Result<Option<(Mean, [usize; 2])>> {
    match bg {
        Some(other) => other.mean_bg(req),
        None => main.mean_bg(req),
    }
}

/// The answer for `req`: `bg` = the routes of the background file (`None` = the file itself).
pub fn spectrum_diff<R: ReadAt>(main: &mut Routes<R>, bg: Option<&mut Routes<R>>, req: &DiffReq) -> Result<Option<String>> {
    let before = std::mem::replace(&mut main.msn.opts.only, req.only);
    let m = main.mean_window(req, req.window, req.filt.as_deref());
    main.msn.opts.only = before;
    let Some(m) = m? else { return Ok(None) };
    if let Some((rule, mzoff)) = &req.rebin {
        return binned_diff(main, bg, req, m, (*rule, mzoff.as_deref()));
    }
    let (mut mz, mut y) = m.lines(LEAST);
    let (mut scans, mut clipped) = ([0, 0], (0usize, 0.0f64));
    if !mz.is_empty() {
        let Some((r, n)) = background(main, bg, req)? else { return Ok(None) };
        scans = n;
        // a background ion is taken off however low it is; what only the background has is listed from the same share as the peaks
        let (rmz, ry) = r.lines(0.0);
        if !rmz.is_empty() {
            let ppm = req.tol_ppm(&m);
            let mut rows = subtract(&mz, &y, (&rmz, &ry), (req.factor, !m.exact(), ppm));
            if m.points.is_some() {
                let least = -LEAST * req.factor * ry.iter().copied().fold(0.0, f64::max);
                rows.retain(|r| r.1 > 0.0 || r.1 <= least);
            }
            let rows = keep(rows, |r| r.1, req.clip, &mut clipped);
            (mz, y) = rows.into_iter().unzip();
        }
    }
    let mut o = Out::default();
    o.raw("{\"mode\":\"centroid\",\"diff\":true,\"mz\":").rounded(&mz, 4).raw(",\"y\":").means(&y);
    match &m.b {
        Some(b) => {
            o.raw(",\"scans\":").int(b.n as i64);
            window_tail(&mut o, b);
        }
        None => {
            o.raw(",\"scans\":0,\"i0\":null,\"i1\":null,\"n\":0");
        }
    }
    evidence(&mut o, req, scans, clipped, (if m.exact() { "ppm" } else { "nominal" }, req.tol_ppm(&m)));
    o.raw("}");
    Ok(Some(o.0))
}

/// Rows whose value is not zero; with `clip` only those above zero, the ones taken away counted with their summed (negative) value.
fn keep<T>(rows: Vec<T>, val: impl Fn(&T) -> f64, clip: bool, clipped: &mut (usize, f64)) -> Vec<T> {
    let mut out = Vec::with_capacity(rows.len());
    for r in rows {
        let v = val(&r);
        if v == 0.0 {
            continue;
        }
        if clip && v < 0.0 {
            clipped.0 += 1;
            clipped.1 += v;
            continue;
        }
        out.push(r);
    }
    out
}

/// `bgev=1`: the `bg` member, every choice of the subtraction written (`match`: `ppm` at high resolution, `nominal` mass, or the same `bin`).
fn evidence(o: &mut Out, req: &DiffReq, scans: [usize; 2], (n, sum): (usize, f64), (how, ppm): (&str, f64)) {
    if !req.ev {
        return;
    }
    let w = |o: &mut Out, (a, b): (f64, f64)| {
        o.raw("[").num(a).raw(",").num(b).raw("]");
    };
    o.raw(",\"bg\":{\"windows\":[");
    w(o, req.bg_window);
    if let Some(w2) = req.bg_window2 {
        o.raw(",");
        w(o, w2);
    }
    o.raw("],\"scans\":[").int(scans[0] as i64);
    if req.bg_window2.is_some() {
        o.raw(",").int(scans[1] as i64);
    }
    o.raw("],\"factor\":").num(req.factor).raw(",\"match\":\"").raw(how).raw("\",\"tol_ppm\":").num(ppm);
    o.raw(",\"clip\":").raw(if req.clip { "true" } else { "false" }).raw(",\"clipped\":").int(n as i64).raw(",\"clipped_sum\":");
    o.num((sum * 10.0).round() / 10.0).raw("}");
}

/// `rebin` with a background: the window and the blank are each cut into bins (each with its own `mzoff`, resolved on its own file) and the bins are
/// subtracted, factor and clip as for lines. Cutting first is the point: at unit resolution the two files split one fragment between two integers
/// differently, and a difference taken on the points leaves residues at the wrong bin. High resolution is `err.spectrum.rebin.hr`.
fn binned_diff<R: ReadAt>(main: &mut Routes<R>, mut bg: Option<&mut Routes<R>>, req: &DiffReq, m: Mean, (rule, mzoff): (Rule, Option<&str>)) -> Result<Option<String>> {
    if m.hr_on {
        return Err(Error::new("err.spectrum.rebin.hr"));
    }
    let rb = main.rebin_with(rule, mzoff)?;
    let a = m.b.as_ref().map_or_else(Vec::new, |b| nominalbin::rebin(&b.mz, &b.y, rule, rb.off.da));
    let brb = match bg.as_deref_mut() {
        Some(other) => other.rebin_with(rule, mzoff)?,
        None => main.rebin_with(rule, mzoff)?,
    };
    let Some((blank, scans)) = background(main, bg, req)? else { return Ok(None) };
    if blank.hr_on {
        return Err(Error::new("err.spectrum.rebin.hr"));
    }
    let b = blank.b.as_ref().filter(|b| b.n > 0).map_or_else(Vec::new, |b| nominalbin::rebin(&b.mz, &b.y, rule, brb.off.da));
    let mut clipped = (0, 0.0);
    let bins = keep(nominalbin::subtract_bins(&a, &b, req.factor, false), |b| b.y, req.clip, &mut clipped);
    let mut x = Out::default();
    x.raw(",\"diff\":true,\"order\":\"bin_then_subtract\",\"blank_mz_offset_da\":").num(brb.off.da).raw(",\"blank_mz_offset\":").raw(&brb.off.evidence_json());
    x.raw(",\"blank_scans\":").int(blank.b.as_ref().map_or(0, |b| b.n) as i64);
    evidence(&mut x, req, scans, clipped, ("bin", req.tol_ppm(&m)));
    Ok(Some(nominalbin::bins_doc(m.b.as_ref().unwrap_or(&Binned::none()), &rb, &bins, &x.0)))
}

/// `differenza.subtract_spectrum` with `(factor, unit, ppm)`: every line of the difference by m/z (zeros and negatives too: `keep` decides).
fn subtract(mz: &[f64], y: &[f64], (rmz, ry): (&[f64], &[f64]), (factor, unit, ppm): (f64, bool, f64)) -> Vec<(f64, f64)> {
    let ry: Vec<f64> = ry.iter().map(|v| v * factor).collect();
    let (om, oy) = if unit { subtract_unit(mz, y, rmz, &ry) } else { subtract_hr(mz, y, rmz, &ry, ppm) };
    crate::specpeaks::order_by_f64(&om, false).into_iter().map(|i| (om[i], oy[i])).collect()
}

/// The strongest line of each nominal mass (first one on a tie) of a list.
fn strongest(mz: &[f64], y: &[f64]) -> BTreeMap<i64, (f64, f64)> {
    let mut m: BTreeMap<i64, (f64, f64)> = BTreeMap::new();
    for (&x, &v) in mz.iter().zip(y) {
        let e = m.entry(nominal(x)).or_insert((x, v));
        if v > e.1 {
            *e = (x, v);
        }
    }
    m
}

/// Low resolution: a line of the sample and one of the reference on the same nominal mass cancel; the m/z kept is that of the stronger one.
fn subtract_unit(mz: &[f64], y: &[f64], rmz: &[f64], ry: &[f64]) -> (Vec<f64>, Vec<f64>) {
    let (a, b) = (strongest(mz, y), strongest(rmz, ry));
    let mut cells: Vec<i64> = a.keys().chain(b.keys()).copied().collect();
    crate::sortc::slice_ord(&mut cells);
    cells.dedup();
    let (mut om, mut oy) = (vec![], vec![]);
    for c in cells {
        let (ma, ya) = a.get(&c).copied().unzip();
        let (mb, yb) = b.get(&c).copied().unzip();
        let (va, vb) = (ya.unwrap_or(0.0), yb.unwrap_or(0.0));
        om.push(ma.filter(|_| mb.is_none() || va >= vb).unwrap_or_else(|| mb.unwrap()));
        oy.push(va - vb);
    }
    (om, oy)
}

/// High resolution: each sample line minus the strongest reference line within +-ppm, then the reference lines no sample line covers.
fn subtract_hr(mz: &[f64], y: &[f64], rmz: &[f64], ry: &[f64], ppm: f64) -> (Vec<f64>, Vec<f64>) {
    let o = crate::specpeaks::order_by_f64(rmz, false);
    let (rm, rv): (Vec<f64>, Vec<f64>) = o.iter().map(|&i| (rmz[i], ry[i])).unzip();
    let mut covered = vec![false; rm.len()];
    let mut oy = Vec::with_capacity(mz.len() + rm.len());
    for (&m, &v) in mz.iter().zip(y) {
        let w = m * ppm * 1e-6;
        let (lo, hi) = (rm.partition_point(|x| *x < m - w), rm.partition_point(|x| *x <= m + w));
        let top = rv[lo.min(hi)..hi].iter().copied().fold(None, |a: Option<f64>, x| Some(a.map_or(x, |a| a.max(x))));
        covered[lo.min(hi)..hi].iter_mut().for_each(|c| *c = true);
        oy.push(v - top.unwrap_or(0.0));
    }
    let mut om = mz.to_vec();
    for (i, c) in covered.iter().enumerate() {
        if !c {
            om.push(rm[i]);
            oy.push(-rv[i]);
        }
    }
    (om, oy)
}
