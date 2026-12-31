//! Single scans of CENTROID files read from their source (`source::Scansioni`: the mzML by offset, the scan table of the index giving `start..end`
//! of each `<spectrum>`, or a vendor reader; the whole file is never held): `/api/spectra` (`App.spectra`: the scans `i0..=i1` of a level, each with its own centroids in high resolution, binned and
//! optionally merged by nominal mass otherwise), `/api/scan` (`Item.scan`: one scan as the file has it, with its parent and activation) and
//! `/api/scanavg` (`Item.scan_avg`: the mean of up to 200 scans on cells of 3 ppm, one line per ion, or 0.1 Da); both give the peaks of a PROFILE scan and its line
//! apart (`pmz`, `py`), never the points as peaks. `Ok(None)` = not answered here (`/api/spectra` of profile scans, a
//! scan the index does not know); a request the file cannot satisfy (a scan outside it, too many scans) is an error with the key of `App`.

use crate::error::{Error, Result};
use crate::hrstep::Own;
use crate::idxread::ReadAt;
use crate::iteminfo::{hr_profile, HrProfile};
use crate::json::{round, Out};
use crate::profspec::peaks_and_line;
use crate::routes::{Query, Routes};
use crate::source::Scansioni;
use crate::specpeaks::merge_unit;
use std::collections::{BTreeMap, HashMap};
use std::hash::{BuildHasherDefault, Hasher};

const MAX_SCANS: i64 = 60;
const MAX_AVERAGE: usize = 200;

impl<R: ReadAt> Routes<R> {
    /// The routes of this module; `None` = not answered here.
    pub fn mzml_route<M: Scansioni + ?Sized>(&mut self, path: &str, q: &Query, mzml: &mut M) -> Result<Option<String>> {
        if !self.has_scans() {
            return Ok(None);
        }
        self.prime_steps(mzml)?;
        self.with_opts(q, |r| r.mzml_route_in(path, q, mzml))
    }

    fn mzml_route_in<M: Scansioni + ?Sized>(&mut self, path: &str, q: &Query, mzml: &mut M) -> Result<Option<String>> {
        match path {
            "/api/spectrum" => match self.spectrum_exact(q, mzml)? {
                Some(a) => Ok(Some(a)),
                None => self.spectrum_with_scans(q, mzml),
            },
            "/api/spectra" => match self.spectra_centroids(q, mzml)? {
                Some(a) => Ok(Some(a)),
                None => self.spectra_profile_exact(q, mzml),
            },
            "/api/scan" => self.scan_route(q, mzml),
            "/api/scanavg" => self.scanavg_route(q, mzml),
            "/api/tic_ion" => self.tic_ion(q, mzml),
            "/api/msntree" => self.msntree_route(q, mzml),
            "/api/dda_window" => self.dda_window_src(q, mzml),
            // `steps`, asked by `rust-scans.js` for the two files of a background subtraction: nothing more than `prime_steps` above
            _ => Ok(None),
        }
    }

    /// `/api/spectra` of a level with centroids only.
    fn spectra_centroids<M: Scansioni + ?Sized>(&mut self, q: &Query, mzml: &mut M) -> Result<Option<String>> {
        let bin = q.num("bin")?.unwrap_or(0.1);
        let Some(p) = self.picked_scans(q, mzml, bin, false)? else { return Ok(None) };
        let mut o = Out::default();
        o.raw("{\"n\":").int(p.n as i64).raw(",\"scans\":[");
        for (k, r) in p.rows.iter().enumerate() {
            o.raw(if k > 0 { "," } else { "" }).raw("{\"i\":").int(r.j as i64).raw(",\"sid\":").int(r.sid);
            o.raw(",\"rt\":").num(round(r.rt, 4)).raw(",\"mode\":\"centroid\",\"mz\":").rounded(&r.mz, p.nd).raw(",\"y\":").levels(&r.y).raw("}");
        }
        o.raw("]}");
        Ok(Some(o.0))
    }

    /// The scans `i0..=i1` of a level of centroids as `App.spectra` / `App.scanbin` have them (`raw_filt`: with a filter the peaks are not binned).
    pub(crate) fn picked_scans<M: Scansioni + ?Sized>(&mut self, q: &Query, mzml: &mut M, bin: f64, raw_filt: bool) -> Result<Option<Picked>> {
        let (Some(i0), Some(i1)) = (int(q, "i0"), int(q, "i1")) else { return Ok(None) };
        let level = q.level();
        // one pass: the scans of the level and whether any of them (or, with none, any scan of the file) is profile
        let (mut nscans, mut level_profile, mut any_profile) = (0usize, false, false);
        for s in self.idx.scans.iter() {
            any_profile |= s.profile;
            if s.level == level {
                nscans += 1;
                level_profile |= s.profile;
            }
        }
        let pool_has_profile = if nscans > 0 {
            level_profile
        } else {
            any_profile
        };
        let hr = hr_profile(&self.idx.scans, level == 1, q.get("hr") != Some("0"));
        if pool_has_profile || nscans == 0 || !(hr.on || bin > 0.0) {
            return Ok(None);
        }
        let Some(si) = self.idx.section_of(level, self.pol) else { return Ok(None) };
        let precursor = q.num("prec")?.or(q.num("precursor")?);
        let tol = match precursor {
            Some(p) if level > 1 && p != 0.0 && hr.on => crate::hrroutes::precursor_tol(p, hr.ppm),
            _ => 0.6,
        };
        let filt = q.some("filt").or(q.some("filter"));
        let sel = self.selected(level, si, precursor, tol, filt)?;
        // the refusals of `App.spectra`, worded: the site has no other engine to ask
        if i0 > i1 {
            return Err(Error::new("err.scan.range"));
        }
        if i1 - i0 + 1 > MAX_SCANS {
            return Err(Error::new("err.scan.maxRequest").with("n", MAX_SCANS));
        }
        if i0 < 0 || i0 as usize >= sel.len() {
            return Err(Error::new("err.scan.outsideN").with("n", sel.len()));
        }
        let (ar, scans) = self.idx.arrays_scans(si)?;
        let merge = q.get("merge") != Some("0") && !hr.on;
        let mut rows = Vec::new();
        for j in i0 as usize..=(i1 as usize).min(sel.len() - 1) {
            let (sid, rt) = (ar.scan_ids[sel[j]], ar.rt[sel[j]]);
            let (mut mz, mut y) = mzml.spettro(&scans[sid as usize])?;
            if !hr.on && !mz.is_empty() && !(raw_filt && filt.is_some()) {
                (mz, y) = bin_cells(&mz, &y, bin);
            }
            if merge {
                (mz, y) = merge_unit(&mz, &y);
            }
            rows.push(PickedScan { j, sid, rt, mz, y });
        }
        Ok(Some(Picked { n: sel.len(), nd: if hr.on { hr.dec + 1 } else { 3 }, rows }))
    }

    /// `/api/scan`: one scan with its own centroids and what the file says about it.
    fn scan_route<M: Scansioni + ?Sized>(&mut self, q: &Query, mzml: &mut M) -> Result<Option<String>> {
        let Some(sid) = int(q, "sid") else { return Ok(None) };
        if sid < 0 || sid as usize >= self.idx.scans.len() {
            return Err(Error::new("err.scan.outside"));
        }
        let sid = sid as usize;
        let scans = &self.idx.scans;
        let s = &scans[sid];
        let parent = match s.parent {
            Some(p) if p < 0 || p as usize >= scans.len() => return Ok(None),
            p => p,
        };
        let hr = hr_profile(scans, s.level == 1, q.get("hr") != Some("0"));
        let d = hr.dec + 1;
        let ((mz, y), mobility) = mzml.spettro_mobilita(s)?;
        let extra = mzml.extra_arrays(s)?;
        // a profile scan answers its peaks and, apart, its line, as `/api/spectrum` does; not where the file gives a value per point
        let per_point = !extra.is_empty() || mobility.as_ref().is_some_and(|m| m.values.is_some());
        let level = s.level;
        let picked = if s.profile && !per_point { self.level_step(level)?.map(|(_, step)| peaks_and_line(&mz, &y, step, (1, 1.0), &hr, None)) } else { None };
        let scans = &self.idx.scans;
        let s = &scans[sid];
        let mut o = Out::default();
        o.raw("{\"sid\":").int(sid as i64).raw(",\"no\":").int(s.number(sid)).raw(",\"parent_no\":");
        match parent {
            Some(p) => o.int(scans[p as usize].number(p as usize)),
            None => o.raw("null"),
        };
        o.raw(",\"rt\":").num(round(s.rt, 4)).raw(",\"level\":").int(s.level as i64);
        match &picked {
            Some(p) => o.raw(",").raw(p),
            None => o.raw(",\"mz\":").rounded(&mz, d).raw(",\"y\":").levels(&y),
        };
        // `profile=1`: the points the reader keeps apart from the peaks above (the profile of a Thermo scan whose peaks are the maker's centroids)
        let apart = if q.get("profile") == Some("1") && !s.profile { mzml.profile_points(s)? } else { None };
        if let Some((pm, py)) = apart {
            o.raw(",\"pmz\":").rounded(&pm, d).raw(",\"py\":").levels(&py);
        }
        let at = |v: f64| round(v, d);
        let prec = s.precursor.filter(|p| *p != 0.0).map(at).or(s.iso.map(|(a, b)| at((a + b) / 2.0)));
        o.raw(",\"prec\":").opt(prec).raw(",\"lo\":").opt(s.iso.map(|i| at(i.0))).raw(",\"hi\":").opt(s.iso.map(|i| at(i.1)));
        // the ion a library search takes, only when it is not the value above
        if let Some(ion) = s.isolated_ion().map(at).filter(|m| Some(*m) != prec) {
            o.raw(",\"ion\":").num(ion);
        }
        // what the trio and the exported figure name the MS2 by, only when the selected ion was not isolated
        if let Some(named) = s.named_ion().map(at).filter(|m| Some(*m) != prec) {
            o.raw(",\"named\":").num(named);
        }
        o.raw(",\"act\":");
        match &s.act {
            Some(a) => o.str(a),
            None => o.raw("null"),
        };
        o.raw(",\"ce\":").opt(s.collision_energy).raw(",\"nce\":").raw(if self.nce() { "true" } else { "false" });
        o.raw(",\"res\":").opt(s.res).raw(",\"an\":");
        match &s.an {
            Some(a) => o.str(a),
            None => o.raw("null"),
        };
        o.raw(",\"parent\":");
        match parent {
            Some(p) => o.int(p),
            None => o.raw("null"),
        };
        o.raw(",\"filter\":").str(&s.filter).raw(",\"profile\":").raw(if s.profile { "true" } else { "false" });
        // a combined spectrum (sum, median or mean of scans) says where its time range ends
        if let Some(e) = s.rt_end() {
            o.raw(",\"rt_end\":").num(round(e, 4));
        }
        if let Some(m) = &mobility {
            write_mobility(&mut o, m, mz.len(), d, q.get("mobility") == Some("1"));
        }
        write_extra(&mut o, &extra);
        o.raw("}");
        Ok(Some(o.0))
    }

    /// `/api/scanavg`: the scans `sids` (at most 200, all of the level of the first) summed per cell, the intensity divided by the number of scans.
    fn scanavg_route<M: Scansioni + ?Sized>(&mut self, q: &Query, mzml: &mut M) -> Result<Option<String>> {
        let Some(list) = q.get("sids") else { return Ok(None) };
        let mut sids = Vec::new();
        for t in list.split(',').filter(|t| !t.is_empty()) {
            let Ok(v) = t.trim().parse::<i64>() else { return Ok(None) };
            sids.push(v);
        }
        if sids.len() > MAX_AVERAGE {
            return Err(Error::new("err.scan.maxAverage").with("n", MAX_AVERAGE));
        }
        let n_all = self.idx.scans.len() as i64;
        sids.retain(|s| *s >= 0 && *s < n_all);
        let Some(&first) = sids.first() else { return Err(Error::new("err.scan.noneValid")) };
        let level = self.idx.scans[first as usize].level;
        let hr = hr_profile(&self.idx.scans, level == 1, q.get("hr") != Some("0"));
        let cell = Cell::of(&hr);
        let n = sids.len() as f64;
        let div = if self.msn.opts.sum { 1.0 } else { n };
        // a level of profile scans: the points of all the scans on one grid, then the peaks, as `/api/spectrum` averages a window
        let grid = self.profile_level(level)?.map(|(_, step)| step);
        let mut points: Vec<(f64, f64, usize)> = Vec::new();
        // sums in the order of the concatenated arrays (np.bincount), the cells ordered (np.unique)
        let mut cells = Cells::default();
        let mut seen: Vec<Vec<i64>> = Vec::new();
        for (row, &sid) in sids.iter().enumerate() {
            let (mz, y) = mzml.spettro(&self.idx.scans[sid as usize])?;
            if grid.is_some() {
                points.extend(mz.into_iter().zip(y).map(|(m, v)| (m, v, row)));
                continue;
            }
            for (m, v) in mz.iter().zip(&y) {
                cells.add(cell.at(*m), *v, *m);
            }
            if hr.on {
                seen.push(mz.iter().map(|m| cell.at(*m)).collect());
            }
        }
        let rt = sids.iter().map(|&s| self.idx.scans[s as usize].rt).sum::<f64>() / n;
        let mut o = Out::default();
        o.raw("{\"sids\":[");
        for (k, s) in sids.iter().enumerate() {
            o.raw(if k > 0 { "," } else { "" }).int(*s);
        }
        o.raw("],\"level\":").int(level as i64).raw(",\"n\":").int(sids.len() as i64).raw(",\"rt\":").num(round(rt, 4));
        if let Some(step) = grid {
            crate::sortc::slice_by_key(&mut points, |p| p.0.to_bits());        // m/z above zero: the bits sort as the numbers
            let own = Own::of(sids.len(), points.iter().map(|p| (p.2, p.0)));
            let (mz, y): (Vec<f64>, Vec<f64>) = points.into_iter().map(|p| (p.0, p.1)).unzip();
            o.raw(",").raw(&peaks_and_line(&mz, &y, step, (sids.len(), div), &hr, Some(&own))).raw("}");
            return Ok(Some(o.0));
        }
        let mut keys = if hr.on && sids.len() > 1 { cells.keys.clone() } else { Vec::new() };
        let (mut mz, mut y) = cells.finish(div);
        if !keys.is_empty() {
            crate::sortc::slice_ord(&mut keys);
            let mut together = crate::linejoin::Together::default();
            for (pos, of) in seen.iter_mut().enumerate() {
                crate::sortc::slice_ord(of);
                of.iter().filter_map(|k| keys.binary_search(k).ok()).for_each(|k| together.see(pos, k));
            }
            (mz, y) = together.join(&mz, &y, hr.ppm);
        }
        o.raw(",\"mz\":").rounded(&mz, hr.dec + 1).raw(",\"y\":").means(&y).raw("}");
        Ok(Some(o.0))
    }

    /// The `nce` flag of the run (`Run.nce`), as `/api/dda` has it.
    pub fn nce(&self) -> bool {
        self.idx.run.get("nce").and_then(|v| v.bool()).unwrap_or(false)
    }
}

/// What `picked_scans` found: the number of scans of the kind, the decimals of the m/z and the scans asked for.
pub(crate) struct Picked {
    pub n: usize,
    pub nd: usize,
    pub rows: Vec<PickedScan>,
}

pub(crate) struct PickedScan {
    pub j: usize,
    pub sid: i64,
    pub rt: f64,
    pub mz: Vec<f64>,
    pub y: Vec<f64>,
}

/// Cells of 3 ppm in high resolution, of 0.1 Da otherwise (`Item.scan_avg`).
enum Cell {
    Ppm(f64),
    Da,
}

impl Cell {
    fn of(hr: &HrProfile) -> Cell {
        if hr.on {
            Cell::Ppm(libm::log1p(3e-6f64))
        } else {
            Cell::Da
        }
    }
    fn at(&self, m: f64) -> i64 {
        match self {
            Cell::Ppm(w) => (libm::log(m.max(1e-9)) / w).floor() as i64,
            Cell::Da => (m / 0.1).floor() as i64,
        }
    }
}

/// Hashes an `i64` cell number with one multiplication: the keys are small integers and the default hasher would cost more than the sum they index.
#[derive(Default)]
struct CellHash(u64);

impl Hasher for CellHash {
    fn write(&mut self, bytes: &[u8]) {
        for b in bytes {
            self.0 = (self.0 ^ u64::from(*b)).wrapping_mul(0x100000001b3);
        }
    }
    fn write_i64(&mut self, k: i64) {
        let h = (k as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15);
        self.0 = h ^ (h >> 32);
    }
    fn finish(&self) -> u64 {
        self.0
    }
}

/// The sums per cell of the peaks added one by one (intensity, intensity times m/z), each cell summed in the order its peaks come, read back with the cells ordered.
#[derive(Default, Clone)]
struct Cells {
    slot: HashMap<i64, usize, BuildHasherDefault<CellHash>>,
    keys: Vec<i64>,
    sums: Vec<crate::analysis::Acc>,
}

impl Cells {
    fn add(&mut self, key: i64, v: f64, m: f64) {
        let at = *self.slot.entry(key).or_insert_with(|| {
            self.keys.push(key);
            self.sums.push(Default::default());
            self.sums.len() - 1
        });
        self.sums[at].add(v, m);
    }
    /// (m/z weighted by intensity, intensity divided by `div`) per cell, the cells in increasing order.
    fn finish(mut self, div: f64) -> (Vec<f64>, Vec<f64>) {
        let mut order: Vec<(i64, usize)> = self.keys.iter().copied().zip(0..).collect();
        crate::sortc::slice_by_key(&mut order, |k| k.0);
        let (mut mz, mut y) = (
            Vec::with_capacity(order.len()),
            Vec::with_capacity(order.len()),
        );
        for (_, at) in order {
            let a = std::mem::take(&mut self.sums[at]);
            mz.push(a.mz());
            y.push(a.sy / div);
        }
        (mz, y)
    }
}

/// The ion mobility of a scan that has it: `mob` per peak (when the file gives an array as long as the peaks), `mob_scan` for the whole scan. Where
/// points of one m/z were added they are many times the peaks: they come only when asked (`mobility=1`), with their own m/z (`d` decimals) and y.
fn write_mobility(o: &mut Out, m: &crate::mzml::Mobility, peaks: usize, d: usize, asked: bool) {
    let points = m.apart.as_ref().filter(|_| asked);
    let n = points.map_or(peaks, |p| p.0.len());
    if let Some(v) = m.values.as_ref().filter(|v| v.len() == n && (asked || m.apart.is_none())) {
        o.raw(",\"mob_unit\":").str(m.unit).raw(",\"mob\":").rounded(v, 6);
        if let Some((mz, y)) = points {
            o.raw(",\"mob_mz\":").rounded(mz, d).raw(",\"mob_y\":").levels(y);
        }
    }
    if let Some((v, u)) = m.scan {
        o.raw(",\"mob_scan\":").num(round(v, 6)).raw(",\"mob_scan_unit\":").str(u);
    }
}

/// The arrays of a scan with one value per peak that are not m/z or intensity: `extra` = [{cv, name, values}], only when it has some.
fn write_extra(o: &mut Out, extra: &[crate::mzml::Extra]) {
    if !extra.is_empty() {
        o.raw(",\"extra\":[");
        for (k, e) in extra.iter().enumerate() {
            o.raw(if k > 0 { ",{\"cv\":" } else { "{\"cv\":" }).str(&e.cv).raw(",\"name\":").str(&e.name).raw(",\"values\":").floats(&e.values).raw("}");
        }
        o.raw("]");
    }
}

fn int(q: &Query, k: &str) -> Option<i64> {
    q.some(k)?.trim().parse().ok()
}

/// The peaks of one scan merged per bin of `bin` Da (`Item.scans`), m/z weighted by intensity.
pub(crate) fn bin_cells(mz: &[f64], y: &[f64], bin: f64) -> (Vec<f64>, Vec<f64>) {
    if let Some(out) = crate::analysis::bin_ascending(mz, y, bin) {
        return out;
    }
    let key = |m: f64| (m / bin).floor() as i64;
    let mut out = (Vec::new(), Vec::new());
    let mut push = |a: crate::analysis::Acc| {
        out.0.push(a.mz());
        out.1.push(a.sy);
    };
    let mut cells: BTreeMap<i64, crate::analysis::Acc> = BTreeMap::new();
    for (m, v) in mz.iter().zip(y) {
        cells.entry(key(*m)).or_default().add(*v, *m);
    }
    cells.values().for_each(|e| push(*e));
    out
}

#[cfg(test)]
mod tests;
