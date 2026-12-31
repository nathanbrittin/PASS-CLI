//! `/api/spectrum` for unit-resolution centroid files: the mean spectrum of a window of retention time (`Item.spectrum`, `_binned`, `window_scans`
//! and `_spec_json` of `mzlab/explore.py` / `mzlab/app.py`). Anything else (profile spectra, high resolution, a background to subtract) is Python's:
//! the route returns `None`.

use crate::error::{Error, Result};
use crate::idxread::ReadAt;
use crate::iteminfo::hr_profile;
use crate::json::{round, Out};
use crate::linejoin::Together;
use crate::routes::{Query, Routes};
use crate::specpeaks::merge_unit;

#[path = "spectrum_mixed.rs"]
mod mixed;

impl<R: ReadAt> Routes<R> {
    pub(crate) fn spectrum(&mut self, q: &Query) -> Result<Option<String>> {
        let (Some(rt0), Some(rt1)) = (q.num("rt0")?, q.num("rt1")?) else {
            return Ok(None);
        };
        if q.some("bgk").is_some() {
            return Ok(None);
        }
        let level = q.level();
        let precursor = q.num("precursor")?;
        let rebin = self.rebin_of(q)?;
        let bin = q.num("bin")?.unwrap_or(0.1);
        // merge=0 opts out, merge=1 forces; omitted is AUTO: unit-resolution centroids (this path) are merged per nominal mass
        let auto = !matches!(q.get("merge"), Some("0" | "1"));
        let merge = q.get("merge") != Some("0");
        let filt = q.some("filt");
        // the mode of the scans of this level (all of them when there is none): only centroids, and not high resolution
        let of_level: Vec<&crate::idxread::Scan> =
            self.idx.scans.iter().filter(|s| s.level == level).collect();
        if of_level.is_empty() && rebin.is_none() {
            return Ok(Some(EMPTY.into()));
        }
        let pool: Vec<&crate::idxread::Scan> = if of_level.is_empty() {
            self.idx.scans.iter().collect()
        } else {
            of_level
        };
        let nprof = pool.iter().filter(|s| s.profile).count();
        let (lo, hi) = (rt0.min(rt1), rt0.max(rt1));
        let mut mixed = false;
        if nprof != 0 && nprof != pool.len() {
            // a level with both kinds of scan: the window decides, a spectrum of one kind is read as that kind
            match self.kinds_in(level, (lo, hi), precursor, filt)? {
                (0, _) => {}
                (_, 0) => {
                    let Some((_, step)) = self.level_step(level)? else { return Ok(None) };
                    return Ok(Some(self.profile_spectrum(q, level, (lo, hi), step, rebin.as_ref())?));
                }
                _ => mixed = true,
            }
        } else if nprof != 0 {
            return match self.profile_level(level)? {
                Some((_, step)) => Ok(Some(self.profile_spectrum(q, level, (lo, hi), step, rebin.as_ref())?)),
                None => Ok(None),
            };
        }
        let hr = hr_profile(&self.idx.scans, level == 1, q.get("hr") != Some("0"));
        if mixed {
            return self.mixed_spectrum(level, (lo, hi), (precursor, filt), mixed::Lines { hr: &hr, bin, merge, auto }, rebin.as_ref());
        }
        if hr.on {
            if rebin.is_some() {
                return Err(Error::new("err.spectrum.rebin.hr"));
            }
            return self.hr_spectrum(level, (lo, hi), precursor, filt, &hr);
        }
        if !(bin > 0.0) {
            return Ok(None);
        }
        let m = self.binned(level, lo, hi, precursor, bin, filt)?;
        if let Some(rb) = &rebin {
            return Ok(Some(crate::nominalbin::bins_json(&m.unwrap_or_else(Binned::none), rb)));
        }
        let Some(m) = m else {
            return Ok(Some(EMPTY.into()));
        };
        Ok(Some(binned_json(m, 3, merge, auto)))
    }
}

/// The most cells of a summed spectrum (`mode=sum`).
pub(crate) const MAX_CELLS: usize = 2_000_000;

impl crate::msnroute::Filter<'_> {
    /// The one test of `filt` / `filter` on scan `i`: the filter string or the key of the scan, or the scans of an MSn node.
    pub(crate) fn passes(&self, i: usize, s: &crate::idxread::Scan) -> bool {
        match self {
            crate::msnroute::Filter::Testo(f) => s.filter == *f || s.key() == *f,
            crate::msnroute::Filter::Node(m) => m.get(i).copied().unwrap_or(false),
        }
    }
}

pub(crate) const EMPTY: &str = "{\"mode\":\"centroid\",\"mz\":[],\"y\":[],\"scans\":0,\"i0\":null,\"i1\":null,\"n\":0}";

impl Binned {
    /// A window with no scan of the level: no points.
    pub(crate) fn none() -> Binned {
        Binned { mz: vec![], y: vec![], n: 0, sel: vec![], in_win: vec![], scan_ids: vec![], no: None, own: None }
    }
}

impl<R: ReadAt> Routes<R> {
    /// Positions (in the section) of the scans that pass the filter and the precursor of a request (`_scan_ids`).
    pub(crate) fn selected(&mut self, level: u8, si: usize, precursor: Option<f64>, prec_tol: f64, filt: Option<&str>) -> Result<Vec<usize>> {
        let ar = self.idx.arrays(si)?.clone();
        let want_prec = if level > 1 { precursor } else { None };
        let fl = self.filtro(filt)?;
        Ok((0..ar.rt.len())
            .filter(|&j| {
                let id = ar.scan_ids[j] as usize;
                let s = &self.idx.scans[id];
                fl.as_ref().is_none_or(|f| f.passes(id, s)) && want_prec.is_none_or(|p| (s.prec(-1.0) - p).abs() <= prec_tol)
            })
            .collect())
    }

    /// `None` when the file has no section of `level`.
    pub(crate) fn binned(&mut self, level: u8, lo: f64, hi: f64, precursor: Option<f64>, bin: f64, filt: Option<&str>) -> Result<Option<Binned>> {
        self.binned_cells(level, lo, hi, (precursor, 0.6), filt, |m| (m / bin).floor() as i64)
    }

    /// Which scans a window takes, from the scan table and the per-scan arrays of the section only (no peak is read): `None` = no section of this level.
    pub(crate) fn select_scans(&mut self, level: u8, lo: f64, hi: f64, (precursor, prec_tol): (Option<f64>, f64), filt: Option<&str>) -> Result<Option<Selection>> {
        let Some(si) = self.idx.section_of(level, self.pol) else {
            return Ok(None);
        };
        let ar = self.idx.arrays(si)?.clone();
        let want_prec = if level > 1 { precursor } else { None };
        let fl = self.filtro(filt)?;
        let keep = |j: usize, idx: &crate::idxread::Index<R>| {
            let id = ar.scan_ids[j] as usize;
            let s = &idx.scans[id];
            fl.as_ref().is_none_or(|f| f.passes(id, s)) && want_prec.is_none_or(|p| (s.prec(-1.0) - p).abs() <= prec_tol)
        };
        let (only, kind) = (self.msn.opts.only, self.msn.opts.kind);
        // a scan asked by its number or by its channel may be one of a lock mass; the mean of a level takes none, though its scans keep their places
        let lock_too = fl.is_some() || only.is_some() || self.idx.trace_section(level, self.pol) == Some(si);
        // likewise the scans of the other type in a run that takes turns (`scanturn.rs`)
        let typed = if fl.is_none() && only.is_none() { self.scans_of_mean(level, (lo, hi))? } else { None };
        let in_window = |j: usize| typed.as_ref().is_none_or(|t| t[ar.scan_ids[j] as usize]) && (lock_too || !self.idx.scans[ar.scan_ids[j] as usize].is_lock()) && ar.rt[j] >= lo && ar.rt[j] <= hi && only.is_none_or(|i| ar.scan_ids[j] as usize == i)
            && kind.is_none_or(|p| self.idx.scans[ar.scan_ids[j] as usize].profile == p);
        let ok: Vec<bool> = (0..ar.rt.len())
            .map(|j| in_window(j) && keep(j, &self.idx))
            .collect();
        let n = ok.iter().filter(|b| **b).count();
        let sel: Vec<usize> = (0..ar.rt.len()).filter(|&j| keep(j, &self.idx)).collect();
        let in_win: Vec<usize> = sel
            .iter()
            .enumerate()
            .filter(|&(_, &j)| in_window(j))
            .map(|(i, _)| i)
            .collect();
        let no = match in_win[..] {
            [one] => usize::try_from(ar.scan_ids[sel[one]]).ok().and_then(|id| Some(self.idx.scans.get(id)?.number(id))),
            _ => None,
        };
        Ok(Some(Selection { si, ok, n, sel, in_win, scan_ids: ar.scan_ids, no }))
    }

    /// The mean spectrum of a window with the peaks summed per cell `cell(m/z)` (cells come in order because the peaks do).
    pub(crate) fn binned_cells(&mut self, level: u8, lo: f64, hi: f64, prec: (Option<f64>, f64), filt: Option<&str>, cell_of: impl Fn(f64) -> i64) -> Result<Option<Binned>> {
        self.binned_lines(level, (lo, hi), prec, filt, cell_of, None)
    }

    /// `binned_cells`; with `ppm` (high resolution) the cells that hold the pieces of one ion are joined (`linejoin.rs`).
    pub(crate) fn binned_lines(&mut self, level: u8, (lo, hi): (f64, f64), prec: (Option<f64>, f64), filt: Option<&str>, cell_of: impl Fn(f64) -> i64, ppm: Option<f64>) -> Result<Option<Binned>> {
        let Some(Selection { si, ok, n, sel, in_win, scan_ids, no }) = self.select_scans(level, lo, hi, prec, filt)? else {
            return Ok(None);
        };
        let (mut mz, mut y) = (vec![], vec![]);
        let mut own = (n > 1 && ppm.is_none()).then(|| crate::hrstep::OwnRead::new(ok.len()));
        // `mode=sum`: the sum per cell, not the mean (a spectrum of more than `MAX_CELLS` cells is refused rather than built)
        let (div, cap) = if self.msn.opts.sum { (1.0, MAX_CELLS) } else { (n as f64, usize::MAX) };
        if n > 0 {
            // the peaks come in order of m/z, so the cells of `floor(mz / bin)` come in order too
            let (mut cell, mut acc) = (i64::MIN, crate::analysis::Acc::default());
            let (mut cm, mut cy) = (vec![], vec![]);
            let mut together = ppm.map(|t| (Together::default(), t));
            self.window_peaks(si, &ok, n, |pos, m, v| {
                if !ok[pos] {
                    return;
                }
                let c = cell_of(m);
                if c != cell {
                    if cell != i64::MIN && cm.len() <= cap {
                        cm.push(acc.mz());
                        cy.push(acc.sy);
                    }
                    cell = c;
                    acc = Default::default();
                }
                acc.add(v, m);
                if let Some(o) = &mut own {
                    o.see(pos, m);
                }
                if let Some((t, _)) = &mut together {
                    t.see(pos, cm.len());
                }
            })?;
            if cell != i64::MIN {
                cm.push(acc.mz());
                cy.push(acc.sy);
            }
            if cm.len() > cap {
                return Err(Error::new("err.msn.cells").with("n", cap));
            }
            (mz, y) = match together {
                Some((t, ppm)) => t.join(&cm, &cy, ppm),
                None => (cm, cy),
            };
            y.iter_mut().for_each(|v| *v /= div);
        }
        Ok(Some(Binned { mz, y, n, sel, in_win, scan_ids, no, own: own.map(crate::hrstep::OwnRead::done) }))
    }
}

/// The scans a window takes: `n` in the window, `sel` (positions in the section) passing the filter, `in_win` (indices among `sel`) inside the window.
pub(crate) struct Selection {
    pub si: usize,
    pub ok: Vec<bool>,
    pub n: usize,
    pub sel: Vec<usize>,
    pub in_win: Vec<usize>,
    pub scan_ids: Vec<i64>,
    /// The number the instrument gave the scan (`Scan::number`), when the window holds one.
    pub no: Option<i64>,
}

/// The mean spectrum of a window, peaks merged within `bin` (`Item._binned`), not rounded.
pub(crate) struct Binned {
    pub mz: Vec<f64>,
    pub y: Vec<f64>,
    /// Scans of the window.
    pub n: usize,
    /// Positions (in the section) of the scans that pass the filter, and the indices among them that fall in the window.
    pub sel: Vec<usize>,
    pub in_win: Vec<usize>,
    pub scan_ids: Vec<i64>,
    /// The number the instrument gave the scan (`Scan::number`), when the window holds one.
    pub no: Option<i64>,
    /// The step between the points of one scan, for a mean of profile scans.
    pub own: Option<crate::hrstep::Own>,
}

/// The answer for a window: the peaks rounded to `nd` decimals (m/z) and 1 (intensity), the scans of the window and, for one scan, its number.
/// `auto`: the merge was the engine's own choice (the request did not say), which the answer states.
pub(crate) fn binned_json(m: Binned, nd: usize, merge: bool, auto: bool) -> String {
    let mut o = Out::default();
    let Binned { mut mz, mut y, n, sel, in_win, scan_ids, no, .. } = m;
    if merge {
        let (a, b) = merge_unit(&mz, &y);
        mz = a;
        y = b;
    }
    o.raw("{\"mode\":\"centroid\",\"mz\":[");
    for (i, v) in mz.iter().enumerate() {
        o.raw(if i > 0 { "," } else { "" }).num(round(*v, nd));
    }
    o.raw("],\"y\":").means(&y);
    o.raw(",\"scans\":").int(n as i64).raw(",\"i0\":");
    match in_win.first() {
        Some(i) => o.int(*i as i64),
        None => o.raw("null"),
    };
    o.raw(",\"i1\":");
    match in_win.last() {
        Some(i) => o.int(*i as i64),
        None => o.raw("null"),
    };
    o.raw(",\"n\":").int(sel.len() as i64);
    if in_win.len() == 1 {
        o.raw(",\"sid\":").int(scan_ids[sel[in_win[0]]]);
        if let Some(no) = no {
            o.raw(",\"no\":").int(no);
        }
    }
    if merge && auto {
        o.raw(",\"auto_merge\":true");
    }
    o.raw("}");
    o.0
}

#[cfg(test)]
mod tests {
    use super::*;

    fn two_centroids() -> Binned {
        Binned { mz: vec![364.0, 364.4], y: vec![1.0, 2.0], n: 1, sel: vec![0], in_win: vec![0], scan_ids: vec![0], no: Some(1), own: None }
    }

    #[test]
    fn auto_merge_is_stated_and_an_explicit_choice_is_not() {
        let auto = binned_json(two_centroids(), 3, true, true);
        assert!(auto.starts_with("{\"mode\":\"centroid\",\"mz\":[364.267],") && auto.ends_with(",\"auto_merge\":true}"), "{auto}");
        let forced = binned_json(two_centroids(), 3, true, false);
        assert!(forced.contains("\"mz\":[364.267]") && !forced.contains("auto_merge"), "{forced}");
        let off = binned_json(two_centroids(), 3, false, false);
        assert!(off.contains("\"mz\":[364,364.4]") && !off.contains("auto_merge"), "{off}");
    }
}
