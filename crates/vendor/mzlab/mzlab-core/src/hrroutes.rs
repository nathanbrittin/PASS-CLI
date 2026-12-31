//! High-resolution centroid files from the index: the mean spectrum of a window with cells of 3 ppm (`Item._binned` with `hr`) and the table of the
//! MS2 scans of a data-dependent file (`Item.dda`, `/api/dda`). A window that holds one scan is Python's (its own centroids are read from the file,
//! the peak table of a high-resolution file is single precision).

use crate::error::Result;
use crate::idxread::ReadAt;
use crate::iteminfo::{hr_profile, HrProfile};
use crate::json::{round, Out};
use crate::routes::{Query, Routes};
use crate::source::Scansioni;
use crate::spectrum::{binned_json, Binned, EMPTY};

/// Unknown polarity remains visible in either slot, as in the item index.
pub(crate) fn dda_polarity(polarity: i8, slot: Option<i8>) -> bool {
    polarity == 0 || slot.is_none_or(|p| p == polarity)
}

// Keep the physical IDs used by /api/scan even when a mixed file is split into polarity slots.
fn dda_ids(scans: &[crate::idxread::Scan], pol: Option<i8>) -> (Vec<usize>, Vec<usize>) {
    let (mut ms1, mut ms2) = (Vec::new(), Vec::new());
    for (i, s) in scans.iter().enumerate() {
        if !dda_polarity(s.polarity, pol) {
            continue;
        }
        if s.level == 1 {
            ms1.push(i);
        } else if s.level > 1 {
            ms2.push(i);
        }
    }
    (ms1, ms2)
}

/// Half width (Da) in which a scan of a high-resolution file has the precursor `p` of a request: the ppm of the file, at least 1 mDa. The list of precursors of a
/// file (`precursors`, `ms2_exps`) has one decimal, so a value written with one decimal stands for every precursor that rounds to it.
pub fn precursor_tol(p: f64, ppm: f64) -> f64 {
    (p * ppm * 1e-6).max(if crate::json::round(p, 1) == p { 0.0501 } else { 1e-3 })
}

impl<R: ReadAt> Routes<R> {
    pub(crate) fn hr_spectrum(&mut self, level: u8, win: (f64, f64), precursor: Option<f64>, filt: Option<&str>, hr: &HrProfile) -> Result<Option<String>> {
        let (prec, _) = Self::hr_cells(level, precursor, hr);
        // one scan: the answer is `spectrum_exact`'s, so the section is not walked here
        match self.select_scans(level, win.0, win.1, prec, filt)? {
            None => return Ok(Some(EMPTY.into())),
            Some(s) if s.n == 1 => return Ok(None),
            Some(_) => {}
        }
        Ok(match self.hr_window(level, win, precursor, filt, hr)? {
            None => Some(EMPTY.into()),
            Some(m) => Some(binned_json(m, hr.dec + 1, false, false)),
        })
    }

    /// `/api/spectrum` of a window that holds ONE scan of a high-resolution centroid file: the centroids of the scan as the file has them (the peak
    /// table is single precision), read from the mzML. `None` = not this case (the index answers, or Python does).
    pub fn spectrum_exact<M: Scansioni + ?Sized>(&mut self, q: &Query, mzml: &mut M) -> Result<Option<String>> {
        let (Some(rt0), Some(rt1)) = (q.num("rt0")?, q.num("rt1")?) else {
            return Ok(None);
        };
        let level = q.level();
        let hr = hr_profile(&self.idx.scans, level == 1, q.get("hr") != Some("0"));
        if q.some("bgk").is_some() || !hr.on {
            return Ok(None);
        }
        let of_kind = |p: bool| self.idx.scans.iter().any(|s| s.level == level && s.profile == p);
        let (profile, centroid) = (of_kind(true), of_kind(false));
        if profile && !centroid {
            return Ok(None);
        }
        let refused = q.some("rebin").is_some();
        if refused && !profile {
            return Err(crate::error::Error::new("err.spectrum.rebin.hr"));
        }
        let precursor = q.num("precursor")?;
        let (prec, _) = Self::hr_cells(level, precursor, &hr);
        let Some(sl) = self.select_scans(level, rt0.min(rt1), rt0.max(rt1), prec, q.some("filt"))? else {
            return Ok(None);
        };
        if sl.n != 1 || sl.in_win.len() != 1 {
            return Ok(None);
        }
        let sid = sl.scan_ids[sl.sel[sl.in_win[0]]] as usize;
        let Some(sc) = self.idx.scans.get(sid) else {
            return Ok(None);
        };
        // in a level with both kinds of scan, a profile scan is the index's; bins are refused for a centroid scan as in a level of centroids
        if sc.profile {
            return Ok(None);
        }
        if refused {
            return Err(crate::error::Error::new("err.spectrum.rebin.hr"));
        }
        // The index holds every peak of the scan as the mzML parse gives it (`mzidx::add` pushes `mz.len()` peaks, none dropped) and `spettro` returns
        // `min(mz.len, intensity.len)` of the same parse, so "the index has a peak of this scan" is implied by a non-empty `spettro`; the opposite
        // case (peaks in the index, none read) answers the same empty arrays. The index pass is not needed to decide.
        let (mz, y) = mzml.spettro(sc)?;
        let m = Binned { mz, y, n: sl.n, sel: sl.sel, in_win: sl.in_win, scan_ids: sl.scan_ids, no: sl.no, own: None };
        let mut json = binned_json(m, hr.dec + 1, false, false);
        // `profile=1`: the profile points a reader keeps apart from the centroids above, as `pmz` and `py` (a file without them answers as before)
        let apart = if q.get("profile") == Some("1") { mzml.profile_points(sc)? } else { None };
        if let (Some((pm, py)), Some(end)) = (apart, json.rfind('}')) {
            let mut o = crate::json::Out::default();
            o.raw(",\"pmz\":").rounded(&pm, hr.dec + 1).raw(",\"py\":").levels(&py);
            json.insert_str(end, &o.0);
        }
        Ok(Some(json))
    }

    /// The mean spectrum of a window of a high-resolution file: cells of 3 ppm, one line per ion, the precursor within the tolerance of the profile (ppm of the
    /// precursor, at least 1 mDa, as `Item.ptol`). `None` = the file has no scans of this level.
    fn hr_window(&mut self, level: u8, (lo, hi): (f64, f64), precursor: Option<f64>, filt: Option<&str>, hr: &HrProfile) -> Result<Option<Binned>> {
        let (prec, cell) = Self::hr_cells(level, precursor, hr);
        self.binned_lines(level, (lo, hi), prec, filt, |m| (libm::log(m.max(1e-9)) / cell).floor() as i64, Some(hr.ppm))
    }

    /// The precursor with its tolerance and the log width of a 3 ppm cell.
    pub(crate) fn hr_cells(level: u8, precursor: Option<f64>, hr: &HrProfile) -> ((Option<f64>, f64), f64) {
        let tol = match precursor {
            Some(p) if level > 1 && p != 0.0 => precursor_tol(p, hr.ppm),
            _ => 0.6,
        };
        ((precursor, tol), libm::log1p(3e-6f64))
    }

    /// `/api/dda`: every MS2 (and MSn) of the file with its parent, isolation window, activation, level and charge, in columns, plus the survey scans.
    pub(crate) fn dda(&self, q: &Query) -> Result<Option<String>> {
        let scans = &self.idx.scans;
        let d = hr_profile(scans, false, q.get("hr") != Some("0")).dec + 1;
        let (ms1, ms2) = dda_ids(scans, self.pol);
        let mut o = Out::default();
        let col = |o: &mut Out, key: &str, f: &dyn Fn(usize) -> Option<f64>, nd: Option<usize>| {
            o.raw(key).raw("[");
            for (n, &i) in ms2.iter().enumerate() {
                o.raw(if n > 0 { "," } else { "" }).opt(f(i).map(|v| nd.map_or(v, |nd| round(v, nd))));
            }
            o.raw("]");
        };
        o.raw("{\"sid\":[");
        for (n, i) in ms2.iter().enumerate() {
            o.raw(if n > 0 { "," } else { "" }).int(*i as i64);
        }
        o.raw("],");
        col(&mut o, "\"rt\":", &|i| Some(scans[i].rt), Some(4));
        o.raw(",\"no\":[");
        for (n, &i) in ms2.iter().enumerate() {
            o.raw(if n > 0 { "," } else { "" }).int(scans[i].number(i));
        }
        o.raw("],");
        let selected = |i: usize| scans[i].precursor.filter(|p| *p != 0.0).map(|m| round(m, d));
        col(&mut o, "\"prec\":", &selected, None);
        o.raw(",");
        col(&mut o, "\"tgt\":", &|i| scans[i].iso.map(|(a, b)| (a + b) / 2.0), Some(d));
        // only for a file where it is not always the selected one: the ion a library search takes (`ion`), the m/z the trio names an MS2 by (`named`)
        let ion = |i: usize| scans[i].isolated_ion().map(|m| round(m, d));
        let named = |i: usize| selected(i).and(scans[i].named_ion()).map(|m| round(m, d));
        for (key, of) in [("\"ion\":", &ion as &dyn Fn(usize) -> Option<f64>), ("\"named\":", &named)] {
            if ms2.iter().any(|&i| of(i) != selected(i)) {
                o.raw(",");
                col(&mut o, key, of, None);
            }
        }
        o.raw(",\"parent\":[");
        for (n, &i) in ms2.iter().enumerate() {
            o.raw(if n > 0 { "," } else { "" });
            match scans[i].parent {
                Some(p) => o.int(p),
                None => o.raw("null"),
            };
        }
        o.raw("],");
        let parent_rt = |i: usize| scans[i].parent.filter(|&p| p >= 0 && (p as usize) < scans.len()).map(|p| scans[p as usize].rt);
        col(&mut o, "\"prt\":", &parent_rt, Some(4));
        o.raw(",");
        col(&mut o, "\"lo\":", &|i| scans[i].iso.map(|(a, _)| a), Some(d));
        o.raw(",");
        col(&mut o, "\"hi\":", &|i| scans[i].iso.map(|(_, b)| b), Some(d));
        o.raw(",\"act\":[");
        for (n, &i) in ms2.iter().enumerate() {
            o.raw(if n > 0 { "," } else { "" });
            match &scans[i].act {
                Some(a) => o.str(a),
                None => o.raw("null"),
            };
        }
        o.raw("],\"lev\":[");
        for (n, &i) in ms2.iter().enumerate() {
            o.raw(if n > 0 { "," } else { "" }).int(scans[i].level as i64);
        }
        o.raw("],");
        col(&mut o, "\"z\":", &|i| scans[i].charge.map(|z| z as f64), None);
        o.raw(",");
        col(&mut o, "\"ce\":", &|i| scans[i].collision_energy, None);
        o.raw(",");
        col(&mut o, "\"pint\":", &|i| scans[i].pint, None);
        o.raw(",\"ms1\":{\"sid\":[");
        for (n, i) in ms1.iter().enumerate() {
            o.raw(if n > 0 { "," } else { "" }).int(*i as i64);
        }
        o.raw("],\"rt\":[");
        for (n, &i) in ms1.iter().enumerate() {
            o.raw(if n > 0 { "," } else { "" }).num(round(scans[i].rt, 4));
        }
        o.raw("]},\"nce\":").raw(if self.idx.run.get("nce").and_then(|v| v.bool()).unwrap_or(false) { "true" } else { "false" });
        o.raw("}");
        Ok(Some(o.0))
    }
}

#[test]
fn dda_polarity_slots_preserve_physical_scan_ids() {
    let scan = |level, polarity| crate::idxread::Scan {
        level,
        polarity,
        ..Default::default()
    };
    let scans = [
        scan(1, 1),
        scan(2, 1),
        scan(1, -1),
        scan(2, -1),
        scan(1, 0),
        scan(2, 0),
    ];
    assert_eq!(dda_ids(&scans, Some(1)), (vec![0, 4], vec![1, 5]));
    assert_eq!(dda_ids(&scans, Some(-1)), (vec![2, 4], vec![3, 5]));
    assert_eq!(dda_ids(&scans, None), (vec![0, 2, 4], vec![1, 3, 5]));
}
