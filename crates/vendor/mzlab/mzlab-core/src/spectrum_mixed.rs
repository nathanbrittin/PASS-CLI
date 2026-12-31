//! The spectrum of a window that holds both profile and centroid scans of one MS level (an ion trap method that changes the kind of scan during the
//! run). The profile scans are summed on their own grid and their peaks found (`profile_peaks`), then these peaks and the centroids make one mean of
//! all the scans. The answer is a list of centroids and says how many scans of each kind it holds (`mixed`).

use crate::error::{Error, Result};
use crate::idxread::ReadAt;
use crate::iteminfo::HrProfile;
use crate::nominalbin::Rebin;
use crate::profspec::rint;
use crate::routes::Routes;
use crate::specpeaks::profile_peaks;
use crate::spectrum::{binned_json, Binned};
use std::collections::BTreeMap;

/// How the lines of the two kinds meet: 3 ppm cells at high resolution, else `bin` Da and the merge per nominal mass of the request.
pub(super) struct Lines<'a> {
    pub hr: &'a HrProfile,
    pub bin: f64,
    pub merge: bool,
    pub auto: bool,
}

impl<R: ReadAt> Routes<R> {
    /// The profile and the centroid scans of a window.
    pub(super) fn kinds_in(
        &mut self,
        level: u8,
        (lo, hi): (f64, f64),
        precursor: Option<f64>,
        filt: Option<&str>,
    ) -> Result<(usize, usize)> {
        let Some(s) = self.select_scans(level, lo, hi, (precursor, 0.6), filt)? else {
            return Ok((0, 0));
        };
        let profile = (s.ok.iter().zip(&s.scan_ids))
            .filter(|(ok, id)| **ok && self.idx.scans[**id as usize].profile)
            .count();
        Ok((profile, s.n - profile))
    }

    /// `binned_cells` of the scans of one kind only.
    fn of_kind(
        &mut self,
        profile: bool,
        f: impl FnOnce(&mut Self) -> Result<Option<Binned>>,
    ) -> Result<Binned> {
        let before = self.msn.opts.kind.replace(profile);
        let out = f(self);
        self.msn.opts.kind = before;
        Ok(out?.unwrap_or_else(Binned::none))
    }

    pub(super) fn mixed_spectrum(
        &mut self,
        level: u8,
        (lo, hi): (f64, f64),
        (precursor, filt): (Option<f64>, Option<&str>),
        l: Lines,
        rebin: Option<&Rebin>,
    ) -> Result<Option<String>> {
        if l.hr.on && rebin.is_some() {
            return Err(Error::new("err.spectrum.rebin.hr"));
        }
        if !l.hr.on && (l.bin.is_nan() || l.bin <= 0.0) {
            return Ok(None);
        }
        let prec = (precursor, 0.6);
        let width = Self::hr_cells(level, precursor, l.hr).1;
        let cell = |m: f64| {
            if l.hr.on {
                (libm::log(m.max(1e-9)) / width).floor() as i64
            } else {
                (m / l.bin).floor() as i64
            }
        };
        let Some((_, step)) = self.level_step(level)? else {
            return Ok(None);
        };
        let Some(all) = self.select_scans(level, lo, hi, prec, filt)? else {
            return Ok(None);
        };
        let mut p = self.of_kind(true, |r| {
            r.binned_cells(level, lo, hi, prec, filt, rint(step))
        })?;
        (p.mz, p.y) = profile_side(&p, step, l.hr, self.msn.opts.sum);
        let c = self.of_kind(false, |r| {
            r.binned_lines(
                level,
                (lo, hi),
                prec,
                filt,
                cell,
                l.hr.on.then_some(l.hr.ppm),
            )
        })?;
        // each side is the mean of its scans, or their sum (`mode=sum`)
        let sum = self.msn.opts.sum;
        let weight = |n: usize| if sum { 1.0 } else { n as f64 };
        let mut cells: BTreeMap<i64, crate::analysis::Acc> = BTreeMap::new();
        for side in [&p, &c] {
            for (&m, &y) in side.mz.iter().zip(&side.y) {
                cells.entry(cell(m)).or_default().add(y * weight(side.n), m);
            }
        }
        let (mz, y) = cells
            .values()
            .map(|a| (a.mz(), a.sy / weight(all.n)))
            .unzip();
        let b = Binned {
            mz,
            y,
            n: all.n,
            sel: all.sel,
            in_win: all.in_win,
            scan_ids: all.scan_ids,
            no: all.no,
            own: None,
        };
        let mut json = match rebin {
            Some(rb) => crate::nominalbin::bins_json(&b, rb),
            None if l.hr.on => binned_json(b, l.hr.dec + 1, false, false),
            None => binned_json(b, 3, l.merge, l.auto),
        };
        if let Some(end) = json.rfind('}') {
            json.insert_str(
                end,
                &format!(",\"mixed\":{{\"profile\":{},\"centroid\":{}}}", p.n, c.n),
            );
        }
        Ok(Some(json))
    }
}

/// The peaks of the profile scans of the window, by the rule of their resolution.
fn profile_side(p: &Binned, step: f64, hr: &HrProfile, sum: bool) -> (Vec<f64>, Vec<f64>) {
    if hr.on {
        let made = crate::hrpeaks::Made::of(hr, p.n, sum, p.own.as_ref());
        return crate::hrpeaks::hr_peaks(&p.mz, &p.y, step, made, 0.002);
    }
    profile_peaks(&p.mz, &p.y, 0.002)
}
