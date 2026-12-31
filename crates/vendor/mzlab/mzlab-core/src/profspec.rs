//! Spectra of PROFILE files from the index (`/api/spectrum` and `/api/spectra` of Python for a file whose scans are all profile): the points
//! of the window are summed on the grid of the instrument (`rint(m/z / step)`), the peaks are found by `specpeaks::profile_peaks` and the line
//! gets back the zeros the converter left out (`pad_zeros`). `Ok(None)` = Python's (a level with centroids or mixed, single-precision sections,
//! a spacing that cannot be read, a request Python must refuse).

use crate::error::Result;
use crate::hrscans::bin_cells;
use crate::idxread::{ReadAt, Scan};
use crate::hrpeaks::{hr_peaks, hr_zeros, Made};
use crate::hrstep::Own;
use crate::iteminfo::{hr_profile, HrProfile};
use crate::json::{round, Out};
use crate::routes::{Query, Routes};
use crate::source::Scansioni;
use crate::specpeaks::{merge_unit, pad_zeros, profile_peaks};

const MAX_SCANS: usize = 60;
/// The scans of a single-precision profile level read, at most, to find the spacing of its points.
const STEP_SCANS: usize = 500;
/// The spacing of points that lie closer than the engine tells apart (gaps under 1e-4 Da), or of a level with no gap at all.
pub(crate) const FINEST: f64 = 1e-4;

impl<R: ReadAt> Routes<R> {
    /// m/z and intensity of the scans at the section positions `positions`, each in table order (m/z ascending).
    pub fn scan_points(&mut self, si: usize, positions: &[usize]) -> Result<Vec<(Vec<f64>, Vec<f64>)>> {
        let mut out = vec![(Vec::new(), Vec::new()); positions.len()];
        if positions.is_empty() {
            return Ok(out);
        }
        let mut lut = vec![u32::MAX; self.idx.sections[si].n_scans];
        for (k, &p) in positions.iter().enumerate() {
            if p < lut.len() {
                lut[p] = k as u32;
            }
        }
        self.idx.each_peak_for(si, &lut, |k, mz, y| {
            out[k].0.push(mz);
            out[k].1.push(y);
        })?;
        Ok(out)
    }

    /// `Item._step`: the spacing of the points, read from up to 20 scans in the middle of the run (the shortest gap above 1e-4 Da, to 4 decimals).
    pub fn point_step(&mut self, si: usize) -> Result<Option<f64>> {
        let n_scans = self.idx.arrays(si)?.scan_ids.len();
        let mid = n_scans / 2;
        let positions: Vec<usize> = (mid..n_scans.min(mid + 20)).collect();
        for pts in self.scan_points(si, &positions)? {
            if pts.0.len() > 20 {
                return Ok(step_of(&pts.0));
            }
        }
        // A converter that leaves the zero bins out (the `.wiff` reader) gives baseline scans of a few points: when none of the 20 has more than 20, the
        // spacing is read from the scans of the whole section that do (up to 20, the shortest gap of all). When no scan has that many (the product-ion
        // and EPI scans of a 3200 QTRAP keep a handful of points each), `sparse_step`.
        // Streams `(pos, mz)` in `O(n_scans)` memory instead of loading all scans' peak vectors into RAM at once; the first 20 points of each scan
        // (all of them in a section that `sparse_step` reads) are kept with their gaps.
        let n_peaks = self.idx.sections[si].n_peaks;
        let mut last = vec![f64::NAN; n_scans];
        let mut min_gap = vec![f64::INFINITY; n_scans];
        let mut count = vec![0u32; n_scans];
        let (mut inner, mut all) = (Vec::new(), Vec::new());
        self.idx.each_mz(si, 0, n_peaks, |p, mz| {
            if p < n_scans {
                let d = mz - last[p];
                if d > 1e-4 && d < min_gap[p] {
                    min_gap[p] = d;
                }
                if count[p] < 20 {
                    inner.push(d);
                    all.push(mz);
                }
                last[p] = mz;
                count[p] += 1;
            }
        })?;
        let (mut gap, mut used) = (f64::INFINITY, 0);
        for p in 0..n_scans {
            if count[p] > 20 && used < 20 {
                used += 1;
                gap = gap.min(min_gap[p]);
            }
        }
        if used > 0 {
            return Ok(gap_step(gap));
        }
        Ok(gap_step(sparse_step(inner, all)))
    }

    /// The spacing of the profile points of `level` when ALL its scans are profile and the file can be answered here.
    pub fn profile_level(&mut self, level: u8) -> Result<Option<(usize, f64)>> {
        let of_level: Vec<&Scan> = self.idx.scans.iter().filter(|s| s.level == level).collect();
        let pool: Vec<&Scan> = if of_level.is_empty() { self.idx.scans.iter().collect() } else { of_level };
        if pool.is_empty() || pool.iter().any(|s| !s.profile) || of_level_count(&self.idx.scans, level) == 0 {
            return Ok(None);
        }
        self.level_step(level)
    }

    /// The section of `level` and the spacing of its profile scans, also when the level holds centroid scans too.
    pub(crate) fn level_step(&mut self, level: u8) -> Result<Option<(usize, f64)>> {
        let Some(si) = self.idx.section_of(level, self.pol) else { return Ok(None) };
        if let Some((_, st)) = self.steps.iter().find(|(l, _)| *l == level) {
            return Ok(st.map(|s| (si, s)));
        }
        if self.idx.sections[si].f4 {
            return Ok(None); // the points of a single-precision section are not the ones the spacing is read from: `prime_steps` reads them from the mzML
        }
        let ar = self.idx.arrays(si)?.clone();
        let of_kind: Vec<usize> = (0..ar.scan_ids.len()).filter(|&j| self.idx.scans[ar.scan_ids[j] as usize].profile).collect();
        let st = if of_kind.len() == ar.scan_ids.len() {
            self.point_step(si)?
        } else {
            // centroids have no spacing: only the profile scans are read
            let mut r = StepRead::default();
            let some: Vec<usize> = middle_first(&of_kind).collect();
            for (mz, _) in self.scan_points(si, &some)? {
                if r.done(mz) {
                    break;
                }
            }
            r.step()
        };
        let st = st.unwrap_or(FINEST);
        self.steps.push((level, Some(st)));
        Ok(Some((si, st)))
    }

    /// The spacing of the profile levels whose peak table is single precision (high-resolution survey scans), read from the exact points of the mzML
    /// as `Item._step` does (the index cannot give it: its m/z are rounded to single precision). A no-op for every other level.
    pub fn prime_steps<M: Scansioni + ?Sized>(&mut self, mzml: &mut M) -> Result<()> {
        let mut levels: Vec<u8> = self.idx.scans.iter().map(|s| s.level).collect();
        crate::sortc::slice_ord(&mut levels);
        levels.dedup();
        for level in levels {
            let f4 = self.idx.section_of(level, self.pol).is_some_and(|si| self.idx.sections[si].f4);
            if !f4 || self.steps.iter().any(|(l, _)| *l == level) {
                continue;
            }
            let ids: Vec<usize> = (0..self.idx.scans.len()).filter(|&i| self.idx.scans[i].level == level && self.idx.scans[i].profile).collect();
            if ids.is_empty() {
                continue;
            }
            // the middle of the run first, as `point_step`; a sparse file (ion mobility scans of a few points) has its full scans elsewhere, or none
            let mut r = StepRead::default();
            for i in middle_first(&ids) {
                if r.done(mzml.spettro(&self.idx.scans[i])?.0) {
                    break;
                }
            }
            self.steps.push((level, Some(r.step().unwrap_or(FINEST))));
        }
        Ok(())
    }

    /// `/api/spectrum` on a window of a profile file.
    pub(crate) fn profile_spectrum(&mut self, q: &Query, level: u8, (lo, hi): (f64, f64), step: f64, rebin: Option<&crate::nominalbin::Rebin>) -> Result<String> {
        let b = self.binned_cells(level, lo, hi, (q.num("precursor")?, 0.6), q.some("filt"), rint(step))?;
        // `rebin`: the points summed on the grid are summed again per nominal bin, instead of the peak list
        if let Some(rb) = rebin {
            return Ok(crate::nominalbin::bins_json(&b.unwrap_or_else(crate::spectrum::Binned::none), rb));
        }
        let mut o = Out::default();
        o.raw("{");
        let (mz, y, n) = b.as_ref().map_or((vec![], vec![], 0), |b| (b.mz.clone(), b.y.clone(), b.n));
        let hr = hr_profile(&self.idx.scans, level == 1, q.get("hr") != Some("0"));
        spec_json(&mut o, &mz, &y, step, &hr, Made::of(&hr, n, self.msn.opts.sum, b.as_ref().and_then(|b| b.own.as_ref())), true);
        o.raw(",\"scans\":").int(n as i64);
        match &b {
            Some(b) => window_tail(&mut o, b),
            None => {
                o.raw(",\"i0\":null,\"i1\":null,\"n\":0");
            }
        }
        o.raw("}");
        Ok(o.0)
    }

    /// `/api/spectra`: single scans `i0..=i1` of a profile file (points merged on the grid, as `Item.scans`). A level of single-precision peaks is
    /// the mzML's (`spectra_profile_exact`: the scans are read from the file, as Python does).
    pub(crate) fn spectra_profile(&mut self, q: &Query) -> Result<Option<String>> {
        let Some(p) = self.profile_picks(q, false)? else { return Ok(None) };
        let pts = self.scan_points(p.si, &p.positions)?;
        Ok(Some(p.json(&pts)))
    }

    /// `spectra_profile` of a level of single-precision peaks: the points of each scan come from the mzML. Only the reading of the scans is
    /// generic over the source: the checks and the JSON have one copy whatever `M`.
    pub(crate) fn spectra_profile_exact<M: Scansioni + ?Sized>(&mut self, q: &Query, mzml: &mut M) -> Result<Option<String>> {
        let Some(p) = self.profile_picks(q, true)? else { return self.spectra_of_long_table(q, mzml) };
        let pts = p.picks.iter().map(|&(sid, _)| mzml.spettro(&self.idx.scans[sid as usize])).collect::<Result<Vec<_>>>()?;
        Ok(Some(p.json(&pts)))
    }

    /// `spectra_profile` of a level whose peak table is long: its scans read from the file instead of a walk over the table. `None` = the index answers.
    fn spectra_of_long_table<M: Scansioni + ?Sized>(&mut self, q: &Query, mzml: &mut M) -> Result<Option<String>> {
        if !self.long_section(q.level()) {
            return Ok(None);
        }
        self.step_from_scans(q.level(), mzml);
        let Some(p) = self.profile_picks(q, false)? else { return Ok(None) };
        let pts: Option<Vec<_>> = p.positions.iter().map(|&j| self.table_points(p.si, j, mzml)).collect();
        Ok(pts.map(|pts| p.json(&pts)))
    }

    /// The scans `i0..=i1` a `/api/spectra` request picks on a profile level, `None` for a request Python answers (`exact`: single-precision peaks).
    fn profile_picks(&mut self, q: &Query, exact: bool) -> Result<Option<Picks>> {
        let (Some(i0), Some(i1)) = (index(q, "i0"), index(q, "i1")) else { return Ok(None) };
        let level = q.level();
        let bin = q.num("bin")?.unwrap_or(0.1);
        let of_kind = |p: bool| self.idx.scans.iter().any(|s| s.level == level && s.profile == p);
        // a level with both kinds of scan too: each picked scan is written as what it is
        let found = if of_kind(true) && of_kind(false) { self.level_step(level)? } else { self.profile_level(level)? };
        let Some((si, step)) = found else { return Ok(None) };
        if self.idx.sections[si].f4 != exact {
            return Ok(None);
        }
        let precursor = q.num("prec")?.or(q.num("precursor")?);
        let sel = self.selected(level, si, precursor, 0.6, q.some("filt"))?;
        if !(bin > 0.0) || i0 > i1 || i1 - i0 + 1 > MAX_SCANS as i64 || i0 < 0 || i0 as usize >= sel.len() {
            return Ok(None);
        }
        let i1 = (i1 as usize).min(sel.len() - 1);
        let positions: Vec<usize> = sel[i0 as usize..=i1].to_vec();
        // only the picked scans' ids and times are copied, not the arrays of the whole section
        let picks: Vec<(i64, f64)> = {
            let ar = self.idx.arrays(si)?;
            positions.iter().map(|&p| (ar.scan_ids[p], ar.rt[p])).collect()
        };
        let hr = hr_profile(&self.idx.scans, level == 1, q.get("hr") != Some("0"));
        let centroid = picks.iter().map(|&(sid, _)| !self.idx.scans[sid as usize].profile).collect();
        let lines = Lines { centroid, hr, bin, merge: q.get("merge") != Some("0") };
        Ok(Some(Picks { si, step, i0, n: sel.len(), positions, picks, lines }))
    }
}

/// The scans of a `/api/spectra` request on a profile level: section, grid step, first asked index, selected scans, and the picked ones.
struct Picks {
    si: usize,
    step: f64,
    i0: i64,
    n: usize,
    positions: Vec<usize>,
    picks: Vec<(i64, f64)>,
    lines: Lines,
}

/// How the picked centroid scans are written: which ones they are, or cells of `bin` Da merged per nominal mass
/// when the level is not high resolution (`hr`, which gives the decimals of m/z too, those of the profile scans as well).
struct Lines {
    centroid: Vec<bool>,
    hr: HrProfile,
    bin: f64,
    merge: bool,
}

impl Lines {
    /// As `/api/spectra` writes a scan of a level of centroids.
    fn json(&self, o: &mut Out, mz: &[f64], y: &[f64]) {
        let (mut mz, mut y) = (mz.to_vec(), y.to_vec());
        if !self.hr.on {
            (mz, y) = bin_cells(&mz, &y, self.bin);
            if self.merge {
                (mz, y) = merge_unit(&mz, &y);
            }
        }
        o.raw("\"mode\":\"centroid\",\"mz\":").rounded(&mz, line_decimals(&self.hr)).raw(",\"y\":").levels(&y);
    }
}

impl Picks {
    /// The answer of `/api/spectra`: the points of each picked scan merged on the grid.
    fn json(&self, pts: &[(Vec<f64>, Vec<f64>)]) -> String {
        let mut o = Out::default();
        o.raw("{\"n\":").int(self.n as i64).raw(",\"scans\":[");
        for (k, (mz, y)) in pts.iter().enumerate() {
            o.raw(if k > 0 { "," } else { "" }).raw("{\"i\":").int(self.i0 + k as i64).raw(",\"sid\":").int(self.picks[k].0);
            o.raw(",\"rt\":").num(round(self.picks[k].1, 4)).raw(",");
            if self.lines.centroid[k] {
                self.lines.json(&mut o, mz, y);
            } else {
                let (mz, y) = merge_cells(mz, y, self.step);
                spec_json(&mut o, &mz, &y, self.step, &self.lines.hr, Made::of(&self.lines.hr, 1, false, None), false);
            }
            o.raw("}");
        }
        o.raw("]}");
        o.0
    }
}

fn of_level_count(scans: &[Scan], level: u8) -> usize {
    scans.iter().filter(|s| s.level == level).count()
}

fn index(q: &Query, k: &str) -> Option<i64> {
    q.some(k)?.trim().parse().ok()
}

/// The points of one scan summed per cell of the grid (`np.unique` + `bincount`), m/z weighted by intensity; a cell whose intensities do not add up
/// to more than zero takes the plain mean of its m/z, never m/z 0.
fn merge_cells(mz: &[f64], y: &[f64], step: f64) -> (Vec<f64>, Vec<f64>) {
    let cell = rint(step);
    let (mut om, mut oy) = (Vec::new(), Vec::new());
    let mut i = 0;
    while i < mz.len() {
        let c = cell(mz[i]);
        let (mut sy, mut smy, mut sm, n0) = (0.0, 0.0, 0.0, i);
        while i < mz.len() && cell(mz[i]) == c {
            sy += y[i];
            smy += y[i] * mz[i];
            sm += mz[i];
            i += 1;
        }
        om.push(match sy > 0.0 {
            true => smy / sy,
            false => sm / (i - n0) as f64,
        });
        oy.push(sy);
    }
    (om, oy)
}

/// The points of `scans` scans in the order of m/z, their sum over `div`, as `spec_json` writes the peaks and the line of a profile.
pub(crate) fn peaks_and_line(mz: &[f64], y: &[f64], step: f64, (scans, div): (usize, f64), hr: &HrProfile, own: Option<&Own>) -> String {
    let (mz, mut y) = merge_cells(mz, y, step);
    y.iter_mut().for_each(|v| *v /= div);
    let mut o = Out::default();
    spec_json(&mut o, &mz, &y, step, hr, Made::of(hr, scans, div <= 1.0, own), div > 1.0);
    o.0
}

/// `"i0":..,"i1":..,"n":..,"sid":..,"no":..` of `window_scans`, the part both kinds of spectrum share.
pub(crate) fn window_tail(o: &mut Out, b: &crate::spectrum::Binned) {
    o.raw(",\"i0\":");
    match b.in_win.first() {
        Some(i) => o.int(*i as i64),
        None => o.raw("null"),
    };
    o.raw(",\"i1\":");
    match b.in_win.last() {
        Some(i) => o.int(*i as i64),
        None => o.raw("null"),
    };
    o.raw(",\"n\":").int(b.sel.len() as i64);
    if b.in_win.len() == 1 {
        o.raw(",\"sid\":").int(b.scan_ids[b.sel[b.in_win[0]]]);
        if let Some(no) = b.no {
            o.raw(",\"no\":").int(no);
        }
    }
}

/// `np.rint(mz / step)`.
pub(crate) fn rint(step: f64) -> impl Fn(f64) -> i64 {
    move |m| (m / step).round_ties_even() as i64
}

/// `"mode":"profile","mz":..,"y":..,"pmz":..,"py":..` of `_spec_json`: peaks (height to 1, or as a `mean` needs) and the padded profile line. `made`: from
/// which scans. High resolution has its own peaks (`hrpeaks`): several per nominal mass, as high as the line.
fn spec_json(o: &mut Out, mz: &[f64], y: &[f64], step: f64, hr: &HrProfile, made: Made, mean: bool) {
    let nd = line_decimals(hr);
    let ((pm, py), (lm, ly)) = if hr.on {
        (hr_peaks(mz, y, step, made, 0.002), hr_zeros(mz, y, step, made))
    } else {
        (profile_peaks(mz, y, 0.002), pad_zeros(mz, y, step))
    };
    let height = |o: &mut Out, v: &[f64]| {
        if mean { o.means(v) } else { o.levels(v) };
    };
    o.raw("\"mode\":\"profile\",\"mz\":").rounded(&pm, nd).raw(",\"y\":");
    height(o, &py);
    o.raw(",\"pmz\":").rounded(&lm, nd).raw(",\"py\":");
    height(o, &ly);
}

/// The decimals of m/z a level is written with, centroid or profile: one more than its resolution needs, 3 when it is not high resolution.
pub(crate) fn line_decimals(hr: &HrProfile) -> usize {
    if hr.on { hr.dec + 1 } else { 3 }
}

/// Up to `STEP_SCANS` of `ids`, from the middle of the run on, then from its start.
fn middle_first(ids: &[usize]) -> impl Iterator<Item = usize> + '_ {
    let mid = ids.len() / 2;
    ids[mid..].iter().chain(&ids[..mid]).copied().take(STEP_SCANS)
}

/// The spacing read scan by scan: the first scan with more than 20 points gives it, else the gaps of them all (`sparse_step`).
#[derive(Default)]
struct StepRead {
    full: Option<Option<f64>>,
    inner: Vec<f64>,
    all: Vec<f64>,
}

impl StepRead {
    /// Takes the m/z of a scan; true when no other scan is needed.
    fn done(&mut self, mz: Vec<f64>) -> bool {
        if mz.len() > 20 {
            self.full = Some(step_of(&mz));
            return true;
        }
        self.inner.extend(mz.windows(2).map(|w| w[1] - w[0]));
        self.all.extend(mz);
        false
    }
    fn step(self) -> Option<f64> {
        self.full.unwrap_or_else(|| gap_step(sparse_step(self.inner, self.all)))
    }
}

/// The spacing from the m/z of one scan: its shortest gap above 1e-4 Da, to 4 decimals.
pub(crate) fn step_of(mz: &[f64]) -> Option<f64> {
    gap_step(mz.windows(2).map(|w| w[1] - w[0]).filter(|d| *d > 1e-4).fold(f64::INFINITY, f64::min))
}

/// The spacing of a section whose scans all hold 20 points or fewer, from the gaps inside its scans (`inner`) and its m/z (`all`): the greatest
/// common spacing of the gaps, or, when no scan has two points, of the gaps between the distinct m/z. The shortest gap alone is twice the bin when
/// no scan holds two neighbouring bins, and then the grid merges them.
fn sparse_step(mut inner: Vec<f64>, mut all: Vec<f64>) -> f64 {
    inner.retain(|d| *d > 1e-4);
    if inner.is_empty() {
        crate::sortc::by(&mut all, f64::total_cmp);
        inner = all.windows(2).map(|w| w[1] - w[0]).filter(|d| *d > 1e-4).collect();
    }
    common_spacing(&inner)
}

/// The largest `s = shortest / k` (k up to 8) of which every gap is a whole multiple within 5 % of `s`; the shortest gap when none is (INFINITY
/// for no gap). Bins on one grid are 2, 3, ... bins apart: their common spacing is the bin.
fn common_spacing(gaps: &[f64]) -> f64 {
    let low = gaps.iter().copied().fold(f64::INFINITY, f64::min);
    (1..=8)
        .map(|k| low / f64::from(k))
        .find(|s| gaps.iter().all(|g| (g / s - (g / s).round()).abs() <= 0.05))
        .unwrap_or(low)
}

fn gap_step(gap: f64) -> Option<f64> {
    if !gap.is_finite() {
        return None;
    }
    let step = (gap * 1e4).round_ties_even() / 1e4;
    (step > 0.0).then_some(step)
}

#[cfg(test)]
mod tests {
    // a cell of zero intensities keeps the m/z of its points, the others are weighted by intensity
    #[test]
    fn a_zero_sum_cell_is_never_at_mz_zero() {
        let (mz, y) = super::merge_cells(&[100.0, 100.02, 101.0], &[0.0, 0.0, 5.0], 0.1);
        assert_eq!(y, vec![0.0, 5.0]);
        assert!((mz[0] - 100.01).abs() < 1e-9, "{mz:?}");
        assert_eq!(mz[1], 101.0);
    }

    // an ion of 5 counts in one of 200 profile scans is not 0 in their mean; one scan keeps one decimal
    #[test]
    fn a_weak_ion_stays_in_the_mean_of_profile_scans() {
        let (mz, y) = ([300.0, 300.1, 300.2], [2.0, 5.0, 2.0]);
        let unit = crate::iteminfo::hr_profile(&[], true, false);
        let mean = super::peaks_and_line(&mz, &y, 0.1, (200, 200.0), &unit, None);
        assert!(mean.contains("0.025") && mean.contains("0.01"), "{mean}");
        let one = super::peaks_and_line(&mz, &[204.04, 504.04, 204.04], 0.1, (1, 1.0), &unit, None);
        assert!(one.contains("[204,504,204]"), "{one}");
    }

    // intensities normalized to a tiny scale weigh the m/z as any other
    #[test]
    fn a_cell_of_tiny_intensities_keeps_its_mz() {
        let (mz, _) = super::merge_cells(&[100.0, 100.02], &[1e-14, 3e-14], 0.1);
        assert!((mz[0] - 100.015).abs() < 1e-9, "{mz:?}");
        let grid: Vec<f64> = (0..11).map(|i| 100.0 + 0.002 * f64::from(i)).collect();
        let y: Vec<f64> = (0..11).map(|i| 1e-15 * (-0.5 * (f64::from(i - 5) / 2.0).powi(2)).exp()).collect();
        let (pm, _) = super::profile_peaks(&grid, &y, 0.002);
        assert!(pm.len() == 1 && (pm[0] - 100.01).abs() < 1e-6, "{pm:?}");
    }
}
