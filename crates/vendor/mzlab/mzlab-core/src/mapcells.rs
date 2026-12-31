//! The ion map (RT × m/z) of one unit-resolution file from its index: `ionmap`, `ionmap_region`, `map_stretch`, `map_background`,
//! `map_points`, `map_snap` and `map_measure` of `mzlab/explore.py`. The peaks are read in table order (sorted by m/z), so every sum is
//! added in the order numpy's `bincount` adds it. The m/z axis of a region is linear or logarithmic (cells of equal ppm, high resolution).

use std::sync::Arc;

use crate::error::Result;
use crate::idxread::ReadAt;
use crate::mapaxis::{Axis, CellMax, NO_ROW};
use crate::mapgrid::{median_cols, Grid};
use crate::routes::Routes;

// The accumulator and its float32 output coexist during conversion. Check the
// grid before either the cached scan-cell path or the peak walk allocates.
fn cell_count(rows: usize, columns: usize) -> Result<usize> {
    let n = rows.checked_mul(columns).ok_or_else(crate::error::Error::memory_budget)?;
    crate::budget::points_fit(n, size_of::<f64>() + size_of::<f32>(), crate::budget::TARGET_BYTES)?;
    Ok(n)
}

pub(crate) fn zero_cells<T: Default + Clone>(n: usize) -> Result<Vec<T>> {
    let mut cells = crate::budget::try_vec(n)?;
    cells.resize(n, T::default());
    Ok(cells)
}

#[test]
fn map_budget_refuses_outliers_and_overflow_before_allocation() {
    let grid = crate::mapgrid::session_grid(&[0.0, 24.0], &[100.0, 1e12], false);
    assert_eq!(cell_count(grid.nrt, grid.nmz).unwrap_err().key, "error.memoryBudget");
    assert_eq!(cell_count(2, usize::MAX).unwrap_err().key, "error.memoryBudget");
    assert_eq!(cell_count(600, 2000).unwrap(), 1_200_000);
}

impl<R: ReadAt> Routes<R> {
    /// The section of a level with its scan RTs; None when the level has no peaks to map.
    fn map_level(&mut self, level: u8) -> Result<Option<(usize, Vec<f64>)>> {
        let Some(si) = self.idx.section_of(level, self.pol) else { return Ok(None) };
        if self.idx.sections[si].n_peaks == 0 || self.idx.sections[si].n_scans == 0 {
            return Ok(None);
        }
        Ok(Some((si, self.idx.arrays(si)?.rt.clone())))
    }

    /// Per cell the sum of the intensities of the peaks `a..b` that `cell(scan position, m/z)` puts in a cell.
    fn accumulate(&mut self, si: usize, (a, b): (u64, u64), size: usize, mut cell: impl FnMut(usize, f64) -> Option<usize>) -> Result<Vec<f64>> {
        let mut acc = zero_cells::<f64>(size)?;
        self.idx.each_peak(si, a, b, |p, mz, y| {
            if let Some(c) = cell(p, mz) {
                acc[c] += y;
            }
        })?;
        Ok(acc)
    }

    /// Per cell the maximum (as float32) of the intensities of the peaks `a..b` that `cell(scan position, m/z)` puts in a cell.
    fn accumulate_max(&mut self, si: usize, (a, b): (u64, u64), size: usize, mut cell: impl FnMut(usize, f64) -> Option<usize>) -> Result<Vec<f32>> {
        let mut acc = zero_cells::<f32>(size)?;
        self.idx.each_peak(si, a, b, |p, mz, y| {
            if let Some(c) = cell(p, mz) {
                let v = y as f32;
                if v > acc[c] {
                    acc[c] = v;
                }
            }
        })?;
        Ok(acc)
    }

    /// `ionmap`: the map of the level on the common grid of the session, `nrt × nmz` (the last six of a file are kept, and the engine trims all the files to its byte budget). A section in single precision
    /// puts its peaks in the cells with float32 arithmetic, as numpy does on a float32 array.
    pub(crate) fn ion_map(&mut self, level: u8, g: &Grid, mean: bool) -> Result<Arc<Vec<f32>>> {
        let key = format!("{level}|{mean}|{g:?}");
        if let Some(i) = self.maps.iter().position(|(k, _, _)| *k == key) {
            self.maps[i].2 = super::routes::next_tick();
            return Ok(self.maps[i].1.clone());
        }
        let m = Arc::new(self.build_ion_map(level, g, mean)?);
        if self.maps.len() >= 6 {
            self.maps.remove(0);
        }
        self.maps.push((key, m.clone(), super::routes::next_tick()));
        Ok(m)
    }

    pub(crate) fn build_ion_map(&mut self, level: u8, g: &Grid, mean: bool) -> Result<Vec<f32>> {
        let size = cell_count(g.nrt, g.nmz)?;
        let Some((si, rt)) = self.map_level(level)? else { return zero_cells(size) };
        let bins = scan_bins(&rt, g.rt0, (g.rt1 - g.rt0).max(1e-9), g.nrt);
        let n = self.idx.sections[si].n_peaks;
        let f4 = self.idx.sections[si].f4;
        let at = |mz: f64| if f4 { ((mz as f32 - g.mz0 as f32) / g.dmz as f32) as f64 } else { (mz - g.mz0) / g.dmz };
        if !mean {
            return match self.session_from_cells(level, g, &bins, &at)? {
                Some(acc) => Ok(acc),
                None => self.accumulate_max(si, (0, n), size, |p, mz| cell_of(bins[p], at(mz), g.nmz)),
            };
        }
        let n_scans = counts(bins.iter().copied(), g.nrt);
        let acc = self.accumulate(si, (0, n), size, |p, mz| cell_of(bins[p], at(mz), g.nmz))?;
        finish(acc, &n_scans, g.nmz)
    }

    /// `ionmap_region`: a region on bins of its own (RT bins of `(rt1 - rt0) / nrt`, m/z bins of `(mz1 - mz0) / nmz`).
    pub fn region_map(&mut self, level: u8, rt: (f64, f64), nrt: usize, mz: (f64, f64), axis: (usize, bool), mean: bool) -> Result<Vec<f32>> {
        self.region_map_for(level, rt, nrt, mz, axis, mean, false)
    }

    /// `region_map` that, when the background of the run is asked next (`with_bg`), works it out in the same reading of the peaks and leaves it for `run_background`.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn region_map_for(&mut self, level: u8, (rt0, rt1): (f64, f64), nrt: usize, (mz0, mz1): (f64, f64), (nmz, log): (usize, bool), mean: bool, with_bg: bool) -> Result<Vec<f32>> {
        let size = cell_count(nrt, nmz)?;
        let Some((si, rt)) = self.map_level(level)? else { return zero_cells(size) };
        if rt1 <= rt0 || mz1 <= mz0 {
            return zero_cells(size);
        }
        let (a, b) = (self.idx.search(si, mz0, false)?, self.idx.search(si, mz1, false)?);
        let bins = scan_bins(&rt, rt0, rt1 - rt0, nrt);
        let inside: Vec<bool> = rt.iter().map(|&r| r >= rt0 && r < rt1).collect();
        let mut axis = Axis::new((mz0, mz1), (nmz, log));
        if mean {
            let n_scans = counts((0..rt.len()).filter(|&p| inside[p]).map(|p| bins[p]), nrt);
            let acc = self.accumulate(si, (a, b.max(a)), size, |p, mz| inside[p].then(|| bins[p] * nmz + axis.cell(mz)))?;
            return finish(acc, &n_scans, nmz);
        }
        let from_cells = if log { None } else { self.region_from_cells(level, (mz0, mz1), (nrt, nmz), (a, b.max(a)), (&bins, &inside))? };
        let from_cells = match from_cells {
            None => self.region_from_columns(level, (mz0, mz1), (nrt, nmz, log), (a, b.max(a)), (&bins, &inside))?,
            f => f,
        };
        if let Some(acc) = from_cells {
            return Ok(acc);
        }
        let rows = (0..rt.len()).map(|p| if inside[p] { bins[p] as u32 } else { NO_ROW }).collect();
        let mut maps = vec![CellMax::new(rows, nrt, nmz)?];
        let key = background_key(level, (mz0, mz1), (nmz, log));
        if with_bg && log && self.cells.background.as_ref().is_none_or(|b| b.0 != key) {
            maps.push(run_groups(rt.len(), nmz)?);
        }
        self.fill_cells(si, (a, b.max(a)), axis, &mut maps)?;
        if maps.len() > 1 {
            self.cells.background = maps.pop().map(|m| (key, m.medians()));
        }
        maps[0].by_rows(nmz)
    }

    /// `map_stretch`: for each m/z cell of a region the mean over the scans of the stretch `[rt0, rt1]`.
    pub(crate) fn stretch_background(&mut self, level: u8, (rt0, rt1): (f64, f64), (mz0, mz1): (f64, f64), (nmz, log): (usize, bool)) -> Result<Vec<f32>> {
        if !(rt1 > rt0 && mz1 > mz0) || (log && mz0 <= 0.0) {
            return Ok(vec![0.0; nmz]);
        }
        self.region_map(level, (rt0, rt1), 1, (mz0, mz1), (nmz, log), true)
    }

    /// `map_background`: for each cell the median over the whole run of the groups of consecutive scans (at most 1500 groups).
    pub(crate) fn run_background(&mut self, level: u8, (mz0, mz1): (f64, f64), (nmz, log): (usize, bool), mean: bool) -> Result<Vec<f32>> {
        let zeros = zero_cells(cell_count(1, nmz)?)?;
        let Some((si, rt)) = self.map_level(level)? else { return Ok(zeros) };
        if !(mz1 > mz0) || (log && mz0 <= 0.0) {
            return Ok(zeros);
        }
        let key = background_key(level, (mz0, mz1), (nmz, log));
        if let Some((_, b)) = self.cells.background.as_ref().filter(|b| b.0 == key && !mean && !self.cells.off) {
            return Ok(b.clone());
        }
        let ns = rt.len();
        let (grp, ng) = scan_groups(ns);
        let size = cell_count(ng, nmz)?;
        let (a, b) = (self.idx.search(si, mz0, false)?, self.idx.search(si, mz1, false)?);
        let mut axis = Axis::new((mz0, mz1), (nmz, log));
        if mean {
            let n_scans = counts((0..ns).map(|p| p / grp), ng);
            let acc = self.accumulate(si, (a, b.max(a)), size, |p, mz| Some(p / grp * nmz + axis.cell(mz)))?;
            return Ok(median_cols(&finish(acc, &n_scans, nmz)?, ng, nmz));
        }
        if !log && let Some(acc) = self.background_from_cells(level, (mz0, mz1), nmz, (a, b.max(a)), grp)? {
            return Ok(median_cols(&acc, ng, nmz));
        }
        let mut maps = [run_groups(ns, nmz)?];
        self.fill_cells(si, (a, b.max(a)), axis, &mut maps)?;
        let medians = maps[0].medians();
        self.cells.background = Some((key, medians.clone()));
        Ok(medians)
    }

    /// `data_extent`: RT of the first and the last scan that holds peaks, and the lowest and highest m/z; None when the level is empty.
    pub(crate) fn data_extent(&mut self, level: u8) -> Result<Option<((f64, f64), (f64, f64))>> {
        let Some((si, rt)) = self.map_level(level)? else { return Ok(None) };
        let sum = self.idx.arrays(si)?.sumint.clone();
        let on: Vec<usize> = (0..rt.len()).filter(|&p| sum[p] > 0.0).collect();
        let (Some(&first), Some(&last)) = (on.first(), on.last()) else { return Ok(None) };
        Ok(self.idx.mz_range(si)?.map(|mz| ((rt[first], rt[last]), mz)))
    }

    /// `map_snap`: the most intense peak within ±`drt` minutes and ±`wm` bins of `dmz` around the click (RT of its scan, its m/z).
    pub(crate) fn snap(&mut self, level: u8, rt: f64, mz: f64, dmz: f64, drt: f64, wm: f64) -> Result<Option<(f64, f64)>> {
        let Some((si, rts)) = self.map_level(level)? else { return Ok(None) };
        let f = (mz / dmz).floor();
        let (lo, hi) = ((f - wm) * dmz, (f + 1.0 + wm) * dmz);
        let (a, b) = (self.idx.search(si, lo, false)?, self.idx.search(si, hi, false)?);
        let mut near: Vec<(f64, f64, f64)> = Vec::new();
        self.idx.each_peak(si, a, b.max(a), |p, m, y| near.push((rts[p], m, y)))?;
        Ok(apex(&near, rt, drt))
    }

    /// `Item.xic` for one level: the RT of every scan and the summed intensity within `mz ± tol` (empty when the level has no section).
    pub(crate) fn xic_arrays(&mut self, mz: f64, tol: f64, level: u8) -> Result<(Vec<f64>, Vec<f64>)> {
        let Some(si) = self.idx.section_of(level, self.pol) else { return Ok((vec![], vec![])) };
        let (a, b) = (self.idx.search(si, mz - tol, false)?, self.idx.search(si, mz + tol, true)?);
        let y = if b <= a { vec![0.0; self.idx.sections[si].n_scans] } else { self.idx.sum_window(si, a, b)? };
        Ok((self.idx.arrays(si)?.rt.clone(), y))
    }

    /// `map_points`: the points of a region, the `cap` most intense first (ties in table order).
    pub(crate) fn sticks(&mut self, level: u8, (rt0, rt1): (f64, f64), (mz0, mz1): (f64, f64), cap: usize) -> Result<Sticks> {
        let none = Sticks { rt: vec![], mz: vec![], inten: vec![], total: 0 };
        let Some((si, rts)) = self.map_level(level)? else { return Ok(none) };
        let (a, b) = (self.idx.search(si, mz0, false)?, self.idx.search(si, mz1, true)?);
        let mut top = crate::maptop::Top::new(cap);
        self.idx.each_peak(si, a, b.max(a), |p, m, y| {
            if rts[p] >= rt0 && rts[p] <= rt1 {
                top.push(y, (rts[p] as f32, m));
            }
        })?;
        let (total, pts) = top.done();
        Ok(Sticks {
            rt: pts.iter().map(|p| p.1.0).collect(),
            mz: pts.iter().map(|p| p.1.1).collect(),
            inten: pts.iter().map(|p| p.0 as f32).collect(),
            total,
        })
    }
}

/// The true points of a region for the sticks of the 3D viewer (most intense first).
pub struct Sticks {
    pub rt: Vec<f32>,
    pub mz: Vec<f64>,
    pub inten: Vec<f32>,
    pub total: usize,
}

/// The scans of a group and the number of groups of `run_background`.
fn scan_groups(scans: usize) -> (usize, usize) {
    let grp = scans.div_ceil(1500).max(1);
    (grp, scans.div_ceil(grp))
}

/// The empty map of `run_background`: one row per group of scans.
fn run_groups(scans: usize, nmz: usize) -> Result<CellMax> {
    let (grp, ng) = scan_groups(scans);
    cell_count(ng, nmz)?;
    CellMax::new((0..scans).map(|p| (p / grp) as u32).collect(), ng, nmz)
}

/// The window a background of the run belongs to (it does not depend on the RT shown).
fn background_key(level: u8, (mz0, mz1): (f64, f64), (nmz, log): (usize, bool)) -> crate::mapzoom::Key {
    (level, mz0.to_bits(), mz1.to_bits(), nmz, log)
}

/// Fraction of the m/z axis `[mz0, mz1]` at `mz`: linear, or by ln(m/z) for cells of equal ppm.
pub(crate) fn frac(mz: f64, mz0: f64, mz1: f64, log: bool) -> f64 {
    if log {
        libm::log(mz / mz0) / libm::log(mz1 / mz0)
    } else {
        (mz - mz0) / (mz1 - mz0)
    }
}

/// Map cell of the scan position `p` (`scan_bin[p] * nmz + j`) from the fraction `f` of the m/z axis, or None outside the axis.
pub(crate) fn cell_of(bin: usize, f: f64, nmz: usize) -> Option<usize> {
    let j = f.floor();
    (j >= 0.0 && j < nmz as f64).then(|| bin * nmz + j as usize)
}

/// The same with the cell clipped to the axis (a region holds only peaks inside it; a rounding at the edge must not drop one).
pub(crate) fn clipped_cell(bin: usize, f: f64, nmz: usize) -> usize {
    bin * nmz + f.floor().clamp(0.0, (nmz - 1) as f64) as usize
}

/// The cascade and the map must agree even at floating-point bin boundaries.
pub(crate) fn scan_bin(rt: f64, rt0: f64, span: f64, n: usize) -> usize {
    ((rt - rt0) / span * n as f64).floor().clamp(0.0, (n - 1) as f64) as usize
}

/// RT bin of every scan: `clip(floor((rt - rt0) / span * n), 0, n - 1)`.
pub(crate) fn scan_bins(rt: &[f64], rt0: f64, span: f64, n: usize) -> Vec<usize> {
    rt.iter().map(|&r| scan_bin(r, rt0, span, n)).collect()
}

pub(crate) fn counts(bins: impl Iterator<Item = usize>, n: usize) -> Vec<usize> {
    let mut c = vec![0; n];
    bins.for_each(|b| c[b] += 1);
    c
}

/// Mean per scan of the RT bin (`n_scans[row]`, at least 1) as float32.
fn finish(acc: Vec<f64>, n_scans: &[usize], nmz: usize) -> Result<Vec<f32>> {
    let mut out = crate::budget::try_vec(acc.len())?;
    out.extend(acc.iter().enumerate().map(|(i, v)| (v / n_scans[i / nmz].max(1) as f64) as f32));
    Ok(out)
}

/// The apex of a peak: of the `(rt, m/z, intensity)` points within ±`drt` minutes of `rt`, the most intense one (the first on a tie), as `(rt, m/z)`.
pub fn apex(points: &[(f64, f64, f64)], rt: f64, drt: f64) -> Option<(f64, f64)> {
    let mut best: Option<(f64, f64, f64)> = None;
    for &(r, m, y) in points {
        if (r - rt).abs() <= drt && best.is_none_or(|b| y > b.0) {
            best = Some((y, r, m));
        }
    }
    best.map(|b| (b.1, b.2))
}

#[cfg(test)]
mod apex_tests {
    use super::apex;

    #[test]
    fn slides_to_the_top_of_the_peak() {
        let p = [(5.00, 300.1, 10.0), (5.02, 300.2, 90.0), (5.04, 300.1, 40.0), (5.30, 300.1, 500.0)];
        assert_eq!(apex(&p, 5.0, 0.05), Some((5.02, 300.2)));
        assert_eq!(apex(&p, 5.0, 0.4), Some((5.30, 300.1)));
    }

    #[test]
    fn nothing_in_the_window_and_first_on_a_tie() {
        assert_eq!(apex(&[(9.0, 1.0, 5.0)], 5.0, 0.2), None);
        assert_eq!(apex(&[(5.0, 1.0, 7.0), (5.1, 2.0, 7.0)], 5.0, 0.2), Some((5.0, 1.0)));
    }
}
