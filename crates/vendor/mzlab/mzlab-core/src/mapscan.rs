//! Per-scan cells of one file for the maps of the session grid: for each scan the maximum intensity in every cell of 1 Da whose edges are whole numbers
//! plus a `phase` (0 for high resolution, 0.8 = `n - 0.2` for unit resolution, as `session_grid` lays them out), built in one pass over the peaks.
//! A whole-file map (maximum) and the run background are then rows of this table, not another pass over the peaks. The table does not depend on the
//! files of the session, only on the phase of its grid. The cells are exact: a peak that lies within rounding distance of a cell edge is not in the table
//! but in a short list that is put in the cells with the very arithmetic of the grid asked, so the map is the one the peaks give, bit by bit.

use std::sync::Arc;

use crate::error::Result;
use crate::idxread::ReadAt;
use crate::mapgrid::Grid;
use crate::routes::Routes;

/// Tables over this many bytes are not built (the map is summed from the peaks).
const MAX_BYTES: usize = 64 << 20;
/// The engine's own ceiling for a table (a quarter of its cache budget); a table over it is not built, so a tiny budget never grows the memory.
static TABLE_CAP: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(usize::MAX);

/// Sets the largest table the engine may build (bytes); the wasm engine ties it to its cache budget.
pub fn set_table_cap(bytes: usize) {
    TABLE_CAP.store(bytes, std::sync::atomic::Ordering::Relaxed);
}

/// The phases a session grid has: high resolution cells start at whole numbers, unit resolution ones at `n - 0.2`.
const PHASES: [f64; 2] = [0.0, 0.8];

/// A peak too close to a cell edge for the table: its place in the index, scan, m/z and intensity.
pub struct Edge {
    pub(crate) at: u64,
    pub(crate) pos: usize,
    pub(crate) mz: f64,
    pub(crate) y: f64,
}

/// The tables of one file, by level and phase (code, tick of last use), and the switch of the parity tests (`off` = every map is summed from the peaks).
#[derive(Default)]
pub struct CellStore {
    pub(crate) tables: Vec<(u8, u8, Arc<ScanCells>, u64)>,
    pub(crate) off: bool,
    /// The columns of the last big region window (`mapzoom`).
    pub(crate) zoom: Option<crate::mapzoom::ZoomCols>,
    /// The last big region window asked (`mapzoom`).
    pub(crate) zoom_seen: Option<crate::mapzoom::Key>,
    /// The background of the run in the last window that was read from the peaks (`mapcells`).
    pub(crate) background: Option<(crate::mapzoom::Key, Vec<f32>)>,
    /// The tables being built.
    pub(crate) growing: Vec<Growing>,
    /// The cells read so far answer for the whole table (one request of the map in steps).
    pub(crate) partial: bool,
    /// The peaks of one step, for the tests (None = as `mapsteps` counts them).
    pub(crate) step: Option<u64>,
}

/// A table being built: level, phase (code), the cells read so far and the place of the next peak.
pub(crate) struct Growing {
    level: u8,
    code: usize,
    cells: Arc<ScanCells>,
    pub(crate) next: u64,
}

impl CellStore {
    pub(crate) fn growing_at(&self, level: u8, code: usize) -> Option<usize> {
        self.growing
            .iter()
            .position(|g| g.level == level && g.code == code)
    }
}

pub struct ScanCells {
    pub(crate) phase: f64,
    /// Number of the first cell: cell `k` is `[k + phase, k + phase + 1)`.
    pub(crate) k0: i64,
    pub(crate) ncell: usize,
    pub(crate) n_scans: usize,
    /// The scans of the first cell, then those of the next: the peaks come in order of m/z, so a cell is filled while it is in the processor's cache.
    pub(crate) cells: Vec<f32>,
    pub(crate) edge: Vec<Edge>,
}

impl ScanCells {
    pub fn bytes(&self) -> usize {
        self.cells.len() * 4 + self.edge.len() * std::mem::size_of::<Edge>()
    }

    /// Per cell `row_of(p) * nmz + j` the maximum over the scans `p` that `row_of` gives a row, of the table cells `first + j * w ..first + (j + 1) * w`.
    pub(crate) fn fold(
        &self,
        rows: usize,
        (nmz, w): (usize, i64),
        first: i64,
        row_of: impl Fn(usize) -> Option<usize>,
    ) -> Result<Vec<f32>> {
        let mut acc = crate::mapcells::zero_cells::<f32>(rows * nmz)?;
        let scans: Vec<(usize, usize)> = (0..self.n_scans)
            .filter_map(|p| row_of(p).map(|r| (p, r)))
            .collect();
        for j in 0..nmz {
            let c0 = first + j as i64 * w - self.k0;
            for c in c0.max(0)..(c0 + w).min(self.ncell as i64) {
                let cell = &self.cells[c as usize * self.n_scans..][..self.n_scans];
                for &(p, row) in &scans {
                    let (v, o) = (cell[p], &mut acc[row * nmz + j]);
                    if v > *o {
                        *o = v;
                    }
                }
            }
        }
        Ok(acc)
    }
}

/// The phase of a grid whose cells are `w` Da wide from `mz0`: `Some(index in PHASES)` when `w` is a whole number of Da and the edges are whole numbers
/// or `n - 0.2` (the grid of the session, or the region of a zoomed-out view whose cells are whole nominal masses); returns the width as a whole number.
pub(crate) fn phase_of(mz0: f64, w: f64) -> Option<(usize, i64)> {
    if !(w >= 1.0 - 1e-12 && (w - w.round()).abs() < 1e-9 && w < 1e4) {
        return None;
    }
    let f = mz0 - mz0.floor();
    PHASES
        .iter()
        .position(|p| (f - p).abs() < 1e-6)
        .map(|c| (c, w.round() as i64))
}

/// Peaks closer to an edge than this are kept apart: more than the float32 rounding of `(m/z as f32 - mz0 as f32)`; `f` = distance above the cell's lower edge.
fn near_edge(f: f64, mz: f64) -> bool {
    let band = 4e-7 * mz.abs() + 1e-6;
    f < band || 1.0 - f < band
}

impl<R: ReadAt> Routes<R> {
    /// For the parity tests: false = every map is summed from the peaks, as before the cells.
    pub fn set_scan_cells(&mut self, on: bool) {
        self.cells.off = !on;
        self.cells.tables.clear();
        self.cells.zoom = None;
        self.cells.zoom_seen = None;
        self.cells.growing.clear();
    }

    /// For the tests: how many peaks a step of the map reads.
    pub fn set_cells_step(&mut self, peaks: u64) {
        self.cells.step = Some(peaks.max(1));
    }

    /// Number of per-scan tables held.
    pub fn cell_tables(&self) -> usize {
        self.cells.tables.len()
    }
}

/// Bytes of the per-scan cells of all the files; they go in the same LRU as the maps.
pub fn cells_cache_bytes<R: ReadAt>(files: &std::collections::HashMap<u32, Routes<R>>) -> usize {
    files
        .values()
        .map(|r| {
            r.cells.tables.iter().map(|c| c.2.bytes()).sum::<usize>()
                + r.cells.zoom.as_ref().map_or(0, |z| z.bytes())
        })
        .sum()
}

/// The largest table the engine may build (bytes).
pub(crate) fn table_cap() -> usize {
    TABLE_CAP.load(std::sync::atomic::Ordering::Relaxed)
}

impl<R: ReadAt> Routes<R> {
    /// The table of a level and phase, built on first use; None when there is none to build (no peaks, too big, an odd m/z range).
    pub(crate) fn scan_cells(&mut self, level: u8, code: usize) -> Result<Option<Arc<ScanCells>>> {
        if let Some(c) = self
            .cells
            .tables
            .iter_mut()
            .find(|c| c.0 == level && c.1 as usize == code)
        {
            c.3 = crate::routes::next_tick();
            return Ok(Some(c.2.clone()));
        }
        if !self.grow_cells(level, code, u64::MAX)? {
            return Ok(None);
        }
        let Some(i) = self.cells.growing_at(level, code) else {
            return Ok(None);
        };
        if self.cells.partial {
            return Ok(Some(self.cells.growing[i].cells.clone()));
        }
        let sc = self.cells.growing.swap_remove(i).cells;
        self.cells
            .tables
            .push((level, code as u8, sc.clone(), crate::routes::next_tick()));
        Ok(Some(sc))
    }

    /// Reads at most `most` more peaks into the table being built (none for a request that takes the cells read so far); false when there is no table to build.
    pub(crate) fn grow_cells(&mut self, level: u8, code: usize, most: u64) -> Result<bool> {
        let Some(si) = self.idx.section_of(level, self.pol) else {
            return Ok(false);
        };
        let mut g = match self.cells.growing_at(level, code) {
            Some(i) => self.cells.growing.swap_remove(i),
            None => match self.empty_cells(si, code)? {
                Some(c) => Growing {
                    level,
                    code,
                    cells: Arc::new(c),
                    next: 0,
                },
                None => return Ok(false),
            },
        };
        let end = g
            .next
            .saturating_add(if self.cells.partial { 0 } else { most })
            .min(self.idx.sections[si].n_peaks);
        let Some(sc) = Arc::get_mut(&mut g.cells) else {
            return Ok(false);
        };
        let (phase, k0, ncell, n_scans) = (sc.phase, sc.k0, sc.ncell, sc.n_scans);
        let (cells, edge) = (&mut sc.cells, &mut sc.edge);
        let mut at = g.next;
        self.idx.each_peak(si, g.next, end, |p, mz, y| {
            let x = mz - phase;
            let kf = x.floor();
            let k = kf as i64;
            if !x.is_finite() || near_edge(x - kf, mz) || k < k0 || (k - k0) as usize >= ncell {
                edge.push(Edge { at, pos: p, mz, y });
            } else {
                let v = &mut cells[(k - k0) as usize * n_scans + p];
                if y as f32 > *v {
                    *v = y as f32;
                }
            }
            at += 1;
        })?;
        g.next = end;
        self.cells.growing.push(g);
        Ok(true)
    }

    /// The table of section `si` before its first peak; None when there is none to build (no peaks, too big, an odd m/z range).
    fn empty_cells(&mut self, si: usize, code: usize) -> Result<Option<ScanCells>> {
        let (n_scans, n_peaks) = (self.idx.sections[si].n_scans, self.idx.sections[si].n_peaks);
        if n_scans == 0 || n_peaks == 0 {
            return Ok(None);
        }
        let Some((lo, hi)) = self.idx.mz_range(si)? else {
            return Ok(None);
        };
        let phase = PHASES[code];
        let (k0, k1) = ((lo - phase).floor(), (hi - phase).floor());
        if !(k0.is_finite() && k1.is_finite() && k1 >= k0 && k1 - k0 < 1e7) {
            return Ok(None);
        }
        let (k0, ncell) = (k0 as i64, (k1 - k0) as usize + 1);
        if n_scans.saturating_mul(ncell).saturating_mul(4) > MAX_BYTES.min(table_cap()) {
            return Ok(None);
        }
        let cells = vec![0.0f32; n_scans * ncell];
        Ok(Some(ScanCells {
            phase,
            k0,
            ncell,
            n_scans,
            cells,
            edge: Vec::new(),
        }))
    }

    /// Builds the table the whole-file map of grid `g` reads, ahead of the first request (the page asks for it while the file is idle).
    pub fn warm_scan_cells(&mut self, level: u8, g: &Grid) -> Result<bool> {
        let Some((code, _)) = phase_of(g.mz0, g.dmz).filter(|_| !self.cells.off) else {
            return Ok(false);
        };
        Ok(self.scan_cells(level, code)?.is_some())
    }
}
