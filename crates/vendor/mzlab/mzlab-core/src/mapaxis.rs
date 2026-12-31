//! The m/z cells of a map for peaks that come in order of m/z. The cell of a peak costs two logarithms on a logarithmic axis, and a big region has tens
//! of millions of peaks in a few thousand cells: `Axis` works a cell out once and keeps the stretch of m/z that surely falls in it. Near an edge the
//! arithmetic of `frac` decides, as for every peak before, so the cells are the same ones. `CellMax` is the map filled this way.

use crate::error::Result;
use crate::idxread::ReadAt;
use crate::mapcells::{clipped_cell, frac, zero_cells};
use crate::mapgrid::median_of_buf;
use crate::routes::Routes;

/// A scan with no row in a `CellMax`.
pub(crate) const NO_ROW: u32 = u32::MAX;

/// The axis `[mz0, mz1]` in `nmz` cells and the cell of the last peak, valid for an m/z between `lo` and `hi`.
pub(crate) struct Axis {
    mz0: f64,
    mz1: f64,
    nmz: usize,
    log: bool,
    /// Distance from an edge, in cells, inside which the exact arithmetic decides.
    guard: f64,
    lo: f64,
    hi: f64,
    cell: usize,
}

impl Axis {
    pub(crate) fn new((mz0, mz1): (f64, f64), (nmz, log): (usize, bool)) -> Axis {
        // `frac` errs by a few units in the last place of an m/z, which on a narrow axis is a larger share of a cell: far more than that is left out
        let width = (mz1 - mz0) / mz1.abs().max(mz0.abs());
        let guard = nmz as f64 * 1e-14 * (1.0 + 1.0 / width);
        Axis {
            mz0,
            mz1,
            nmz,
            log,
            guard,
            lo: f64::INFINITY,
            hi: f64::NEG_INFINITY,
            cell: 0,
        }
    }

    /// The cell `clipped_cell(0, frac(mz) * nmz, nmz)`.
    #[inline(always)]
    pub(crate) fn cell(&mut self, mz: f64) -> usize {
        if !(mz > self.lo && mz < self.hi) {
            self.find(mz);
        }
        self.cell
    }

    #[inline(never)]
    fn find(&mut self, mz: f64) {
        let share = frac(mz, self.mz0, self.mz1, self.log);
        self.cell = clipped_cell(0, share * self.nmz as f64, self.nmz);
        let edge = |cells: f64| {
            let share = cells / self.nmz as f64;
            if self.log {
                self.mz0 * libm::exp(share * libm::log(self.mz1 / self.mz0))
            } else {
                self.mz0 + share * (self.mz1 - self.mz0)
            }
        };
        // an axis too narrow for its cells has no sure stretch: every peak goes through `frac`
        (self.lo, self.hi) = if self.guard < 0.25 {
            let j = self.cell as f64;
            (edge(j + self.guard), edge(j + 1.0 - self.guard))
        } else {
            (f64::INFINITY, f64::NEG_INFINITY)
        };
    }
}

/// The maximum of every cell of a map, the rows of the first m/z cell and then those of the next: a peak is written beside the one before it.
pub(crate) struct CellMax {
    /// The row of every scan, or `NO_ROW`.
    row: Vec<u32>,
    rows: usize,
    top: Vec<f32>,
}

impl CellMax {
    pub(crate) fn new(row: Vec<u32>, rows: usize, nmz: usize) -> Result<CellMax> {
        let top = zero_cells(rows * nmz)?;
        Ok(CellMax { row, rows, top })
    }

    #[inline(always)]
    fn put(&mut self, p: usize, cell: usize, y: f32) {
        let row = self.row[p];
        if row != NO_ROW {
            let t = &mut self.top[cell * self.rows + row as usize];
            if y > *t {
                *t = y;
            }
        }
    }

    /// The map by rows, as the routes send it.
    pub(crate) fn by_rows(&self, nmz: usize) -> Result<Vec<f32>> {
        let mut out = zero_cells(self.top.len())?;
        for (j, col) in self.top.chunks_exact(self.rows).enumerate() {
            for (row, v) in out.chunks_exact_mut(nmz).zip(col) {
                row[j] = *v;
            }
        }
        Ok(out)
    }

    /// The median of the rows in every m/z cell.
    pub(crate) fn medians(&self) -> Vec<f32> {
        let mut buf = Vec::with_capacity(self.rows);
        self.top
            .chunks_exact(self.rows)
            .map(|c| median_of_buf(c.iter().copied(), &mut buf))
            .collect()
    }
}

impl<R: ReadAt> Routes<R> {
    /// One reading of the peaks `a..b` of the section `si` into one or more maps on the same m/z axis.
    pub(crate) fn fill_cells(
        &mut self,
        si: usize,
        (a, b): (u64, u64),
        mut axis: Axis,
        maps: &mut [CellMax],
    ) -> Result<()> {
        self.idx.each_peak(si, a, b, |p, mz, y| {
            let cell = axis.cell(mz);
            for m in maps.iter_mut() {
                m.put(p, cell, y as f32);
            }
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Every cell edge with the values next to it, and the points between.
    #[test]
    fn the_cell_is_the_one_of_the_exact_arithmetic() {
        let axes = [
            ((100.0, 1000.0), 2000),
            ((50.25, 1700.5), 1999),
            ((400.0, 400.02), 700),
            ((400.0, 400.0 + 1e-10), 2000),
            ((0.5, 3000.0), 1),
            ((899.999, 900.001), 5000),
        ];
        for ((mz0, mz1), nmz) in axes {
            for log in [false, true] {
                let mut mzs = vec![mz0, mz1, mz0 * 0.999, mz1 * 1.001];
                for j in 0..=nmz * 4 {
                    let share = j as f64 / (nmz * 4) as f64;
                    let mz = if log {
                        mz0 * libm::exp(share * libm::log(mz1 / mz0))
                    } else {
                        mz0 + share * (mz1 - mz0)
                    };
                    let bits = mz.to_bits();
                    mzs.extend((bits - 6..=bits + 6).map(f64::from_bits));
                    mzs.push(mz as f32 as f64);
                }
                crate::sortc::slice_by(&mut mzs, |a, b| a.total_cmp(b));
                let mut axis = Axis::new((mz0, mz1), (nmz, log));
                for mz in mzs {
                    let exact = clipped_cell(0, frac(mz, mz0, mz1, log) * nmz as f64, nmz);
                    assert_eq!(axis.cell(mz), exact, "{mz} in {mz0}..{mz1}, log {log}");
                }
            }
        }
    }

    #[test]
    fn a_long_cell_asks_the_logarithm_once() {
        let mut axis = Axis::new((100.0, 1000.0), (10, true));
        axis.cell(100.5);
        assert!(axis.lo < 100.1 && axis.hi > 125.0);
        let kept = axis.hi;
        axis.cell(125.0);
        assert_eq!(axis.hi, kept);
    }
}
