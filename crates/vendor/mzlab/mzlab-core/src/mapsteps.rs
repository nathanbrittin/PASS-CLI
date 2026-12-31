//! The whole-file map of a very long file in steps. The first map reads the whole peak table once (`mapscan`): many seconds for a file of several GB, in
//! which the engine answers nothing else. A request with `steps=1` reads one part of the table and gives the map of the peaks read so far; the page asks
//! again until the map is whole. The peaks are in order of m/z, so the map fills from the low m/z up and a filled cell already has its final value.

use crate::error::Result;
use crate::idxread::ReadAt;
use crate::mapgrid::{subtract_constant, Grid};
use crate::mapscan::phase_of;
use crate::routes::Routes;

/// A step reads this many peaks, or a twelfth of a longer table: about a second of a file of several GB. A shorter table is read at once.
const STEP_PEAKS: u64 = 16_000_000;
const STEPS: u64 = 12;

impl<R: ReadAt> Routes<R> {
    /// Reads one more step of the table the whole-file map of grid `g` needs: the share of the peaks read so far and the m/z reached; None when the table is ready, or
    /// there is none to build (the map is then summed from the peaks at once).
    pub(crate) fn step_scan_cells(&mut self, level: u8, g: &Grid) -> Result<Option<(f64, f64)>> {
        let Some((code, _)) = phase_of(g.mz0, g.dmz).filter(|_| !self.cells.off) else {
            return Ok(None);
        };
        let Some(si) = self.idx.section_of(level, self.pol) else {
            return Ok(None);
        };
        if self
            .cells
            .tables
            .iter()
            .any(|c| c.0 == level && c.1 as usize == code)
        {
            return Ok(None);
        }
        let n = self.idx.sections[si].n_peaks;
        let step = self.cells.step.unwrap_or(STEP_PEAKS.max(n.div_ceil(STEPS)));
        if !self.grow_cells(level, code, step)? {
            return Ok(None);
        }
        let read = self
            .cells
            .growing_at(level, code)
            .map_or(n, |i| self.cells.growing[i].next);
        if read >= n {
            return Ok(None);
        }
        Ok(Some((read as f64 / n as f64, self.idx.mz_at(si, read)?)))
    }

    /// The whole map from the cells read so far, with its background taken away when `bg`; it is not kept among the maps of the file.
    pub(crate) fn map_so_far(
        &mut self,
        level: u8,
        g: &Grid,
        mz1: f64,
        bg: bool,
    ) -> Result<Vec<f32>> {
        self.cells.partial = true;
        let m = self.build_ion_map(level, g, false).and_then(|m| {
            if !bg {
                return Ok(m);
            }
            let b = self.run_background(level, (g.mz0, mz1), (g.nmz, false), false)?;
            Ok(subtract_constant(&m, g.nmz, &b))
        });
        self.cells.partial = false;
        m
    }
}
