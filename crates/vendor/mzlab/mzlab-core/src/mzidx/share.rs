//! A section whose peaks are those of another one (docs/agenti/mzidx-shared.md): in a file with both polarities the section of one of them holds scans that the
//! section of all has too. It keeps its arrays per scan and its fence, and for the peaks only how many of its own come before each block of that table: the
//! reader takes them from there (`idxshared.rs`). Told to the table as it writes its peaks.

use super::{Num, Offsets, Output, Totals, BLOCK};
use crate::error::Result;

/// The place of a scan that the section does not hold.
const OUT: u32 = u32::MAX;

/// Whether a section of `own` peaks reads them from the table of `all`. A small section stays a table of its own: it costs little room, and reading it from
/// a much longer table costs time (at most four peaks read for each one kept).
pub(super) fn shares(own: u64, all: u64) -> bool {
    own >= BLOCK && own.saturating_mul(4) >= all
}

/// What a table notes for one section that shares its peaks.
pub(super) struct Shared<T: Num> {
    /// The place in the section of each scan of the table.
    place: Vec<u32>,
    off: Offsets,
    n: u64,
    before: Vec<u64>,
    fence: Vec<T>,
}

impl<T: Num> Shared<T> {
    /// The section of the scans `own` of a table of the scans `all`, both ascending.
    pub(super) fn new(all: &[usize], own: &[usize], off: Offsets) -> Self {
        let mut left = (0u32..).zip(own).peekable();
        let place = all
            .iter()
            .map(|i| left.next_if(|x| x.1 == i).map_or(OUT, |x| x.0))
            .collect();
        Shared {
            place,
            off,
            n: 0,
            before: Vec::new(),
            fence: Vec::new(),
        }
    }

    /// The m/z and the scan of the peaks of the table from the one at `at`.
    pub(super) fn see(&mut self, at: u64, peaks: impl Iterator<Item = (T, u32)>) {
        for (i, (mz, pos)) in (at..).zip(peaks) {
            if i.is_multiple_of(BLOCK) {
                self.before.push(self.n);
            }
            if self.place.get(pos as usize).is_some_and(|k| *k != OUT) {
                if self.n.is_multiple_of(BLOCK) {
                    self.fence.push(mz);
                }
                self.n += 1;
            }
        }
    }

    /// Writes the fence, the counts and the sums of each scan, which are those the table has.
    pub(super) fn finish(&self, out: &mut dyn Output, table: &Totals) -> Result<()> {
        let mut b = vec![0; self.fence.len() * T::SIZE];
        b.chunks_exact_mut(T::SIZE)
            .zip(&self.fence)
            .for_each(|(c, v)| v.le(c));
        out.write_at(self.off.fence, &b)?;
        let b: Vec<u8> = self.before.iter().flat_map(|n| n.to_le_bytes()).collect();
        out.write_at(self.off.before, &b)?;
        for (at, all) in [
            (self.off.sumint, &table.acc),
            (self.off.bp_mz, &table.bpm),
            (self.off.bp_inten, &table.bpy),
        ] {
            let own = all.iter().zip(&self.place).filter(|x| *x.1 != OUT);
            let b: Vec<u8> = own.flat_map(|x| x.0.to_le_bytes()).collect();
            out.write_at(at, &b)?;
        }
        Ok(())
    }
}
