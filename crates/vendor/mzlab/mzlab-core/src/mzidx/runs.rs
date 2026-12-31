//! The peaks of one scan counted, kept or sent to the scratch file (pass 1 of the `.mzidx` builder) and put in their buckets (its rounds). The peaks of a
//! scan come by m/z, so neighbours share a bucket: a run of them costs one look at the counter, and two comparisons a peak instead of its bucket.
//! Peaks in any order, and values out of the axis, give the same counts and the same places as one peak at a time.

use super::{bucket, Group, Num, Peak, Sec};
use crate::error::Result;
use crate::mzidx_spill::{Parts, Spill};
use crate::mzml::Spectrum;

/// No m/z this far below the end of its bucket is rounded into the next one by `f32` (half its step is 2^-11 below 2^14).
const ROUNDED: f64 = 1.0 / 1024.0;

/// Adds the buckets of `mz` to `counts`, and the ones of its rounded values to `counts32` when there are any (level 1).
#[allow(clippy::cast_possible_truncation)] // rounded on purpose
fn tally(mz: &[f64], counts: &mut [u32], counts32: &mut [u32]) {
    let mut left = mz;
    while let Some(&x) = left.first() {
        let b = bucket(x);
        // the values whose two buckets are sure to be this one; the others (an edge, a value out of the axis) one at a time
        let (lo, hi) = (b as f64, (b + 1) as f64 - ROUNDED);
        let end = left.iter().position(|&x| !(x >= lo && x < hi));
        let n = end.unwrap_or(left.len());
        let (n, b32) = match n {
            0 => (1, bucket(f64::from(x as f32))),
            n => (n, b),
        };
        for (c, b) in [(&mut *counts, b), (&mut *counts32, b32)] {
            if let Some(c) = c.get_mut(b) {
                *c += n as u32;
            }
        }
        left = left.get(n..).unwrap_or_default();
    }
}

impl Group {
    /// The peaks of scan `pos`: counted, then kept (`keep`, the room is there) or sent to the scratch file (`spill`, when there is one).
    #[allow(clippy::indexing_slicing, clippy::cast_possible_truncation)] // `j` is below the length; the `f32` peaks are what the section writes (`Num::from64`)
    pub(super) fn put(
        &mut self,
        keep: bool,
        (s, pos): (&Spectrum, u32),
        spill: Option<(&mut Parts, &mut dyn Spill)>,
    ) -> Result<()> {
        // `counts32` is empty but for level 1
        tally(&s.mz, &mut self.counts, &mut self.counts32);
        let wide = |j: usize| (s.mz[j], s.intensity_f64(j));
        let narrow = |j: usize| (s.mz[j] as f32, s.intensity_f64(j) as f32);
        let n = s.mz.len();
        match (keep, self.f32, spill) {
            (true, true, _) => {
                self.kept32
                    .extend((0..n).map(narrow).map(|(mz, it)| Peak { mz, it, pos }))
            }
            (true, false, _) => {
                self.kept
                    .extend((0..n).map(wide).map(|(mz, it)| Peak { mz, it, pos }))
            }
            (false, true, Some((parts, sp))) => parts.push32(sp, (n, pos), &narrow)?,
            (false, false, Some((parts, sp))) => {
                parts.push(sp, (n, pos, self.level == 1), &wide)?
            }
            (false, _, None) => {}
        }
        Ok(())
    }
}

impl<T: Num> Sec<T> {
    /// `n` peaks of scan `pos` (`peak(j)`: m/z and intensity) put in their buckets of the round; the ones of other rounds are left out.
    #[allow(clippy::indexing_slicing)] // a bucket is below `NB`, the length of `cursor`
    pub(super) fn place(&mut self, n: usize, pos: u32, peak: &impl Fn(usize) -> (f64, f64)) {
        let read = |j: usize| {
            let (mz, it) = peak(j);
            let (mz, it) = (T::from64(mz), T::from64(it));
            Peak { mz, it, pos }
        };
        let mut j = 0;
        while j < n {
            let mut p = read(j);
            let b = bucket(p.mz.to64());
            j += 1;
            if b < self.lo || b >= self.hi {
                continue;
            }
            let (lo, hi) = (b as f64, (b + 1) as f64);
            let mut at = self.cursor[b];
            loop {
                if let Some(slot) = self.round.get_mut(at) {
                    *slot = p;
                }
                at += 1;
                if j == n {
                    break;
                }
                p = read(j);
                // out of the bucket, or of the axis: it is read again on its own
                if !(p.mz.to64() >= lo && p.mz.to64() < hi) {
                    break;
                }
                j += 1;
            }
            self.cursor[b] = at;
        }
    }
}

#[cfg(test)]
#[path = "runs_tests.rs"]
mod tests;
