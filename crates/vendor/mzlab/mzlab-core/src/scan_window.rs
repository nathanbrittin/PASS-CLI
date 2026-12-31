//! A short window of a very long peak table, read from the scans of the file. The table is in order of m/z over the whole run, so the spectrum of one
//! scan walks all of it: seconds for a file of several GB. With the source at hand (`mzml_route`) the few scans of the window are read instead,
//! their peaks brought to the precision and the order of the table: the sums, and so the bytes of the answer, are the same.
//! The sum of each scan is compared with the one the index holds; any difference, or a scan that cannot be read, sends the request back to the table.

use crate::error::{Error, Result};
use crate::idxread::ReadAt;
use crate::routes::{Query, Routes};
use crate::source::Scansioni;

/// A table shorter than this is walked: it takes a fraction of a second.
const LONG_TABLE: u64 = 4_000_000;
/// The most peaks taken from the scans, as the mean scan of the section counts them (24 bytes each while they are held).
const MOST_PEAKS: u64 = 4_000_000;
/// The window is read from its scans when it holds at most this share of the table (a scan costs more per peak: text to decode).
const SHARE: u64 = 32;

/// The scans of one window: section, positions in it, and their peaks (position, m/z, intensity) in the order of the table.
pub(crate) struct Window {
    si: usize,
    at: Vec<usize>,
    peaks: Vec<(usize, f64, f64)>,
}

/// What a request may take from the scans: nothing unless `mzml_route` turns it on, which it does while it holds the source.
#[derive(Default)]
pub(crate) struct Direct {
    on: bool,
    /// From how many peaks a table is long (`LONG_TABLE`, less in the tests).
    #[cfg(test)]
    pub long: Option<u64>,
    wanted: Option<(usize, Vec<usize>)>,
    held: Vec<Window>,
    /// How many windows were read from their scans.
    #[cfg(test)]
    pub read: usize,
}

impl Direct {
    fn long_table(&self) -> u64 {
        #[cfg(test)]
        if let Some(n) = self.long {
            return n;
        }
        LONG_TABLE
    }
}

impl<R: ReadAt> Routes<R> {
    /// `/api/spectrum` with the source of the scans at hand: the same answer as `handle`.
    pub(crate) fn spectrum_with_scans<M: Scansioni + ?Sized>(
        &mut self,
        q: &Query,
        mzml: &mut M,
    ) -> Result<Option<String>> {
        self.step_from_scans(q.level(), mzml);
        self.direct.on = true;
        let mut out = self.handle("/api/spectrum", q);
        // a request asks for one window, or two (a level with profile and centroid scans)
        while let Some((si, at)) = self.direct.wanted.take() {
            match self.read_window(si, at, mzml) {
                Some(w) => self.direct.held.push(w),
                None => self.direct.on = false,
            }
            out = self.handle("/api/spectrum", q);
        }
        self.direct.on = false;
        self.direct.held.clear();
        out
    }

    /// Hands `f` the peaks of the scans `ok` of section `si`, in the order of the table (`f` may get peaks of other scans too).
    pub(crate) fn window_peaks(
        &mut self,
        si: usize,
        ok: &[bool],
        n: usize,
        mut f: impl FnMut(usize, f64, f64),
    ) -> Result<()> {
        let (peaks, scans) = (
            self.idx.sections[si].n_peaks,
            self.idx.sections[si].n_scans.max(1) as u64,
        );
        let points = (peaks / scans).saturating_mul(n as u64);
        if self.direct.on
            && peaks >= self.direct.long_table()
            && points <= MOST_PEAKS
            && points.saturating_mul(SHARE) <= peaks
        {
            let at: Vec<usize> = (0..ok.len()).filter(|&j| ok[j]).collect();
            if let Some(w) = self.direct.held.iter().find(|w| w.si == si && w.at == at) {
                w.peaks.iter().for_each(|&(p, m, y)| f(p, m, y));
                return Ok(());
            }
            self.direct.wanted = Some((si, at));
            return Err(Error::new("error.badIndex")); // never seen: `spectrum_with_scans` reads the window and asks again
        }
        self.idx.each_peak(si, 0, peaks, f)
    }

    /// Whether the peak table of `level` is long enough to read scans from the file instead.
    pub(crate) fn long_section(&self, level: u8) -> bool {
        self.idx
            .section_of(level, self.pol)
            .is_some_and(|si| self.idx.sections[si].n_peaks >= self.direct.long_table())
    }

    /// m/z and intensity of the scan at position `j` of section `si`, in table order, read from the file (`scan_points` for one scan).
    pub(crate) fn table_points<M: Scansioni + ?Sized>(
        &mut self,
        si: usize,
        j: usize,
        mzml: &mut M,
    ) -> Option<(Vec<f64>, Vec<f64>)> {
        Some(
            self.read_window(si, vec![j], mzml)?
                .peaks
                .into_iter()
                .map(|p| (p.1, p.2))
                .unzip(),
        )
    }

    /// The spacing of the points of a long profile level as `point_step` reads it (the first of 20 scans from the middle of the run with more than 20
    /// points), from the file. Left to the index when no scan has them, or the level also holds centroids; single precision is `prime_steps`'s.
    pub(crate) fn step_from_scans<M: Scansioni + ?Sized>(&mut self, level: u8, mzml: &mut M) {
        let Some(si) = self
            .idx
            .section_of(level, self.pol)
            .filter(|_| self.long_section(level))
        else {
            return;
        };
        if self.idx.sections[si].f4
            || self.steps.iter().any(|(l, _)| *l == level)
            || self
                .idx
                .scans
                .iter()
                .any(|s| s.level == level && !s.profile)
        {
            return;
        }
        let n = self.idx.sections[si].n_scans;
        for j in n / 2..n.min(n / 2 + 20) {
            match self.table_points(si, j, mzml) {
                Some((mz, _)) if mz.len() > 20 => {
                    self.steps.push((
                        level,
                        Some(crate::profspec::step_of(&mz).unwrap_or(crate::profspec::FINEST)),
                    ));
                    return;
                }
                Some(_) => {}
                None => return,
            }
        }
    }

    /// The peaks of the scans `at` as the table has them; `None` when a scan cannot be read or is not the one that was indexed.
    fn read_window<M: Scansioni + ?Sized>(
        &mut self,
        si: usize,
        at: Vec<usize>,
        mzml: &mut M,
    ) -> Option<Window> {
        let f4 = self.idx.sections[si].f4;
        let (ar, scans) = self.idx.arrays_scans(si).ok()?;
        let as_stored = |v: f64| if f4 { f64::from(v as f32) } else { v };
        let mut peaks = Vec::new();
        for &j in &at {
            let (mz, y) = mzml
                .spettro(scans.get(*ar.scan_ids.get(j)? as usize)?)
                .ok()?;
            let first = peaks.len();
            peaks.try_reserve(mz.len()).ok()?;
            peaks.extend(
                mz.iter()
                    .zip(&y)
                    .map(|(&m, &v)| (j, as_stored(m), as_stored(v))),
            );
            if peaks[first..].iter().any(|p| !p.1.is_finite()) {
                return None;
            }
            in_order(&mut peaks[first..]);
            let sum = peaks[first..].iter().fold(0.0, |a, p| a + p.2);
            if sum.to_bits() != ar.sumint.get(j)?.to_bits() {
                return None;
            }
        }
        in_order(&mut peaks);
        #[cfg(test)]
        {
            self.direct.read += 1;
        }
        Some(Window { si, at, peaks })
    }
}

/// By m/z; equal ones by scan, then as the scan has them (the sort is stable and the scans come one after the other): the order of the table.
#[allow(clippy::disallowed_methods)] // runs already in order, the std sort finds them in one pass
fn in_order(p: &mut [(usize, f64, f64)]) {
    p.sort_by(|a, b| a.1.total_cmp(&b.1));
}

#[cfg(test)]
#[path = "scan_window_tests.rs"]
mod tests;
