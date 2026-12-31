//! The m/z axis of the profile scans of a single quadrupole (`Mass Raw Data`). A record holds only its samples: the scan range is in `Status`, and the samples cover it evenly, with a margin on
//! each side. The same run holds centroid scans of the same ions, so the file itself confirms the axis: the strongest centroids must fall on the profile peaks. An axis that they do not confirm is
//! not used. Method and measures: docs/agenti/shimadzu.md.

use super::rec;

/// Samples before the start of the scan range and after its end.
const BEFORE: usize = 12;
const AFTER: usize = 14;
/// A sample from this value up holds `(value - PACKED) * 32` counts.
const PACKED: u16 = 0x8000;
/// Profile scans asked to confirm the axis, spread over the run.
const ASKED: usize = 200;
/// How far (records) the centroid scan of the same polarity may be.
const NEAR: usize = 4;
/// The ions taken from a centroid scan: the strongest, this many times above its median, the highest in `ALONE` m/z.
const IONS: usize = 10;
const STRONG: u64 = 6;
const ALONE: f64 = 3.0;
/// The profile peak is looked for in this half-width (m/z), and it agrees with the centroid within `AGREES`.
const LOOK: f64 = 2.5;
const AGREES: f64 = 0.3;
/// An eighth of the range counts with this many ions; two of them must agree, and four ions out of five in all.
const EIGHTH: usize = 5;

/// The axis of the profile scans of a file and what confirmed it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Axis {
    /// The scan range (m/z): the first and the last sample given.
    pub low: f64,
    pub high: f64,
    /// Samples of a record, margins included.
    n: usize,
    /// Ions found in the centroid and in the profile scans, and how many agree.
    pub ions: usize,
    pub agree: usize,
}

/// The counts of the samples of a profile record.
fn counts(r: &[u8]) -> impl Iterator<Item = u64> + '_ {
    let samples = r.get(rec::LC_HEAD..).unwrap_or(&[]).chunks_exact(2);
    samples.map(|b| match u16::from_le_bytes([b[0], b[1]]) {
        v if v >= PACKED => u64::from(v - PACKED) * 32,
        v => u64::from(v),
    })
}

/// The value at place `k` of the sorted `v`, by bisection on the value: a sort costs kilobytes of `.wasm`.
fn ranked(v: &[u64], k: usize) -> u64 {
    let (mut low, mut high) = (0, v.iter().copied().max().unwrap_or(0));
    while low < high {
        let mid = low + (high - low) / 2;
        if v.iter().filter(|y| **y <= mid).count() > k {
            high = mid;
        } else {
            low = mid + 1;
        }
    }
    low
}

impl Axis {
    /// The axis that the range of `Status` (`u16` at 14 and 16, whole m/z) gives to records of `n` samples.
    fn of(status: &[u8], n: usize) -> Option<Axis> {
        let (low, high) = (rec::u16_at(status, 14)?, rec::u16_at(status, 16)?);
        (low < high && n > BEFORE + AFTER + 1).then_some(Axis {
            low: low.into(),
            high: high.into(),
            n,
            ions: 0,
            agree: 0,
        })
    }

    /// Whether the record `r` is a profile scan of this axis.
    pub(super) fn covers(&self, r: &[u8]) -> bool {
        rec::is_profile(r) && r.len() == rec::LC_HEAD + 2 * self.n
    }

    /// The steps between the two ends of the range.
    fn steps(&self) -> f64 {
        (self.n - BEFORE - AFTER - 1) as f64
    }

    /// Samples inside the range.
    pub(super) fn inside(&self) -> usize {
        self.n - BEFORE - AFTER
    }

    /// The samples of the record `r` inside the range: (m/z, counts).
    pub(super) fn points(&self, r: &[u8]) -> Vec<(f64, u64)> {
        let (steps, range) = (self.steps(), self.high - self.low);
        counts(r)
            .skip(BEFORE)
            .take(self.inside())
            .enumerate()
            // one division, so that both ends are the ones of the method
            .map(|(j, y)| ((self.low * steps + j as f64 * range) / steps, y))
            .collect()
    }

    /// The distance (m/z) of the profile peak from the centroid at `mz`; `None` when no clear peak is near.
    fn distance(&self, y: &[u64], mz: f64) -> Option<f64> {
        let step = (self.high - self.low) / self.steps();
        let at = BEFORE as f64 + (mz - self.low) / step;
        let (half, w) = (LOOK / step, ((AGREES / step).round() as usize).max(1));
        if at < half {
            return None;
        }
        let from = (at - half) as usize;
        let near = y.get(from..(at + half) as usize + 1)?;
        // sums of `w` samples, so that a spike of one sample is not the peak
        let sums: Vec<u64> = near.windows(w).map(|s| s.iter().sum()).collect();
        let (top, &most) = sums.iter().enumerate().max_by_key(|p| p.1)?;
        let base = ranked(&sums, sums.len() / 2);
        if most < 3 * base + 30 * w as u64 {
            return None;
        }
        // the middle of the peak at half of its height
        let low = |v: &&u64| **v <= (most + base) / 2;
        let left = top - sums[..top].iter().rev().position(|v| low(&v))?;
        let right = top + sums[top..].iter().position(|v| low(&v))?;
        let mid = (left + right - 1) as f64 / 2.0 + (w - 1) as f64 / 2.0;
        Some((from as f64 + mid - at) * step)
    }

    /// Asks the centroid scans of the run (`record(i)`, `i < n`): each strong ion is looked for in the profile scan next to it.
    fn confirmed<'a>(
        mut self,
        record: &impl Fn(usize) -> Option<&'a [u8]>,
        n: usize,
    ) -> Option<Axis> {
        let own: Vec<usize> = (0..n)
            .filter(|&i| record(i).is_some_and(|r| self.covers(r)))
            .collect();
        let mut eighths = [(0usize, 0usize); 8];
        for &i in own.iter().step_by(own.len().div_ceil(ASKED).max(1)) {
            let r = record(i)?;
            let polarity = rec::lc_polarity(r);
            let centroids = (1..=NEAR)
                .flat_map(|d| [Some(i + d), i.checked_sub(d)])
                .flatten()
                .filter(|&k| k < n)
                .filter_map(record)
                .filter(|c| rec::lc_polarity(c) == polarity)
                .find_map(|c| Some((c, rec::lc_shape(c)?)));
            let Some((c, shape)) = centroids else {
                continue;
            };
            let ions: Vec<(f64, u64)> = (0..shape.npk)
                .map(|j| rec::point(c, &shape, j))
                .map(|(mz, _, y)| (f64::from(mz) / 20.0, y))
                .collect();
            let heights: Vec<u64> = ions.iter().map(|p| p.1).collect();
            let least = ranked(&heights, heights.len().saturating_sub(IONS))
                .max(STRONG * ranked(&heights, heights.len() / 2));
            let y: Vec<u64> = counts(r).collect();
            for &(mz, h) in ions.iter().filter(|p| p.1 >= least) {
                if ions.iter().any(|q| q.1 > h && (q.0 - mz).abs() < ALONE) {
                    continue;
                }
                if let Some(d) = self.distance(&y, mz) {
                    let k = (mz - self.low) / (self.high - self.low) * 8.0;
                    let e = &mut eighths[(k as usize).min(7)];
                    e.0 += 1;
                    e.1 += usize::from(d.abs() <= AGREES);
                }
            }
        }
        self.ions = eighths.iter().map(|e| e.0).sum();
        self.agree = eighths.iter().map(|e| e.1).sum();
        let most = |e: &&(usize, usize)| e.0 >= EIGHTH && 2 * e.1 > e.0;
        (eighths.iter().filter(most).count() >= 2 && 5 * self.agree >= 4 * self.ions)
            .then_some(self)
    }
}

/// The axis of the profile scans among the `n` records of a run, when its centroid scans confirm it.
pub(super) fn axis<'a>(
    status: &[u8],
    record: impl Fn(usize) -> Option<&'a [u8]>,
    n: usize,
) -> Option<Axis> {
    let first = (0..n).filter_map(&record).find(|r| rec::is_profile(r))?;
    Axis::of(status, (first.len() - rec::LC_HEAD) / 2)?.confirmed(&record, n)
}

#[cfg(test)]
#[path = "profile_tests.rs"]
mod tests;
