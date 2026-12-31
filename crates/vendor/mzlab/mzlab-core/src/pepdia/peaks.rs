//! The peaks of one window by m/z: the trace of a fragment is one short slice of them, over the whole run.

use super::windows::Window;
use crate::centroids::{centroids, estimate, Buf, HR_FALLBACK_FWHM};
use crate::error::Result;
use crate::idxread::{Index, ReadAt};

/// Profile scans the peak width is measured on, spread over the window.
const PROBES: usize = 32;

/// Peaks sorted by m/z, with the turn (the scan of the window) of each.
#[derive(Debug, Default)]
pub(super) struct Peaks {
    pub mz: Vec<f32>,
    pub y: Vec<f32>,
    pub turn: Vec<u32>,
    /// For each half m/z, the first peak at or above it.
    index: Vec<u32>,
    /// Peaks of each turn, and their sum.
    full: Vec<(u32, f64)>,
}

const BINS: f64 = 2.0;

/// Threshold of a centroid in sigma, lower than elsewhere (3): a fragment of a few ions counts here, because the others tell whether it is of the peak.
const FAINT: f64 = 1.2;

impl Peaks {
    /// The place of the first peak at or above `mz`.
    fn at(&self, mz: f64) -> usize {
        let b = (mz.max(0.0) * BINS) as usize;
        let (from, to) = match (self.index.get(b), self.index.get(b + 1)) {
            (Some(a), Some(z)) => (*a as usize, *z as usize),
            _ => return self.mz.len(),
        };
        from + self.mz[from..to].partition_point(|m| f64::from(*m) < mz)
    }

    /// The peaks within `tolerance` of `mz`.
    pub fn slice(&self, mz: f64, tolerance: f64) -> std::ops::Range<usize> {
        let a = self.at(mz - tolerance);
        let mut b = a;
        while b < self.mz.len() && f64::from(self.mz[b]) <= mz + tolerance {
            b += 1;
        }
        a..b
    }

    /// The tallest peak within `tolerance` in each turn of `turns`, into `out` (one place for each).
    pub fn trace(&self, mz: f64, tolerance: f64, turns: (usize, usize), out: &mut [f32]) {
        out.fill(0.0);
        for k in self.slice(mz, tolerance) {
            let t = self.turn[k] as usize;
            if t >= turns.0 && t < turns.1 {
                let o = &mut out[t - turns.0];
                *o = o.max(self.y[k]);
            }
        }
    }

    /// m/z of the tallest peak within `tolerance` in one turn.
    pub fn found(&self, mz: f64, tolerance: f64, turn: usize) -> Option<f64> {
        let mut best: Option<usize> = None;
        for k in self.slice(mz, tolerance) {
            if self.turn[k] as usize == turn && best.is_none_or(|b| self.y[k] > self.y[b]) {
                best = Some(k);
            }
        }
        best.map(|k| f64::from(self.mz[k]))
    }

    /// The part of the m/z of a turn that a tolerance (whole width, share of the m/z) around each of its peaks covers, and the sum of its peaks.
    pub fn crowd(&self, turn: usize, width: f64) -> (f64, f64) {
        let (n, sum) = self.full.get(turn).copied().unwrap_or_default();
        let ends = self.mz.first().zip(self.mz.last());
        let (a, z) = ends.map_or((0.0, 1.0), |(a, z)| (f64::from(*a), f64::from(*z)));
        (f64::from(n) * width * 0.5 * (a + z) / (z - a).max(1.0), sum)
    }

    /// Peaks given as m/z, height and turn, for a test.
    #[cfg(test)]
    pub fn of(mut all: Vec<(f32, f32, u32)>, turns: usize) -> Peaks {
        crate::sortc::by(&mut all, |a, b| a.0.total_cmp(&b.0).then(a.2.cmp(&b.2)));
        let p = Peaks {
            mz: all.iter().map(|p| p.0).collect(),
            y: all.iter().map(|p| p.1).collect(),
            turn: all.iter().map(|p| p.2).collect(),
            ..Peaks::default()
        };
        p.close(turns)
    }

    fn close(mut self, turns: usize) -> Peaks {
        self.full = vec![(0, 0.0); turns];
        for (t, y) in self.turn.iter().zip(&self.y) {
            let f = &mut self.full[*t as usize];
            *f = (f.0 + 1, f.1 + f64::from(*y));
        }
        let last = self.mz.last().map_or(0.0, |m| f64::from(*m));
        let mut k = 0;
        self.index = (0..(last * BINS) as usize + 3)
            .map(|b| {
                while k < self.mz.len() && f64::from(self.mz[k]) * BINS < b as f64 {
                    k += 1;
                }
                k as u32
            })
            .collect();
        self
    }

    /// The scans as centroids, when they are profile.
    fn sharpen(self, turns: usize, hr: bool) -> Peaks {
        let mut by: Vec<(Vec<f64>, Vec<f64>)> = vec![Default::default(); turns];
        for k in 0..self.mz.len() {
            let s = &mut by[self.turn[k] as usize];
            s.0.push(f64::from(self.mz[k]));
            s.1.push(f64::from(self.y[k]));
        }
        drop(self);
        let full: Vec<usize> = (0..turns).filter(|t| !by[*t].0.is_empty()).collect();
        let probes: Vec<(&[f64], &[f64])> = full
            .iter()
            .step_by(full.len().div_ceil(PROBES).max(1))
            .map(|t| (by[*t].0.as_slice(), by[*t].1.as_slice()))
            .collect();
        let mut params = estimate(&probes, if hr { HR_FALLBACK_FWHM } else { 0.7 }).params;
        params.k = FAINT;
        let mut buf = Buf::default();
        let mut all: Vec<(f32, f32, u32)> = vec![];
        for (t, s) in by.iter_mut().enumerate() {
            let (mz, y) = std::mem::take(s);
            let found = centroids(&mz, &y, &params, &mut buf);
            all.extend(
                found
                    .iter()
                    .map(|c| (c.mz as f32, c.value as f32, t as u32)),
            );
        }
        #[allow(clippy::disallowed_methods)] // millions of items, sorted in place
        all.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then(a.2.cmp(&b.2)));
        Peaks {
            mz: all.iter().map(|p| p.0).collect(),
            y: all.iter().map(|p| p.1).collect(),
            turn: all.iter().map(|p| p.2).collect(),
            index: vec![],
            full: vec![],
        }
    }
}

/// The peaks of some windows of one section, read in one pass. `profile` and `hr` are what the scan table says of them.
pub(super) fn read<R: ReadAt>(
    idx: &mut Index<R>,
    section: usize,
    windows: &[&Window],
    (profile, hr): (bool, bool),
) -> Result<Vec<Raw>> {
    let n = idx.arrays(section)?.scan_ids.len();
    let mut lut = vec![u32::MAX; n];
    let mut place = vec![];
    for (k, w) in windows.iter().enumerate() {
        for (turn, pos) in w.scans.iter().enumerate() {
            lut[*pos] = place.len() as u32;
            place.push((k as u32, turn as u32));
        }
    }
    let mut out: Vec<Raw> = windows
        .iter()
        .map(|w| Raw {
            peaks: Peaks::default(),
            turns: w.scans.len(),
            profile,
            hr,
        })
        .collect();
    idx.each_peak_for(section, &lut, |k, mz, y| {
        if y > 0.0 {
            let (w, turn) = place[k];
            let p = &mut out[w as usize].peaks;
            p.mz.push(mz as f32);
            p.y.push(y as f32);
            p.turn.push(turn);
        }
    })?;
    Ok(out)
}

/// Peaks as the index gives them: `ready` is the part of the work that can be shared among threads.
pub(super) struct Raw {
    peaks: Peaks,
    turns: usize,
    profile: bool,
    hr: bool,
}

impl Raw {
    pub fn ready(self) -> Peaks {
        match self.profile {
            true => self.peaks.sharpen(self.turns, self.hr).close(self.turns),
            false => self.peaks.close(self.turns),
        }
    }
}
