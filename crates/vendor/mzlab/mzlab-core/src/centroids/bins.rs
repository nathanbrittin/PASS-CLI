//! A time-of-flight scan that keeps one point per bin of the detector (a timsTOF frame summed over its mobility ramp): the scan is labelled centroid, but
//! an ion is a few neighbouring points, so a detection that takes each point for a peak gives one row per bin. `bin_of` finds the grid of the bins from
//! the spacing of the points and `Near` joins the points of each peak, a piece of the table at a time (`bins_index` reads the file so).
//!
//! The bins are even in time, so the distance of two of them over the square root of their m/z is one number for the whole range. A peak list has no such
//! number: its closest points are peaks apart, at any distance.

use std::mem::{replace, take};

use crate::error::Result;
use crate::idxread::{Index, ReadAt};

/// Peaks read at each of `AT` (shares of the m/z-ordered table): a few hundred kB whatever the size of the run.
const PIECE: u64 = 1 << 16;
const AT: [f64; 3] = [0.25, 0.5, 0.75];
/// The closest spacings of a piece: at least this many, and at least this share of all of them.
const LEAST: usize = 200;
const SHARE: f64 = 0.05;
/// How far a spacing may be from one bin, and the share of the closest ones that must be within it.
const TOL: f64 = 0.05;
const ON_GRID: f64 = 0.95;
/// The points of a peak are up to this many bins from its top, its highest point; two tops are never closer. The window of a peak is then five bins, about
/// twice the width of a timsTOF peak.
const HALF: f64 = 2.5;
/// What decides a peak is at most this many bins from it: its points, the tops that could take them, and the points around those.
const REACH: f64 = 4.0 * HALF + 0.5;
/// The section of level 1 with most peaks, as it is in the file.
fn survey<R: ReadAt>(index: &Index<R>) -> Option<usize> {
    let own = index
        .keys
        .iter()
        .filter(|(n, _)| n.starts_with("1/") && !n.ends_with("/all"));
    own.map(|(_, i)| *i)
        .max_by_key(|&i| index.sections.get(i).map_or(0, |s| s.n_peaks))
}

/// The bin of the MS1 scans of `index` as `distance / sqrt(m/z)`; `None` when they are peak lists, or profile scans (`centroid_index` reduces those).
pub fn bin_of<R: ReadAt>(index: &mut Index<R>) -> Option<f64> {
    if !index.hr1() || index.scans.iter().any(|s| s.level == 1 && s.profile) {
        return None;
    }
    let si = survey(index)?;
    let (n_peaks, n_scans) = (index.sections[si].n_peaks, index.sections[si].n_scans);
    let mut found = Vec::with_capacity(AT.len());
    for q in AT {
        let a = (n_peaks as f64 * q) as u64;
        let mut last = vec![f64::NAN; n_scans];
        let mut gaps = Vec::new();
        let read = index.each_mz(si, a, (a + PIECE).min(n_peaks), |pos, mz| {
            if let Some(l) = last.get_mut(pos) {
                if mz > *l {
                    gaps.push((mz - *l) / libm::sqrt(mz));
                }
                *l = mz;
            }
        });
        read.ok()?;
        found.push(closest(gaps)?);
    }
    crate::sortc::by(&mut found, f64::total_cmp);
    let c = found[found.len() / 2];
    found
        .iter()
        .all(|x| (x / c - 1.0).abs() <= TOL)
        .then_some(c)
}

/// The spacing the closest points of a piece share; `None` when they are not on one grid.
fn closest(mut gaps: Vec<f64>) -> Option<f64> {
    crate::sortc::by(&mut gaps, f64::total_cmp);
    // the first of the sorted spacings are the closest ones: the middle of those within half a bin of the fifth percentile is the bin
    let low = *gaps.get(gaps.len() / 20)?;
    let within = |c: f64, t: f64| {
        let (a, b) = (c * (1.0 - t), c * (1.0 + t));
        gaps.partition_point(|&g| g < a)..gaps.partition_point(|&g| g <= b)
    };
    let near = within(low, 0.5);
    let c = *gaps.get((near.start + near.end) / 2)?;
    let (near, on) = (within(c, 0.5).len(), within(c, TOL).len());
    let enough = near >= LEAST && near as f64 >= SHARE * gaps.len() as f64;
    // nothing is closer than one bin, but for the few points of a frame with another calibration
    let below = within(c, 0.5).start as f64 <= (1.0 - ON_GRID) * near as f64;
    (enough && below && on as f64 >= ON_GRID * near as f64).then_some(c)
}

const NONE: u32 = u32::MAX;

/// The scan of a peak, its m/z and its intensity.
pub(super) type Peak = (u32, f64, f64);

/// A piece of the table: the points, each with the one before and after it in its scan when it is near.
#[derive(Default)]
pub(super) struct Near {
    c: f64,
    /// The m/z of the peaks wanted, the second one not in.
    lo: f64,
    hi: f64,
    /// Per scan its last point.
    last: Vec<u32>,
    mz: Vec<f64>,
    y: Vec<f64>,
    pos: Vec<u32>,
    before: Vec<u32>,
    after: Vec<u32>,
    top: Vec<bool>,
    /// The peaks of one point, those of more, and all of them: kept, as a new buffer for each piece costs as much as its work.
    one: Vec<Peak>,
    more: Vec<Peak>,
    pub(super) all: Vec<Peak>,
}

impl Near {
    pub(super) fn new(c: f64, n_scans: usize) -> Near {
        Near {
            c,
            last: vec![NONE; n_scans],
            ..Near::default()
        }
    }

    /// Takes the points of section `si` that make the peaks with an m/z from that of point `a` to that of point `b` (not in): ranges side by side give each
    /// peak once.
    pub(super) fn load<R: ReadAt>(
        &mut self,
        index: &mut Index<R>,
        si: usize,
        (a, b): (u64, u64),
    ) -> Result<()> {
        let n = index.sections[si].n_peaks;
        // the points around the range decide its first and last peaks
        let mut from = 0;
        self.lo = f64::NEG_INFINITY;
        if a > 0 {
            self.lo = index.mz_at(si, a)?;
            from = index.search(si, self.lo - self.bins(self.lo, REACH), false)?;
        }
        let mut to = n;
        self.hi = f64::INFINITY;
        if b < n {
            self.hi = index.mz_at(si, b)?;
            to = index.search(si, self.hi + self.bins(self.hi, REACH), true)?;
        }
        self.clear();
        index.each_peak(si, from, to, |pos, mz, y| self.push(pos, mz, y))
    }

    /// Joins the points loaded: `all` then has the peaks in order of m/z.
    pub(super) fn join(&mut self) {
        self.find_tops();
        self.find_peaks();
    }

    /// `k` bins at `mz`, as a distance.
    fn bins(&self, mz: f64, k: f64) -> f64 {
        k * self.c * mz.max(0.0).sqrt()
    }

    fn clear(&mut self) {
        self.pos.iter().for_each(|&p| self.last[p as usize] = NONE);
        self.mz.clear();
        self.y.clear();
        self.pos.clear();
        self.before.clear();
        self.after.clear();
        self.top.clear();
    }

    fn push(&mut self, pos: usize, mz: f64, y: f64) {
        let i = self.mz.len() as u32;
        let Some(last) = self.last.get_mut(pos) else {
            return;
        };
        let mut before = replace(last, i);
        // most points are alone: without a link nothing more is asked of them
        match self.mz.get(before as usize) {
            Some(m) if mz - m <= self.bins(mz, HALF) => self.after[before as usize] = i,
            _ => before = NONE,
        }
        self.mz.push(mz);
        self.y.push(y);
        self.pos.push(pos as u32);
        self.before.push(before);
        self.after.push(NONE);
    }

    /// The points of the scan of `i` up to `HALF` bins from it, going along `links`.
    fn around<'a>(&'a self, i: usize, links: &'a [u32]) -> impl Iterator<Item = usize> + 'a {
        let (mz, reach) = (self.mz[i], self.bins(self.mz[i], HALF));
        let step = |j: &usize| links.get(*j).map(|&k| k as usize);
        std::iter::successors(step(&i), move |j| step(j))
            .take_while(move |&j| j < self.mz.len() && (self.mz[j] - mz).abs() <= reach)
    }

    /// Whether no point of the scan is near `i`.
    fn alone(&self, i: usize) -> bool {
        (self.before[i], self.after[i]) == (NONE, NONE)
    }

    /// A top is higher than the points around it; of equal ones the first is.
    fn find_tops(&mut self) {
        let mut tops = take(&mut self.top);
        let top = |i: usize| {
            self.alone(i)
                || self.around(i, &self.before).all(|j| self.y[j] < self.y[i])
                    && self.around(i, &self.after).all(|j| self.y[j] <= self.y[i])
        };
        tops.extend((0..self.mz.len()).map(top));
        self.top = tops;
    }

    /// The peaks with an m/z in `lo..hi`, in order: the m/z is the mean of the points, the intensity their sum. A point between two tops goes to the nearest,
    /// the first when they are even.
    fn find_peaks(&mut self) {
        let (lo, hi) = (self.lo, self.hi);
        // the peaks of one point are in order already; those of more are put in order and among them
        let (mut one, mut more) = (take(&mut self.one), take(&mut self.more));
        one.clear();
        more.clear();
        for i in (0..self.mz.len()).filter(|&i| self.top[i]) {
            if self.alone(i) {
                if lo <= self.mz[i] && self.mz[i] < hi {
                    one.push((self.pos[i], self.mz[i], self.y[i]));
                }
                continue;
            }
            let (at, mut sum, mut off) = (self.mz[i], self.y[i], 0.0);
            let mut add = |j: usize| {
                sum += self.y[j];
                off += self.y[j] * (self.mz[j] - at);
            };
            let nearest = |j: usize, links: &[u32]| {
                let mut tops = self.around(j, links).filter(|&k| self.top[k]);
                tops.next().map(|k| (self.mz[k] - self.mz[j]).abs())
            };
            // half a bin says which top is nearer: the bins of two scans of a run are not the same to the last digit
            let slack = self.bins(at, 0.5);
            for j in self.around(i, &self.before) {
                if nearest(j, &self.before).is_none_or(|d| at - self.mz[j] < d - slack) {
                    add(j);
                }
            }
            for j in self.around(i, &self.after) {
                if nearest(j, &self.after).is_none_or(|d| self.mz[j] - at < d + slack) {
                    add(j);
                }
            }
            let mz = if sum > 0.0 { at + off / sum } else { at };
            if lo <= mz && mz < hi {
                more.push((self.pos[i], mz, sum));
            }
        }
        let order = |x: &Peak, y: &Peak| x.1.total_cmp(&y.1).then(x.0.cmp(&y.0));
        crate::sortc::by(&mut more, order);
        self.all.clear();
        let mut next = more.iter().peekable();
        for p in &one {
            while let Some(q) = next.next_if(|q| order(q, p).is_lt()) {
                self.all.push(*q);
            }
            self.all.push(*p);
        }
        self.all.extend(next);
        (self.one, self.more) = (one, more);
    }
}

#[cfg(test)]
#[path = "tests_bins.rs"]
mod tests;
