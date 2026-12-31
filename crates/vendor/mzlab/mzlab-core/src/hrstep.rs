//! The step between the points of ONE profile scan, by m/z, for the mean of several scans: the points of an FT or Orbitrap scan move a little from those of
//! the next one, so the spacing of the mean says nothing. Reference: `Own` and `_closed` of `mzlab/peaks.py`.

/// Points of a scan nearer than this are the same point, those farther than `FAR` of their m/z do not follow each other.
const SAME: f64 = 1e-4;
const FAR: f64 = 1e-4;
/// A stretch of m/z over which the step is one number, and how many on each side are read with it.
const STRETCH: f64 = 1.02;
const BESIDE: i64 = 3;
/// Pairs of points read in a stretch.
const PAIRS: usize = 400;

/// The step of a scan as a share of m/z, for each stretch that has one: the lower quartile of the spacings there, since a few pairs may be nearer than a
/// step, where two pieces of a scan meet.
pub struct Own {
    first: f64,
    keys: Vec<i64>,
    share: Vec<f64>,
}

fn stretch(m: f64, first: f64) -> i64 {
    (libm::log(m / first) / libm::log(STRETCH)).floor() as i64
}

impl Own {
    /// The step at `m`, `None` where the points of a scan are far apart: there the points around say more.
    pub fn at(&self, m: f64) -> Option<f64> {
        let k = stretch(m, self.first);
        let next = self.keys.partition_point(|q| *q < k);
        let near = next.saturating_sub(1)..(next + 1).min(self.keys.len());
        let far = |q: &usize| (self.keys[*q] - k).abs();
        let best = near.min_by_key(far).filter(|q| far(q) <= BESIDE);
        best.map(|q| m * self.share[q])
    }

    /// Read from the points of the scans, (scan, m/z), in the order of m/z.
    pub fn of(scans: usize, points: impl Iterator<Item = (usize, f64)>) -> Own {
        let mut read = OwnRead::new(scans);
        points.for_each(|(scan, m)| read.see(scan, m));
        read.done()
    }

    /// Each intensity with the teeth of the mean filled: a point between two others that are no farther from each other than two points of one scan takes the
    /// lower of the two, when it is higher. On a common grid nothing lies between two such points.
    pub(crate) fn closed(&self, mz: &[f64], y: &[f64]) -> Vec<f64> {
        let fill = |i: usize| {
            let reach = 1.2 * self.at(mz[i]).unwrap_or(0.0);
            // the highest point after `i`, up to each one within reach
            let ahead = (i + 1..mz.len()).take_while(|&b| mz[b] - mz[i] <= reach);
            let mut top = 0.0;
            let tops: Vec<f64> = ahead
                .map(|b| {
                    top = y[b].max(top);
                    top
                })
                .collect();
            let (mut n, mut best) = (tops.len(), y[i]);
            for a in (0..i).rev().take_while(|&a| mz[i] - mz[a] <= reach) {
                while n > 0 && mz[i + n] - mz[a] > reach {
                    n -= 1;
                }
                if n == 0 {
                    break;
                }
                best = best.max(y[a].min(tops[n - 1]));
            }
            best
        };
        (0..mz.len()).map(fill).collect()
    }
}

/// Reads the points of a window in the order of m/z, whatever scan each comes from.
pub(crate) struct OwnRead {
    last: Vec<f64>,
    first: f64,
    /// Stretch and spacings of its first pairs of points.
    pairs: Vec<(i64, Vec<f64>)>,
    /// The end of the running stretch, less a hair: below it no logarithm is needed.
    end: f64,
}

impl OwnRead {
    pub(crate) fn new(scans: usize) -> OwnRead {
        OwnRead {
            last: vec![f64::NEG_INFINITY; scans],
            first: 0.0,
            pairs: vec![],
            end: 0.0,
        }
    }

    pub(crate) fn see(&mut self, scan: usize, m: f64) {
        if m <= 0.0 {
            return;
        }
        if self.first == 0.0 {
            self.first = m;
        }
        let d = m - std::mem::replace(&mut self.last[scan], m);
        if !(d > SAME && d <= FAR * m) {
            return;
        }
        if m >= self.end {
            let k = stretch(m, self.first);
            self.end = self.first * libm::pow(STRETCH, (k + 1) as f64) * (1.0 - 1e-9);
            if self.pairs.last().is_none_or(|p| p.0 != k) {
                self.pairs.push((k, vec![]));
            }
        }
        if let Some((_, v)) = self.pairs.last_mut().filter(|p| p.1.len() < PAIRS) {
            v.push(d / m);
        }
    }

    pub(crate) fn done(self) -> Own {
        let quartile = |(k, _): &(i64, Vec<f64>)| {
            let near = self.pairs.iter().filter(|p| (p.0 - k).abs() <= BESIDE);
            let mut near: Vec<f64> = near.flat_map(|p| p.1.iter().copied()).collect();
            let at = near.len() / 4;
            *near.select_nth_unstable_by(at, f64::total_cmp).1
        };
        Own {
            first: self.first,
            keys: self.pairs.iter().map(|p| p.0).collect(),
            share: self.pairs.iter().map(quartile).collect(),
        }
    }
}
