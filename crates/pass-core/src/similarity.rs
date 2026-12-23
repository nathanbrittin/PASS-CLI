//! Tolerance-matched spectral similarity.
//!
//! Every metric is `sum over matched peak pairs of contribution(wa, wb)` with
//! one-to-one matching; `weigh` precomputes `w` per peak:
//!
//! | metric          | weight                                   | contribution                        |
//! |-----------------|------------------------------------------|-------------------------------------|
//! | cosine          | I^p mz^m, L2-normalised                  | wa wb                               |
//! | weighted-cosine | mz^2 sqrt(I), L2-normalised              | wa wb                               |
//! | entropy         | p = I/sum; if S<3, p^(0.25+0.25S), renorm| ((a+b)log2(a+b) - a log2 a - b log2 b)/2 |
//! | bray-curtis     | I/sum                                    | min(wa, wb)                         |
//!
//! Plain metrics match `|mz_a - mz_b| <= tol`. Modified metrics also match
//! `|mz_a - mz_b - d| <= tol` with `d = precursor_a - precursor_b` (ignored if
//! either precursor is unknown or |d| <= tol). Modified cosine / weighted /
//! bray-curtis assign greedily by contribution over the union of candidates
//! (matchms `ModifiedCosine`); modified entropy assigns direct matches first,
//! then shifted ones (flash hybrid search).
//!
//! Identical non-empty spectra score 1; any empty spectrum, and any pair of
//! spectra of opposite known polarity, scores 0.

use crate::{LevelParams, Metric, MetricKind, SpectrumSet, Tolerance};

/// Whether two m/z values match: the tolerance is taken at the larger one, so
/// the test does not depend on argument order.
#[inline]
pub(crate) fn within(a: f32, b: f32, tolerance: Tolerance) -> bool {
    (a - b).abs() <= tolerance.at(a.max(b))
}

/// A block of spectra with the per-peak weights one metric needs.
#[derive(Debug, Clone, Default)]
pub struct Weighted {
    pub offsets: Vec<u32>,
    pub mz: Vec<f32>,
    pub weight: Vec<f32>,
    pub precursor_mz: Vec<f32>,
    /// 1 positive, -1 negative, 0 unknown.
    pub polarity: Vec<i8>,
}

impl Weighted {
    pub fn len(&self) -> usize {
        self.precursor_mz.len()
    }

    pub fn is_empty(&self) -> bool {
        self.precursor_mz.is_empty()
    }

    #[inline]
    pub fn peaks(&self, i: usize) -> (&[f32], &[f32]) {
        let r = self.offsets[i] as usize..self.offsets[i + 1] as usize;
        (&self.mz[r.clone()], &self.weight[r])
    }
}

pub fn weigh(set: &SpectrumSet, metric: Metric, level: &LevelParams) -> Weighted {
    let mut weight = Vec::with_capacity(set.mz.len());
    let mut values: Vec<f64> = Vec::new();
    for i in 0..set.len() {
        let (mz, intensity) = set.peaks(i);
        // Scaling by the largest intensity and m/z keeps the powers finite;
        // the normalisation below removes the scale again.
        let base = f64::from(intensity.iter().copied().fold(0.0, f32::max));
        let top = f64::from(mz.last().copied().unwrap_or(1.0));
        let peaks = mz
            .iter()
            .zip(intensity)
            .map(|(&m, &h)| (f64::from(m) / top, f64::from(h) / base));
        values.clear();
        let norm = match metric.kind {
            MetricKind::Cosine => {
                let (p, m) = (f64::from(level.intensity_power), f64::from(level.mz_power));
                values.extend(peaks.map(|(mz, h)| h.powf(p) * mz.powf(m)));
                l2_norm(&values)
            }
            MetricKind::WeightedCosine => {
                values.extend(peaks.map(|(mz, h)| mz * mz * h.sqrt()));
                l2_norm(&values)
            }
            MetricKind::Entropy => {
                values.extend(peaks.map(|(_, h)| h));
                let sum: f64 = values.iter().sum();
                let entropy: f64 = -values
                    .iter()
                    .map(|&v| v / sum)
                    .filter(|&p| p > 0.0)
                    .map(|p| p * p.ln())
                    .sum::<f64>();
                if entropy < 3.0 {
                    let exponent = 0.25 + 0.25 * entropy;
                    values.iter_mut().for_each(|v| *v = (*v / sum).powf(exponent));
                }
                values.iter().sum()
            }
            MetricKind::BrayCurtis => {
                values.extend(peaks.map(|(_, h)| h));
                values.iter().sum()
            }
        };
        weight.extend(values.iter().map(|&v| (v / norm) as f32));
    }
    Weighted {
        offsets: set.offsets.clone(),
        mz: set.mz.clone(),
        weight,
        precursor_mz: set.meta.iter().map(|m| m.precursor_mz).collect(),
        polarity: set.meta.iter().map(|m| m.polarity).collect(),
    }
}

fn l2_norm(values: &[f64]) -> f64 {
    values.iter().map(|v| v * v).sum::<f64>().sqrt()
}

#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Score {
    /// In [0, 1].
    pub value: f32,
    pub matched: u32,
}

/// One matched pair; `a` / `b` index peaks within their own spectrum.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PeakMatch {
    pub a: u32,
    pub b: u32,
    pub shifted: bool,
}

#[derive(Debug, Clone, Copy)]
struct Candidate {
    value: f64,
    a: u32,
    b: u32,
    shifted: bool,
}

/// Reusable per-thread buffers so scoring a pair does not allocate.
#[derive(Debug, Default)]
pub struct Scratch {
    used_a: Vec<bool>,
    used_b: Vec<bool>,
    candidates: Vec<Candidate>,
}

impl Scratch {
    fn reset_used(&mut self, a: usize, b: usize) {
        self.used_a.clear();
        self.used_a.resize(a, false);
        self.used_b.clear();
        self.used_b.resize(b, false);
    }

    /// Claim both peaks, unless either already belongs to a match.
    fn claim(&mut self, a: usize, b: usize) -> bool {
        let free = !self.used_a[a] && !self.used_b[b];
        if free {
            self.used_a[a] = true;
            self.used_b[b] = true;
        }
        free
    }
}

#[derive(Clone, Copy)]
struct Spectrum<'a> {
    mz: &'a [f32],
    weight: &'a [f32],
    precursor: f32,
    polarity: i8,
}

impl<'a> Spectrum<'a> {
    fn of(block: &'a Weighted, i: usize) -> Self {
        let (mz, weight) = block.peaks(i);
        Self {
            mz,
            weight,
            precursor: block.precursor_mz[i],
            polarity: block.polarity[i],
        }
    }
}

/// Linear merge of two m/z-ascending lists; every peak is used at most once.
#[inline]
fn for_each_direct(a: &[f32], b: &[f32], tolerance: Tolerance, mut found: impl FnMut(usize, usize)) {
    let (mut i, mut j) = (0, 0);
    while i < a.len() && j < b.len() {
        let (x, y) = (a[i], b[j]);
        if within(x, y, tolerance) {
            found(i, j);
            i += 1;
            j += 1;
        } else {
            // Which side advances is close to random, so compute it without a
            // branch: this loop dominates the run time of large analyses.
            let a_is_lower = x < y;
            i += usize::from(a_is_lower);
            j += usize::from(!a_is_lower);
        }
    }
}

/// Every pair with `|a - b - offset| <= tol`, in ascending `(i, j)` order.
fn for_each_candidate(a: &[f32], b: &[f32], offset: f32, tolerance: Tolerance, mut found: impl FnMut(usize, usize)) {
    let mut start = 0;
    for (i, &x) in a.iter().enumerate() {
        let target = x - offset;
        let close = |y: f32| ((x - y) - offset).abs() <= tolerance.at(x.max(y));
        while start < b.len() && b[start] < target && !close(b[start]) {
            start += 1;
        }
        for (j, &y) in b.iter().enumerate().skip(start) {
            if close(y) {
                found(i, j);
            } else if y > target {
                break;
            }
        }
    }
}

#[inline]
fn product(a: f32, b: f32) -> f64 {
    f64::from(a) * f64::from(b)
}

#[inline]
fn entropy_term(a: f32, b: f32) -> f64 {
    fn xlog2x(x: f64) -> f64 {
        if x > 0.0 {
            x * x.log2()
        } else {
            0.0
        }
    }
    let (a, b) = (f64::from(a), f64::from(b));
    0.5 * (xlog2x(a + b) - xlog2x(a) - xlog2x(b))
}

#[inline]
fn minimum(a: f32, b: f32) -> f64 {
    f64::from(a.min(b))
}

#[derive(Debug, Clone, Copy)]
pub struct Scorer {
    pub metric: Metric,
    pub tolerance: Tolerance,
}

impl Scorer {
    /// Spectrum `i` of `a` against spectrum `j` of `b`. Symmetric.
    pub fn score(&self, a: &Weighted, i: usize, b: &Weighted, j: usize, scratch: &mut Scratch) -> Score {
        self.dispatch(Spectrum::of(a, i), Spectrum::of(b, j), scratch, |_| {})
    }

    /// As [`Scorer::score`], also returning which peaks matched.
    pub fn matches(
        &self,
        a: &Weighted,
        i: usize,
        b: &Weighted,
        j: usize,
        scratch: &mut Scratch,
    ) -> (Score, Vec<PeakMatch>) {
        let mut found = Vec::new();
        let score = self.dispatch(Spectrum::of(a, i), Spectrum::of(b, j), scratch, |m| found.push(m));
        found.sort_unstable_by_key(|m| m.a);
        (score, found)
    }

    fn dispatch(&self, a: Spectrum, b: Spectrum, scratch: &mut Scratch, emit: impl FnMut(PeakMatch)) -> Score {
        // Ions of opposite known polarity are never comparable.
        if i16::from(a.polarity) * i16::from(b.polarity) < 0 {
            return Score::default();
        }
        match self.metric.kind {
            MetricKind::Cosine | MetricKind::WeightedCosine => self.pair(a, b, scratch, product, emit),
            MetricKind::Entropy => self.pair(a, b, scratch, entropy_term, emit),
            MetricKind::BrayCurtis => self.pair(a, b, scratch, minimum, emit),
        }
    }

    /// Precursor difference to also match at, if it is meaningful.
    fn shift(&self, a: f32, b: f32) -> Option<f32> {
        if !self.metric.modified || !(a > 0.0 && b > 0.0) {
            return None;
        }
        let d = a - b;
        (d.abs() > self.tolerance.at(a.max(b))).then_some(d)
    }

    #[inline]
    fn pair(
        &self,
        a: Spectrum,
        b: Spectrum,
        scratch: &mut Scratch,
        contribution: impl Fn(f32, f32) -> f64,
        mut emit: impl FnMut(PeakMatch),
    ) -> Score {
        let tolerance = self.tolerance;
        let mut sum = 0.0f64;
        let mut matched = 0;
        match self.shift(a.precursor, b.precursor) {
            None => for_each_direct(a.mz, b.mz, tolerance, |i, j| {
                sum += contribution(a.weight[i], b.weight[j]);
                matched += 1;
                emit(PeakMatch {
                    a: i as u32,
                    b: j as u32,
                    shifted: false,
                });
            }),
            Some(d) => {
                // Always work with the lower precursor first, so that ties and
                // summation order cannot depend on the argument order.
                let swapped = d > 0.0;
                let (a, b, d) = if swapped { (b, a, -d) } else { (a, b, d) };
                let mut take = |i: usize, j: usize, value: f64, shifted: bool| {
                    sum += value;
                    matched += 1;
                    let (i, j) = (i as u32, j as u32);
                    let (first, second) = if swapped { (j, i) } else { (i, j) };
                    emit(PeakMatch {
                        a: first,
                        b: second,
                        shifted,
                    });
                };
                scratch.reset_used(a.mz.len(), b.mz.len());
                if self.metric.kind == MetricKind::Entropy {
                    for_each_direct(a.mz, b.mz, tolerance, |i, j| {
                        scratch.claim(i, j);
                        take(i, j, contribution(a.weight[i], b.weight[j]), false);
                    });
                    for_each_candidate(a.mz, b.mz, d, tolerance, |i, j| {
                        if scratch.claim(i, j) {
                            take(i, j, contribution(a.weight[i], b.weight[j]), true);
                        }
                    });
                } else {
                    let mut candidates = std::mem::take(&mut scratch.candidates);
                    candidates.clear();
                    for (offset, shifted) in [(0.0, false), (d, true)] {
                        for_each_candidate(a.mz, b.mz, offset, tolerance, |i, j| {
                            let value = contribution(a.weight[i], b.weight[j]);
                            candidates.push(Candidate {
                                value,
                                a: i as u32,
                                b: j as u32,
                                shifted,
                            });
                        });
                    }
                    candidates.sort_unstable_by(|x, y| {
                        y.value
                            .total_cmp(&x.value)
                            .then_with(|| (x.shifted, x.a, x.b).cmp(&(y.shifted, y.a, y.b)))
                    });
                    for c in &candidates {
                        let (i, j) = (c.a as usize, c.b as usize);
                        if scratch.claim(i, j) {
                            take(i, j, c.value, c.shifted);
                        }
                    }
                    scratch.candidates = candidates;
                }
            }
        }
        Score {
            value: (sum as f32).clamp(0.0, 1.0),
            matched,
        }
    }
}
