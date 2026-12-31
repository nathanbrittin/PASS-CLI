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
//!
//! [`Scorer::score`] walks the two peak lists of one pair. Whole blocks are
//! scored by `Scorer::score_rows`, which indexes the peaks of one block and
//! visits only those that lie together; it gives the same bits.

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

/// Takes the candidates in the order the metric assigns them, each peak once:
/// entropy direct matches first and then by position, the others the largest
/// contribution first.
fn assign(
    kind: MetricKind,
    candidates: &mut [Candidate],
    scratch: &mut Scratch,
    (len_a, len_b): (usize, usize),
    mut take: impl FnMut(&Candidate),
) {
    if candidates.len() < 2 {
        candidates.iter().for_each(take);
        return;
    }
    if kind == MetricKind::Entropy {
        candidates.sort_unstable_by_key(|c| (c.shifted, c.a, c.b));
    } else {
        candidates.sort_unstable_by(|x, y| {
            y.value
                .total_cmp(&x.value)
                .then_with(|| (x.shifted, x.a, x.b).cmp(&(y.shifted, y.a, y.b)))
        });
    }
    scratch.reset_used(len_a, len_b);
    for c in candidates.iter() {
        if scratch.claim(c.a as usize, c.b as usize) {
            take(c);
        }
    }
}

/// One peak of an indexed block.
#[derive(Debug, Clone, Copy, Default)]
struct Entry {
    mz: f32,
    spectrum: u32,
    peak: u32,
    weight: f32,
    /// `x log2 x` of the weight, for the entropy metrics.
    term: f64,
}

/// The peaks of a block in bins of a key, their m/z or their neutral loss.
/// Within a bin the peaks of one spectrum are in ascending order.
struct Bins {
    low: f32,
    high: f32,
    per_unit: f32,
    /// The entries of bin `i` are `start[i]..start[i + 1]`.
    start: Vec<u32>,
    entries: Vec<Entry>,
}

impl Bins {
    fn new(block: &Weighted, width: f32, term: fn(f32) -> f64, key: impl Fn(f32, f32) -> Option<f32>) -> Self {
        let each = |found: &mut dyn FnMut(f32, Entry)| {
            for j in 0..block.len() {
                let (mz, weight) = block.peaks(j);
                for (k, (&mz, &weight)) in mz.iter().zip(weight).enumerate() {
                    if let Some(key) = key(block.precursor_mz[j], mz) {
                        let entry = Entry {
                            mz,
                            spectrum: j as u32,
                            peak: k as u32,
                            weight,
                            term: 0.0,
                        };
                        found(key, entry);
                    }
                }
            }
        };
        let (mut low, mut high, mut count) = (f32::INFINITY, f32::NEG_INFINITY, 0usize);
        each(&mut |key, _| {
            low = low.min(key);
            high = high.max(key);
            count += 1;
        });
        // No more bins than a few per peak, however narrow the tolerance.
        let bins = (((high - low) / width) as usize).saturating_add(1).min(4 * count + 1);
        let mut index = Bins {
            low,
            high,
            per_unit: if high > low { bins as f32 / (high - low) } else { 0.0 },
            start: vec![0; bins + 1],
            entries: vec![Entry::default(); count],
        };
        each(&mut |key, _| {
            let bin = index.bin(key);
            index.start[bin + 1] += 1;
        });
        for bin in 1..=bins {
            index.start[bin] += index.start[bin - 1];
        }
        let mut next = index.start.clone();
        each(&mut |key, entry| {
            let slot = &mut next[index.bin(key)];
            index.entries[*slot as usize] = Entry {
                term: term(entry.weight),
                ..entry
            };
            *slot += 1;
        });
        index
    }

    /// Never decreases as `key` rises, so a range of keys is a range of bins.
    #[inline]
    fn bin(&self, key: f32) -> usize {
        (((key - self.low) * self.per_unit) as usize).min(self.start.len() - 2)
    }

    /// Every peak with a key in `from..=to`, and some just outside.
    #[inline]
    fn near(&self, from: f32, to: f32) -> &[Entry] {
        if self.entries.is_empty() || to < self.low || from > self.high {
            return &[];
        }
        &self.entries[self.start[self.bin(from)] as usize..self.start[self.bin(to) + 1] as usize]
    }
}

/// What one spectrum of the indexed block has gathered against the query.
#[derive(Debug, Clone, Copy)]
struct Partner {
    sum: f64,
    matched: u32,
    /// One-to-one matching: the first of its peaks still free, and the query
    /// peak (plus one) that last took one.
    next: u32,
    taken: u32,
    /// Query precursor minus its own, or NaN when no shifted matching applies.
    shift: f32,
    /// Its newest candidate, or `NONE`.
    head: u32,
}

const NONE: u32 = u32::MAX;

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
fn xlog2x(x: f64) -> f64 {
    if x > 0.0 {
        x * x.log2()
    } else {
        0.0
    }
}

#[inline]
fn entropy_term(a: f32, b: f32) -> f64 {
    entropy_term_from(a, b, xlog2x(f64::from(a)), xlog2x(f64::from(b)))
}

/// [`entropy_term`] with `x log2 x` of each weight already at hand.
#[inline]
fn entropy_term_from(a: f32, b: f32, of_a: f64, of_b: f64) -> f64 {
    0.5 * (xlog2x(f64::from(a) + f64::from(b)) - of_a - of_b)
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
                let mut candidates = std::mem::take(&mut scratch.candidates);
                candidates.clear();
                let mut offer = |i: usize, j: usize, shifted: bool| {
                    candidates.push(Candidate {
                        value: contribution(a.weight[i], b.weight[j]),
                        a: i as u32,
                        b: j as u32,
                        shifted,
                    });
                };
                if self.metric.kind == MetricKind::Entropy {
                    for_each_direct(a.mz, b.mz, tolerance, |i, j| offer(i, j, false));
                } else {
                    for_each_candidate(a.mz, b.mz, 0.0, tolerance, |i, j| offer(i, j, false));
                }
                for_each_candidate(a.mz, b.mz, d, tolerance, |i, j| offer(i, j, true));
                let lengths = (a.mz.len(), b.mz.len());
                assign(self.metric.kind, &mut candidates, scratch, lengths, |c| {
                    take(c.a as usize, c.b as usize, c.value, c.shifted);
                });
                scratch.candidates = candidates;
            }
        }
        Score {
            value: (sum as f32).clamp(0.0, 1.0),
            matched,
        }
    }

    /// Scores every spectrum of `a` against the spectra `first(i)..` of `b`,
    /// calling `row(i, scores)` in the order of `a` with `scores[j]` for each of
    /// them; entries below `first(i)` mean nothing. The values are those of
    /// [`Scorer::score`].
    pub(crate) fn score_rows(
        &self,
        a: &Weighted,
        b: &Weighted,
        first: impl Fn(usize) -> usize,
        row: impl FnMut(usize, &[Score]),
    ) {
        fn none(_: f32) -> f64 {
            0.0
        }
        match self.metric.kind {
            MetricKind::Cosine | MetricKind::WeightedCosine => {
                self.rows(a, b, first, none, |x, y, _, _| product(x, y), row);
            }
            MetricKind::Entropy => {
                let term = |w: f32| xlog2x(f64::from(w));
                self.rows(a, b, first, term, entropy_term_from, row);
            }
            MetricKind::BrayCurtis => self.rows(a, b, first, none, |x, y, _, _| minimum(x, y), row),
        }
    }

    fn rows(
        &self,
        a: &Weighted,
        b: &Weighted,
        first: impl Fn(usize) -> usize,
        // What `contribution` takes besides each weight, computed once per peak.
        term: fn(f32) -> f64,
        contribution: impl Fn(f32, f32, f64, f64) -> f64,
        mut row: impl FnMut(usize, &[Score]),
    ) {
        /// Rounding of `precursor - m/z` in single precision, and more.
        const SLACK: f32 = 2e-3;
        let (tolerance, kind) = (self.tolerance, self.metric.kind);
        // Half the tolerance: few peaks outside it are looked at.
        let width = (tolerance.at(500.0) / 2.0).max(1e-3);
        let peaks = Bins::new(b, width, term, |_, mz| Some(mz));
        let losses = self.metric.modified.then(|| {
            Bins::new(b, width, term, |precursor, mz| {
                (precursor > 0.0).then_some(precursor - mz)
            })
        });

        let fresh = Partner {
            sum: 0.0,
            matched: 0,
            next: 0,
            taken: 0,
            shift: f32::NAN,
            head: NONE,
        };
        let mut partners = vec![fresh; b.len()];
        let mut scores = vec![Score::default(); b.len()];
        // Candidates of all partners, each linked to the one before it of the same partner.
        let mut found: Vec<(Candidate, u32)> = Vec::new();
        let mut candidates: Vec<Candidate> = Vec::new();
        let mut scratch = Scratch::default();
        let mut terms = Vec::new();

        for i in 0..a.len() {
            let from = first(i).min(b.len());
            let query = Spectrum::of(a, i);
            terms.clear();
            terms.extend(query.weight.iter().map(|&w| term(w)));
            for (partner, &precursor) in partners[from..].iter_mut().zip(&b.precursor_mz[from..]) {
                *partner = Partner {
                    shift: self.shift(query.precursor, precursor).unwrap_or(f32::NAN),
                    ..fresh
                };
            }
            found.clear();
            // The query has the higher precursor: it is the second of the pair.
            let mut offer = |partner: &mut Partner, p: usize, entry: &Entry, shifted: bool| {
                let swapped = partner.shift > 0.0;
                let (x, y, of_x, of_y) = (query.weight[p], entry.weight, terms[p], entry.term);
                let (p, q) = (p as u32, entry.peak);
                let (a, b, value) = if swapped {
                    (q, p, contribution(y, x, of_y, of_x))
                } else {
                    (p, q, contribution(x, y, of_x, of_y))
                };
                found.push((Candidate { value, a, b, shifted }, partner.head));
                partner.head = (found.len() - 1) as u32;
            };

            for (p, &x) in query.mz.iter().enumerate() {
                let reach = tolerance.at(x + 2.0 * tolerance.at(x)) + SLACK;
                for entry in peaks.near(x - reach, x + reach) {
                    let j = entry.spectrum as usize;
                    if j < from || !within(x, entry.mz, tolerance) {
                        continue;
                    }
                    let partner = &mut partners[j];
                    let shifted = !partner.shift.is_nan();
                    // One-to-one, lowest first: every plain pair, and the direct
                    // matches of modified entropy.
                    if !shifted || kind == MetricKind::Entropy {
                        let claimed = p as u32 + 1;
                        if partner.taken == claimed || entry.peak < partner.next {
                            continue;
                        }
                        partner.taken = claimed;
                        partner.next = entry.peak + 1;
                    }
                    if shifted {
                        offer(partner, p, entry, false);
                    } else {
                        partner.sum += contribution(query.weight[p], entry.weight, terms[p], entry.term);
                        partner.matched += 1;
                    }
                }
                let Some(losses) = losses.as_ref().filter(|_| query.precursor > 0.0) else {
                    continue;
                };
                let loss = query.precursor - x;
                let reach = tolerance.at(x.max(peaks.high)) + SLACK;
                for entry in losses.near(loss - reach, loss + reach) {
                    let j = entry.spectrum as usize;
                    if j < from {
                        continue;
                    }
                    let partner = &mut partners[j];
                    // False for the NaN of a pair without a shift.
                    if ((x - entry.mz) - partner.shift).abs() <= tolerance.at(x.max(entry.mz)) {
                        offer(partner, p, entry, true);
                    }
                }
            }

            for j in from..b.len() {
                let partner = &mut partners[j];
                // Ions of opposite known polarity are never comparable.
                if i16::from(query.polarity) * i16::from(b.polarity[j]) < 0 {
                    scores[j] = Score::default();
                    continue;
                }
                if partner.head != NONE {
                    candidates.clear();
                    let mut at = partner.head;
                    while at != NONE {
                        let (candidate, before) = found[at as usize];
                        candidates.push(candidate);
                        at = before;
                    }
                    let other = b.peaks(j).0.len();
                    let lengths = if partner.shift > 0.0 {
                        (other, query.mz.len())
                    } else {
                        (query.mz.len(), other)
                    };
                    assign(kind, &mut candidates, &mut scratch, lengths, |c| {
                        partner.sum += c.value;
                        partner.matched += 1;
                    });
                }
                scores[j] = Score {
                    value: (partner.sum as f32).clamp(0.0, 1.0),
                    matched: partner.matched,
                };
            }
            row(i, &scores);
        }
    }
}
