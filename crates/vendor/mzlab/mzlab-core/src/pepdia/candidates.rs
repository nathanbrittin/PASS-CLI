//! The places in time where a precursor may be, and the evidence at each one.

use super::assay::{Assay, Ion};
use super::peaks::Peaks;
use crate::elements::{C13_STEP as ISOTOPE, PROTON};

/// Evidence kept for each candidate. The names are those of `NAMES`.
pub(super) const FEATURES: usize = 21;
pub(super) const NAMES: [&str; FEATURES] = [
    "coelution",     // mean correlation of the leading fragments with the reference one
    "weakest",       // the third best of those correlations
    "others",        // mean correlation of the other fragments
    "spectrum",      // cosine between library and measured intensities
    "survey",        // correlation of the first isotope of the precursor
    "isotope",       // correlation of the second
    "below", // correlation of what lies one isotope below: then the precursor is not the first isotope
    "mass",  // mean error of the fragments, share of the tolerance
    "survey_mass", // error of the precursor, share of the tolerance
    "retention", // distance from the expected time, in spreads
    "height", // log of the summed fragments
    "matched", // share of the fragments that follow the reference one
    "peak",  // how much the reference falls at the edges
    "contrast", // how much better than the next candidate
    "isotope_ratio", // log distance of the ratio of the two isotopes from the expected one
    "series", // y fragments among the ones that follow
    "explained", // without a library: share of the scan at the apex that the fragments are
    "pairs", // mean correlation of the leading fragments with each other
    "lag",   // mean distance of their centres from the common one, turns
    "noise", // log of the apex over the middle of the trace, mean of the leading fragments
    "shares", // linear correlation of library and measured intensities
];

/// Fragments that find the peak.
const LEAD: usize = 6;
/// Candidates measured for each precursor, and the ones kept.
const TRIED: usize = 10;
pub(super) const KEPT: usize = 3;

/// What the run was found to be like (`calibrate`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Scale {
    /// ppm: half width of the extraction, and what is taken from every m/z first.
    pub fragment: (f64, f64),
    pub survey: (f64, f64),
    /// Turns from the apex to where the correlation is taken.
    pub half: usize,
    /// Minutes: half width of the time looked at, and the spread of the times.
    pub window: f64,
    pub spread: f64,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Candidate {
    /// Turn of the window at the apex.
    pub turn: u32,
    pub features: [f32; FEATURES],
}

/// The window a precursor is read in, with the survey scan next to each of its turns.
pub(super) struct Place<'a> {
    pub peaks: &'a Peaks,
    pub rt: &'a [f64],
    pub survey: Option<(&'a Peaks, &'a [u32])>,
}

/// Memory of one thread, used again for each precursor.
#[derive(Default)]
pub(super) struct Work {
    pub traces: Vec<Vec<f32>>,
    pub raw: Vec<f32>,
    pub sum: Vec<f64>,
}

pub(super) fn correlation(a: &[f32], b: &[f32]) -> f64 {
    let n = a.len() as f64;
    let (mut sa, mut sb) = (0.0, 0.0);
    for (x, y) in a.iter().zip(b) {
        sa += f64::from(*x);
        sb += f64::from(*y);
    }
    let (ma, mb) = (sa / n, sb / n);
    let (mut ab, mut aa, mut bb) = (0.0, 0.0, 0.0);
    for (x, y) in a.iter().zip(b) {
        let (p, q) = (f64::from(*x) - ma, f64::from(*y) - mb);
        ab += p * q;
        aa += p * p;
        bb += q * q;
    }
    if aa <= 0.0 || bb <= 0.0 {
        0.0
    } else {
        ab / (aa * bb).sqrt()
    }
}

/// A quarter, a half, a quarter.
pub(super) fn smooth(raw: &[f32], out: &mut Vec<f32>) {
    out.clear();
    let n = raw.len();
    for i in 0..n {
        let a = raw[i.saturating_sub(1)];
        let b = raw[(i + 1).min(n - 1)];
        out.push(0.25 * a + 0.5 * raw[i] + 0.25 * b);
    }
}

/// Linear correlation of the shares of the library with the heights at the apex.
fn shares(ions: &[Ion], traces: &[Vec<f32>], at: usize) -> f64 {
    let own: Vec<f32> = ions.iter().map(|i| i.share).collect();
    let met: Vec<f32> = traces[..ions.len()].iter().map(|t| t[at]).collect();
    correlation(&own, &met)
}

/// Where a precursor stands in the list, and as what it is looked for.
#[derive(Clone, Copy)]
pub(super) struct Asked<'a> {
    pub assay: &'a Assay,
    pub decoy: bool,
    /// Expected time, minutes, when known.
    pub rt: Option<f64>,
}

impl Asked<'_> {
    pub fn mz(&self, ion: &Ion) -> f64 {
        if self.decoy {
            ion.decoy
        } else {
            ion.mz
        }
    }
}

/// The turns looked at.
pub(super) fn span(rt: &[f64], expected: Option<f64>, window: f64) -> (usize, usize) {
    match expected {
        None => (0, rt.len()),
        Some(t) => (
            rt.partition_point(|r| *r < t - window),
            rt.partition_point(|r| *r <= t + window),
        ),
    }
}

/// The second isotope over the first, for a peptide of ordinary composition of this mass.
fn second_over_first(mass: f64) -> f64 {
    5.5e-4 * mass
}

impl Place<'_> {
    pub fn load(&self, a: &Asked, s: &Scale, turns: (usize, usize), w: &mut Work) {
        let n = turns.1 - turns.0;
        w.raw.resize(n, 0.0);
        w.traces.resize_with(a.assay.ions.len(), Vec::new);
        for (ion, trace) in a.assay.ions.iter().zip(&mut w.traces) {
            let mz = a.mz(ion) * (1.0 + s.fragment.1 * 1e-6);
            self.peaks
                .trace(mz, mz * s.fragment.0 * 1e-6, turns, &mut w.raw[..n]);
            smooth(&w.raw[..n], trace);
        }
    }

    /// The best candidates of a precursor, from the best by coelution and spectrum alone.
    pub fn candidates(&self, a: &Asked, s: &Scale, w: &mut Work) -> Vec<Candidate> {
        let half = s.half;
        let (from, to) = span(self.rt, a.rt, s.window);
        // room for the correlation around the first and the last turn
        let turns = (from.saturating_sub(half), (to + half).min(self.rt.len()));
        let n = turns.1 - turns.0;
        if n < 2 * half + 1 {
            return vec![];
        }
        self.load(a, s, turns, w);
        let ions = &a.assay.ions;
        let lead = LEAD.min(ions.len());
        w.sum.clear();
        for t in 0..n {
            let (mut sum, mut met) = (0.0, 0);
            for (ion, trace) in ions[..lead].iter().zip(&w.traces) {
                let y = f64::from(trace[t]);
                met += i32::from(y > 0.0);
                sum += (y * f64::from(ion.share)).sqrt();
            }
            w.sum.push(if met >= 3 { sum } else { 0.0 });
        }
        let inside = (from - turns.0).max(half)..(to - turns.0).min(n - half);
        let sum = &w.sum;
        let top = |t: usize| {
            let near = &sum[t - 2.min(t)..(t + 3).min(n)];
            sum[t] > 0.0 && near.iter().all(|v| *v <= sum[t])
        };
        let mut tops: Vec<usize> = inside.filter(|t| top(*t)).collect();
        crate::sortc::by(&mut tops, |x, y| sum[*y].total_cmp(&sum[*x]).then(x.cmp(y)));
        tops.truncate(TRIED);
        let mut found: Vec<(f64, Candidate)> = tops
            .iter()
            .map(|t| self.evidence(a, s, w, *t, turns.0))
            .collect();
        crate::sortc::slice_by(&mut found, |x, y| {
            y.0.total_cmp(&x.0).then(x.1.turn.cmp(&y.1.turn))
        });
        let scores: Vec<f64> = found.iter().map(|f| f.0).collect();
        for (k, f) in found.iter_mut().enumerate() {
            let other = if k == 0 {
                scores.get(1)
            } else {
                scores.first()
            };
            f.1.features[13] = (scores[k] - other.copied().unwrap_or(0.0)) as f32;
        }
        found.truncate(KEPT);
        found.into_iter().map(|f| f.1).collect()
    }

    /// The fragment the others follow best around `at`, among the leading ones.
    pub fn reference(traces: &[Vec<f32>], lead: usize, at: usize, half: usize) -> usize {
        let r = at - half..at + half + 1;
        let mut sums = [0.0f64; LEAD];
        for i in 0..lead {
            for j in i + 1..lead {
                let c = correlation(&traces[i][r.clone()], &traces[j][r.clone()]).max(0.0);
                sums[i] += c;
                sums[j] += c;
            }
        }
        (1..lead).fold(0, |b, i| if sums[i] > sums[b] { i } else { b })
    }

    pub fn evidence(
        &self,
        a: &Asked,
        s: &Scale,
        w: &Work,
        at: usize,
        first: usize,
    ) -> (f64, Candidate) {
        let (ions, half) = (&a.assay.ions, s.half);
        let lead = LEAD.min(ions.len());
        let r = at - half..at + half + 1;
        let best = Self::reference(&w.traces, lead, at, half);
        let guide = &w.traces[best][r.clone()];
        let follow: Vec<f64> = (w.traces[..ions.len()].iter())
            .map(|t| correlation(guide, &t[r.clone()]).max(0.0))
            .collect();
        let mut f = [0.0f64; FEATURES];
        f[0] = follow[..lead].iter().sum::<f64>() / lead as f64;
        let mut order = follow[..lead].to_vec();
        crate::sortc::by(&mut order, |x, y| y.total_cmp(x));
        f[1] = order[2.min(lead - 1)];
        let rest = &follow[lead..];
        f[2] = rest.iter().sum::<f64>() / rest.len().max(1) as f64;
        let (mut xy, mut xx, mut yy, mut height) = (0.0, 0.0, 0.0, 0.0);
        for (ion, t) in ions.iter().zip(&w.traces) {
            let (x, y) = (f64::from(ion.share), f64::from(t[at]));
            xy += (x * y).sqrt();
            xx += x;
            yy += y;
            height += y;
        }
        f[3] = if xx * yy > 0.0 {
            xy / (xx * yy).sqrt()
        } else {
            0.0
        };
        let turn = first + at;
        self.together(&w.traces[..lead], at, half, &mut f);
        f[20] = shares(ions, &w.traces, at);
        self.survey(a, s, (first + r.start, turn, first + r.end), guide, &mut f);
        let (mut error, mut n) = (0.0, 0);
        for ion in &ions[..] {
            let mz = a.mz(ion) * (1.0 + s.fragment.1 * 1e-6);
            let t = mz * s.fragment.0 * 1e-6;
            if let Some(m) = self.peaks.found(mz, t, turn) {
                error += ((m - mz) / t).abs();
                n += 1;
            }
        }
        f[7] = if n > 0 { error / f64::from(n) } else { 1.0 };
        f[9] =
            a.rt.map_or(0.0, |t| (self.rt[turn] - t).abs() / s.spread.max(1e-3));
        f[10] = libm::log10(1.0 + height);
        let good = |k: &usize| follow[*k] > 0.8;
        let met = (0..ions.len()).filter(good).count();
        f[11] = met as f64 / ions.len() as f64;
        let edge = f64::from(guide[0].max(guide[2 * half]));
        f[12] = 1.0 - (edge / f64::from(guide[half].max(1e-9))).min(1.0);
        let y = (0..ions.len())
            .filter(good)
            .filter(|k| !ions[*k].first)
            .count();
        f[15] = y as f64 / ions.len() as f64;
        let rough = f[0] * lead as f64 + 2.0 * f[2] + 2.0 * f[3] + f[4].max(0.0) - 0.3 * f[9];
        let mut features = [0.0f32; FEATURES];
        for (o, v) in features.iter_mut().zip(f) {
            *o = v as f32;
        }
        let found = Candidate {
            turn: turn as u32,
            features,
        };
        (rough, found)
    }

    /// The leading fragments as one group.
    #[allow(clippy::unused_self)]
    fn together(&self, traces: &[Vec<f32>], at: usize, half: usize, f: &mut [f64; FEATURES]) {
        let r = at - half..at + half + 1;
        let (mut sum, mut n) = (0.0, 0);
        for (i, a) in traces.iter().enumerate() {
            for b in &traces[i + 1..] {
                sum += correlation(&a[r.clone()], &b[r.clone()]).max(0.0);
                n += 1;
            }
        }
        f[17] = sum / f64::from(n.max(1));
        let (mut centres, mut noise) = (vec![], 0.0);
        for t in traces {
            let (mut m, mut all) = (0.0, 0.0);
            for (k, y) in t[r.clone()].iter().enumerate() {
                m += k as f64 * f64::from(*y);
                all += f64::from(*y);
            }
            if all > 0.0 {
                centres.push(m / all);
            }
            let around = &t[at.saturating_sub(4 * half)..(at + 4 * half + 1).min(t.len())];
            let v: Vec<f64> = around.iter().map(|y| f64::from(*y)).collect();
            let middle = mzlab_picchi::signal::median_or(&v, 0.0);
            noise += libm::log10((1.0 + f64::from(t[at])) / (1.0 + middle));
        }
        let common = mzlab_picchi::signal::median_or(&centres, half as f64);
        let far: f64 = centres.iter().map(|c| (c - common).abs()).sum();
        f[18] = far / centres.len().max(1) as f64
            + (traces.len() - centres.len()) as f64 / traces.len() as f64;
        f[19] = noise / traces.len() as f64;
    }

    /// The survey scans around the apex: `turns` are the first one, the apex and the one after the last.
    fn survey(
        &self,
        a: &Asked,
        s: &Scale,
        turns: (usize, usize, usize),
        guide: &[f32],
        f: &mut [f64; FEATURES],
    ) {
        f[8] = 1.0;
        f[14] = 3.0;
        let Some((peaks, near)) = self.survey else {
            return;
        };
        let z = f64::from(a.assay.charge);
        let (lo, hi) = (near[turns.0] as usize, near[turns.2 - 1] as usize + 1);
        let mut raw = vec![0.0f32; hi - lo];
        let mut line = |k: f64, out: &mut Vec<f32>| {
            let mz = (a.assay.mz + k * ISOTOPE / z) * (1.0 + s.survey.1 * 1e-6);
            peaks.trace(mz, mz * s.survey.0 * 1e-6, (lo, hi), &mut raw);
            let at = |t: usize| raw[near[t] as usize - lo];
            smooth(&(turns.0..turns.2).map(at).collect::<Vec<_>>(), out);
        };
        let (mut one, mut two, mut below) = (vec![], vec![], vec![]);
        line(0.0, &mut one);
        line(1.0, &mut two);
        line(-1.0, &mut below);
        f[4] = correlation(guide, &one);
        f[5] = correlation(guide, &two);
        f[6] = correlation(guide, &below).max(0.0);
        let top = turns.1 - turns.0;
        // a peak below that is small beside the first isotope says nothing
        if below[top] < 0.5 * one[top] {
            f[6] *= f64::from(below[top] / (0.5 * one[top]));
        }
        let mz = a.assay.mz * (1.0 + s.survey.1 * 1e-6);
        let t = mz * s.survey.0 * 1e-6;
        if let Some(m) = peaks.found(mz, t, near[turns.1] as usize) {
            f[8] = ((m - mz) / t).abs();
        }
        if one[top] > 0.0 && two[top] > 0.0 {
            let expected = second_over_first((a.assay.mz - PROTON) * z);
            let ratio = f64::from(two[top]) / f64::from(one[top]);
            f[14] = libm::log2(ratio / expected).abs().min(3.0);
        }
    }
}
