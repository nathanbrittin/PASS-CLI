//! One choice for all the samples where two peaks touch: the depth of a shallow valley changes a little from one injection to the next, so taken alone
//! one sample ends the peak at the valley and the next one takes both peaks. When at least half of the samples end it there, all of them end it there.
//! The opposite never happens: a valley that a sample shows stays its limit. Used by the integration of all files (`manint_auto`) and by `chrom.transitions`.

use crate::peakq_lr::near_idx;

/// One limit of the same peak in one sample: its distance from the apex and whether it is a valley with a neighbour.
pub type Limit = (f64, bool);

fn median(v: impl Iterator<Item = f64>) -> Option<f64> {
    let mut v: Vec<f64> = v.collect();
    crate::sortc::by(&mut v, |a, b| a.total_cmp(b));
    v.get(v.len() / 2).copied()
}

/// The median of the apexes and half the median width, from (apex, width) of each sample: the samples within `2 * half` of the apex hold the same peak.
pub fn centre(peaks: &[(f64, f64)]) -> Option<(f64, f64)> {
    let half = median(peaks.iter().map(|p| p.1))? / 2.0;
    Some((median(peaks.iter().map(|p| p.0))?, half))
}

/// Whether a limit goes past the common valley at `far` from the apex.
pub fn past(l: &Limit, far: f64, reach: f64) -> bool {
    l.0 > far + reach
}

/// The distance of the common valley from the apex: at least two samples end there (within `reach`), at least as many as go past it and at least half of
/// the `all` samples that have a peak at that time, with its top there or a little aside.
pub fn common(limits: &[Limit], reach: f64, all: usize) -> Option<f64> {
    let far = median(limits.iter().filter(|l| l.1).map(|l| l.0))?;
    let here = |l: &&Limit| l.1 && (l.0 - far).abs() <= reach;
    let beyond = limits.iter().filter(|l| past(l, far, reach)).count();
    (limits.iter().filter(here).count() >= beyond.max(all.div_ceil(2)).max(2)).then_some(far)
}

/// The point where a sample ends the peak near the time `goal`: its own lowest point there, or the common place on a shoulder that never goes down.
pub fn dip(rt: &[f64], ys: &[f64], goal: f64, reach: f64) -> usize {
    let off = |i: &usize| (rt[*i] - goal).abs();
    (1..ys.len().saturating_sub(1))
        .filter(|i| off(i) <= reach && ys[*i] <= ys[*i - 1] && ys[*i] <= ys[*i + 1])
        .min_by(|a, b| off(a).total_cmp(&off(b)))
        .unwrap_or(near_idx(rt, goal))
}
