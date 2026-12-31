//! The peak of a peptide: where most of its transitions have their top together, those of the labelled standard first. Each transition brings the
//! logarithm of its signal over noise, up to a limit, so one very tall foreign peak cannot win over several transitions that agree.

use super::chance::Chance;
use super::median;
use crate::peakq_lrauto::{level_and_noise, lr_auto_integrate, LrAutoParams, LrAutoPeak};
use crate::srm::Trace;

/// Signal over noise above this adds nothing more to the choice.
const ENOUGH: f64 = 1000.0;
/// The peptide ends where its leading transition is down to this part of its height: a tall peak has a long tail, and every minute of it lets
/// a neighbour into the weaker transitions.
const EDGE: f64 = 0.01;
/// What a transition of the analyte counts beside one of its standard, which is there in every run.
const ANALYTE: f64 = 0.5;

/// The times a peptide is integrated between, for all its transitions.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Peak {
    pub lo: f64,
    pub hi: f64,
    /// The top of the tallest transition, by signal over noise.
    pub rt: f64,
    /// Width at half height of that transition, min.
    pub width: f64,
    /// Channel and ion of that transition.
    pub leader: (usize, usize),
    pub score: f64,
    /// The best peak elsewhere in the window: its time and score.
    pub second: Option<(f64, f64)>,
}

/// One trace with its own peaks, background and noise.
pub(super) struct Read<'a> {
    pub channel: usize,
    pub ion: usize,
    pub trace: &'a Trace,
    pub peaks: Vec<LrAutoPeak>,
    pub level: Vec<f64>,
    pub noise: f64,
    pub chance: Chance,
    /// Time between two points.
    pub step: f64,
}

impl<'a> Read<'a> {
    /// `None` for a trace with no two points in order.
    pub fn of(channel: usize, ion: usize, trace: &'a Trace, min_sn: f64) -> Option<Read<'a>> {
        let (t, y) = (&trace.t, &trace.y);
        let step = median(t.windows(2).map(|w| w[1] - w[0]).collect())?;
        if t.len() != y.len() || step.is_nan() || step <= 0.0 {
            return None;
        }
        let o = LrAutoParams {
            snr: min_sn,
            ..LrAutoParams::default()
        };
        let peaks = lr_auto_integrate(t, y, f64::NEG_INFINITY, f64::INFINITY, o).peaks;
        let (above, noise) = level_and_noise(y);
        Some(Read {
            channel,
            ion,
            trace,
            peaks,
            level: y.iter().zip(above).map(|(y, a)| y - a).collect(),
            noise,
            chance: Chance::of(trace, noise),
            step,
        })
    }

    pub fn top(&self, p: &LrAutoPeak) -> f64 {
        self.trace.t[p.apex]
    }

    /// The best peak with its top within `tol` of `rt`.
    pub fn near(&self, rt: f64, tol: f64) -> Option<&LrAutoPeak> {
        (self.peaks.iter())
            .filter(|p| (self.top(p) - rt).abs() <= tol)
            .max_by(|a, b| a.sn.total_cmp(&b.sn))
    }
}

/// The width at half height a Gaussian of this area and height has.
fn width(p: &LrAutoPeak) -> f64 {
    0.94 * p.area / p.height
}

/// How far the tops of two transitions of one peptide may be: half the width at half height, and never under two points.
pub(super) fn reach(width: f64, step: f64) -> f64 {
    (width / 2.0).max(2.0 * step)
}

struct Candidate {
    rt: f64,
    score: f64,
    lo: f64,
    hi: f64,
    width: f64,
    leader: (usize, usize),
    sn: f64,
}

/// What the transitions say of a peak at the top of `seed`.
fn candidate(reads: &[Read], seed: (&Read, &LrAutoPeak), standard: Option<usize>) -> Candidate {
    let (rt, tol) = (seed.0.top(seed.1), reach(width(seed.1), seed.0.step));
    let first = |r: &Read| standard.is_none_or(|s| r.channel == s);
    let mut score = 0.0;
    let mut lead = (first(seed.0), seed.0, seed.1);
    for r in reads {
        let Some(p) = r.near(rt, tol) else {
            continue;
        };
        let weight = if first(r) { 1.0 } else { ANALYTE };
        score += weight * libm::log10(p.sn.clamp(1.0, ENOUGH));
        if (first(r), p.sn) > (lead.0, lead.2.sn) {
            lead = (first(r), r, p);
        }
    }
    let (_, r, p) = lead;
    let over = |i: &usize| r.trace.y[*i] - r.level[*i] > EDGE * p.height;
    let lo = (p.lo..p.apex)
        .find(over)
        .map_or(p.lo, |i| i.saturating_sub(1).max(p.lo));
    let hi = (p.apex + 1..=p.hi)
        .rev()
        .find(over)
        .map_or(p.hi, |i| (i + 1).min(p.hi));
    Candidate {
        rt: r.top(p),
        score,
        lo: r.trace.t[lo],
        hi: r.trace.t[hi],
        width: width(p),
        leader: (r.channel, r.ion),
        sn: p.sn,
    }
}

pub(super) fn pick(reads: &[Read], standard: Option<usize>, window: (f64, f64)) -> Option<Peak> {
    let inside = |rt: f64| rt >= window.0 && rt <= window.1;
    let mut all: Vec<Candidate> = (reads.iter())
        .flat_map(|r| r.peaks.iter().map(move |p| (r, p)))
        .filter(|(r, p)| inside(r.top(p)))
        .map(|seed| candidate(reads, seed, standard))
        .collect();
    crate::sortc::slice_by(&mut all, |a, b| {
        (b.score.total_cmp(&a.score))
            .then(b.sn.total_cmp(&a.sn))
            .then(a.rt.total_cmp(&b.rt))
    });
    let best = all.first()?;
    let second = (all.iter())
        .find(|c| c.rt < best.lo || c.rt > best.hi)
        .map(|c| (c.rt, c.score));
    Some(Peak {
        lo: best.lo,
        hi: best.hi,
        rt: best.rt,
        width: best.width,
        leader: best.leader,
        score: best.score,
        second,
    })
}
