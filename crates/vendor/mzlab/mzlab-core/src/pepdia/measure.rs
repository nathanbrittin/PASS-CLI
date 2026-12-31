//! The area of a precursor between the limits of its peak, fragment by fragment. What a fragment has above the shape the others share is another
//! peptide: it is cut away, and said.

use super::candidates::{correlation, Asked, Place, Scale, Work};

/// The peak ends where the shared shape is down to this share of its height, or rises again.
const FOOT: f64 = 0.05;
const RISE: f64 = 1.3;
/// A fragment keeps up to this many times the shared shape.
const ROOM: f64 = 1.5;
/// A fragment that follows the reference this well makes the shared shape.
const GOOD: f64 = 0.8;

#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Area {
    /// Intensity x s, without what is not of the peak.
    pub area: f64,
    /// What was cut away, as a share of the area before.
    pub cut: f64,
    /// How well it follows the reference fragment.
    pub follows: f64,
}

#[derive(Debug, Clone, PartialEq, Default)]
pub struct Measured {
    /// Minutes: where the peak starts, its apex and its end.
    pub rt: (f64, f64, f64),
    /// Full width at half height, minutes.
    pub width: f64,
    /// By fragment, in the order of the assay.
    pub ions: Vec<Area>,
    /// The first isotope of the precursor in the survey scans; 0 without them.
    pub survey: f64,
}

/// Where the shape falls to `share` of its top on one side, between two turns.
fn crossing(shape: &[f64], rt: &[f64], top: usize, share: f64, step: isize) -> f64 {
    let mut i = top;
    loop {
        let Some(j) = i.checked_add_signed(step).filter(|j| *j < shape.len()) else {
            return rt[i];
        };
        if shape[j] < share {
            let t = (shape[i] - share) / (shape[i] - shape[j]).max(1e-12);
            return rt[i] + t * (rt[j] - rt[i]);
        }
        i = j;
    }
}

fn foot(shape: &[f64], top: usize, step: isize) -> usize {
    let (mut i, mut low, mut at) = (top, shape[top], top);
    while let Some(j) = i.checked_add_signed(step).filter(|j| *j < shape.len()) {
        if shape[j] < low {
            (low, at) = (shape[j], j);
        }
        if shape[j] <= FOOT {
            return j;
        }
        if shape[j] > RISE * low.max(FOOT) && low < 0.5 {
            return at;
        }
        i = j;
    }
    at
}

impl Place<'_> {
    pub fn measure(&self, a: &Asked, s: &Scale, turn: usize, w: &mut Work) -> Measured {
        let reach = 4 * s.half;
        let turns = (
            turn.saturating_sub(reach),
            (turn + reach + 1).min(self.rt.len()),
        );
        self.load(a, s, turns, w);
        let (at, n) = (turn - turns.0, turns.1 - turns.0);
        let k = a.assay.ions.len();
        let half = s.half.min(at).min(n - 1 - at);
        let around = at - half..at + half + 1;
        let guide = Self::reference(&w.traces, k.min(6), at, half);
        let follows: Vec<f64> = (w.traces[..k].iter())
            .map(|t| correlation(&w.traces[guide][around.clone()], &t[around.clone()]))
            .collect();
        // the shape: the middle of the fragments that follow the reference, each with height 1
        let good: Vec<usize> = (0..k)
            .filter(|i| (follows[*i] >= GOOD || *i == guide) && w.traces[*i][at] > 0.0)
            .collect();
        let shape: Vec<f64> = (0..n)
            .map(|t| {
                let v: Vec<f64> = (good.iter())
                    .map(|i| f64::from(w.traces[*i][t]) / f64::from(w.traces[*i][at]))
                    .collect();
                mzlab_picchi::signal::median_or(&v, 0.0)
            })
            .collect();
        let rt = &self.rt[turns.0..turns.1];
        let (from, to) = (foot(&shape, at, -1), foot(&shape, at, 1));
        let area = |y: &dyn Fn(usize) -> f64| -> f64 {
            (from..to)
                .map(|t| 0.5 * (y(t) + y(t + 1)) * (rt[t + 1] - rt[t]) * 60.0)
                .sum()
        };
        let ions = (0..k)
            .map(|i| {
                // what is there without the peptide: the middle of the trace before and after the peak
                let outside = (0..from)
                    .chain(to + 1..n)
                    .map(|t| f64::from(w.traces[i][t]));
                let floor = mzlab_picchi::signal::median_or(&outside.collect::<Vec<_>>(), 0.0);
                let y = |t: usize| (f64::from(w.traces[i][t]) - floor).max(0.0);
                let near = at.saturating_sub(1).max(from)..(at + 2).min(to + 1);
                let (mut own, mut all) = (0.0, 0.0);
                for t in near {
                    own += y(t);
                    all += shape[t];
                }
                let scale = if all > 0.0 { own / all } else { 0.0 };
                let whole = area(&y);
                let kept = area(&|t| y(t).min(ROOM * scale * shape[t]));
                Area {
                    area: kept,
                    cut: if whole > 0.0 { 1.0 - kept / whole } else { 0.0 },
                    follows: follows[i],
                }
            })
            .collect();
        let survey = self.survey.map_or(0.0, |(peaks, near)| {
            let (lo, hi) = (near[turns.0] as usize, near[turns.1 - 1] as usize + 1);
            let mut raw = vec![0.0f32; hi - lo];
            let mz = a.assay.mz * (1.0 + s.survey.1 * 1e-6);
            peaks.trace(mz, mz * s.survey.0 * 1e-6, (lo, hi), &mut raw);
            area(&|t| f64::from(raw[near[turns.0 + t] as usize - lo]))
        });
        Measured {
            rt: (rt[from], rt[at], rt[to]),
            width: crossing(&shape, rt, at, 0.5, 1) - crossing(&shape, rt, at, 0.5, -1),
            ions,
            survey,
        }
    }
}

#[cfg(test)]
#[path = "measure_tests.rs"]
mod tests;
