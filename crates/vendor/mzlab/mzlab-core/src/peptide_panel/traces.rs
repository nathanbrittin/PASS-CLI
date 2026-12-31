//! Which trace of an run belongs to each transition.

use super::{Channel, Group, Panel, Params, Transition};
use crate::srm::Trace;
use crate::target_traces::{RunTraces, Target};

/// For each group, channel and ion, the place of its trace in the run, and whether other traces fit as well.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Assigned {
    pub traces: Vec<Vec<Vec<Option<usize>>>>,
    /// The groups with a transition that more than one trace fits.
    pub several: Vec<bool>,
}

/// How much of the window a trace covers, in min; for a window without ends, how long the trace is.
fn cover(t: &Trace, (lo, hi): (f64, f64)) -> f64 {
    match (t.t.first(), t.t.last()) {
        (Some(a), Some(b)) => b.min(hi) - a.max(lo),
        _ => f64::NEG_INFINITY,
    }
}

/// The trace of a transition: within `mz_tol` in Q1 and Q3 and inside the window, the nearest one, then the one that covers most of the window.
fn trace_of(run: &[Trace], g: &Group, t: &Transition, p: &Params) -> (Option<usize>, usize) {
    let times = g.times();
    let far = |s: &Trace| (s.q1 - t.q1).abs().max((s.q3 - t.q3).abs());
    let fits: Vec<usize> = (0..run.len())
        .filter(|&i| far(&run[i]) <= p.mz_tol && cover(&run[i], times) > 0.0)
        .collect();
    // instruments round the masses: a thousandth is no reason to prefer one trace
    let near = |i: usize| (far(&run[i]) * 1000.0).round();
    let best = fits.iter().copied().min_by(|&a, &b| {
        near(a)
            .total_cmp(&near(b))
            .then(cover(&run[b], times).total_cmp(&cover(&run[a], times)))
            .then(a.cmp(&b))
    });
    (best, fits.len())
}

pub fn assign(panel: &Panel, run: &[Trace], p: &Params) -> Assigned {
    let mut out = Assigned::default();
    for g in &panel.groups {
        let mut several = false;
        let mut one = |t: &Option<Transition>| {
            let (at, n) = trace_of(run, g, t.as_ref()?, p);
            several |= n > 1;
            at
        };
        let traces = (g.channels.iter())
            .map(|c| c.transitions.iter().map(&mut one).collect())
            .collect();
        out.traces.push(traces);
        out.several.push(several);
    }
    out
}

impl Panel {
    /// Every transition as a precursor and a product, in the order of the panel: what is looked for in the MS2 scans of a PRM run.
    pub fn targets(&self) -> Vec<Target> {
        let of = |c: &Channel| {
            let precursor = c.mz;
            let found = c.transitions.iter().flatten();
            found
                .map(move |t| Target {
                    precursor,
                    product: t.mz,
                })
                .collect::<Vec<_>>()
        };
        let channels = self.groups.iter().flat_map(|g| &g.channels);
        channels.flat_map(of).collect()
    }
}

/// The traces of a run and the place of each transition among them. Those of a PRM run are in the order of `Panel::targets`.
pub fn place(panel: &Panel, run: RunTraces, p: &Params) -> (Vec<Trace>, Assigned) {
    let list = match run {
        RunTraces::Srm(v) => {
            let places = assign(panel, &v, p);
            return (v, places);
        }
        RunTraces::Prm(v) => v,
    };
    let mut out = Assigned::default();
    let mut next = 0..list.len();
    for g in &panel.groups {
        let mut several = false;
        let mut one = |t: &Option<Transition>| {
            t.as_ref()?;
            let k = next.next()?;
            let (trace, more) = list.get(k)?;
            several |= more;
            (!trace.t.is_empty()).then_some(k)
        };
        let traces = (g.channels.iter())
            .map(|c| c.transitions.iter().map(&mut one).collect())
            .collect();
        out.traces.push(traces);
        out.several.push(several);
    }
    (list.into_iter().map(|t| t.0).collect(), out)
}
