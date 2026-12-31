//! The whole extraction: what the run is like, every precursor in its window, the score, the error rates, the areas.

use std::collections::BTreeMap;

use super::assay::Assay;
use super::candidates::{Asked, Scale, Work, FEATURES};
use super::first::known;
use super::free::Free;
use super::ground::{stopped, Ground, Pair};
use super::judge::{judge, settle, Won};
use super::measure::Measured;
use super::retention::Retention;
use crate::error::Result;
use crate::idxread::ReadAt;
use crate::pepsearch::{q_values, Database};
use crate::routes::Routes;

#[derive(Debug, Clone, PartialEq)]
pub struct Params {
    /// ppm, before the run is known.
    pub fragment: f64,
    pub survey: f64,
    /// Precursors with a higher error rate are not measured.
    pub q: f64,
    pub threads: usize,
    /// Peaks held in memory together.
    pub budget: usize,
}

/// The time of an assay on the run, when the calibration gives one.
type Expected<'a> = dyn Fn(&Assay) -> Option<f64> + 'a;

impl Default for Params {
    fn default() -> Self {
        Params {
            fragment: 20.0,
            survey: 15.0,
            q: 0.01,
            threads: 1,
            budget: 60_000_000,
        }
    }
}

/// A precursor, or its decoy, that won over the other of the pair.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Found {
    /// Index in the list of the assays.
    pub assay: usize,
    pub decoy: bool,
    pub score: f64,
    pub q: f64,
    /// Minutes, at the apex; the number of its MS2 scan; and where the library puts it.
    pub rt: f64,
    pub scan: i64,
    pub expected: Option<f64>,
    pub evidence: [f32; FEATURES],
    pub measured: Option<Measured>,
}

#[derive(Debug, Clone, PartialEq, Default)]
pub struct Report {
    /// From the best score.
    pub found: Vec<Found>,
    /// Precursors in no window of the run.
    pub outside: usize,
    /// Precursors whose fragments are those of a better one at the same time.
    pub shared: usize,
    pub windows: usize,
    pub notes: BTreeMap<&'static str, f64>,
}

/// How far the work is, from 0 to 1. `false` stops it.
pub type Step<'a> = &'a mut dyn FnMut(f64) -> bool;

/// Precursors the first look takes.
const PROBE: usize = 12_000;
/// Windows the first look takes without a library.
const PROBED: usize = 12;

impl<R: ReadAt> Routes<R> {
    /// The precursors of `assays` in this run.
    pub fn peptide_dia(&mut self, assays: &[Assay], p: &Params, step: Step) -> Result<Report> {
        let g = Ground::new(self, p)?;
        let mut of = vec![vec![]; g.layout.windows.len()];
        for (k, a) in assays.iter().enumerate() {
            if let Some(w) = g.layout.window_of(a.mz) {
                of[w].push(k);
            }
        }
        let mut out = Report {
            windows: g.layout.windows.len(),
            ..Report::default()
        };
        out.outside = assays.len() - of.iter().map(Vec::len).sum::<usize>();
        if !step(0.05) {
            return Err(stopped());
        }
        let start = g.start(p);
        let every = (assays.len() - out.outside).div_ceil(PROBE).max(1);
        // one out of `every`, by a number that does not follow the order of the library
        let probe = |k: usize| {
            (k as u64).wrapping_mul(0x9e37_79b9_7f4a_7c15) >> 33 & 0xffff < (0x10000 / every) as u64
        };
        let first = g.look(self, (assays, &of), &start, None, probe, &mut |d| {
            step(0.05 + 0.25 * d)
        })?;
        let (scale, curve) = known(self, &g, assays, &first, start, &mut out)?;
        let looked = g.look(
            self,
            (assays, &of),
            &scale,
            curve.as_ref(),
            |_| true,
            &mut |d| step(0.3 + 0.5 * d),
        )?;
        let expected = |a: &Assay| curve.as_ref().and_then(|c| a.rt.map(|t| c.at(t)));
        self.finish(&g, assays, looked, (&scale, &expected), p, out, step)
    }

    /// The peptides of a FASTA file in this run, without a library. The assays are those the run showed.
    pub fn peptide_dia_free(
        &mut self,
        db: &Database,
        p: &Params,
        step: Step,
    ) -> Result<(Vec<Assay>, Report)> {
        let g = Ground::new(self, p)?;
        let n = g.layout.windows.len();
        let free = Free::new(db, n);
        let mut out = Report {
            windows: n,
            ..Report::default()
        };
        if !step(0.05) {
            return Err(stopped());
        }
        let start = g.start(p);
        let every = n.div_ceil(PROBED).max(1);
        let mut assays = vec![];
        let first = g.search(
            self,
            &free,
            &start,
            |w| w % every == every / 2,
            &mut assays,
            &mut |d| step(0.05 + 0.1 * d),
        )?;
        let (scale, _) = known(self, &g, &assays, &first, start, &mut out)?;
        drop(first);
        assays.clear();
        let mut looked = g.search(self, &free, &scale, |_| true, &mut assays, &mut |d| {
            step(0.15 + 0.65 * d)
        })?;
        // the time each peptide should have, from the ones that are sure without it
        let (won, _) = judge(&looked);
        let time =
            |w: &Won| g.layout.windows[g.window_of(&assays[w.assay])].rt[w.candidate.turn as usize];
        let sure: Vec<_> = (won.iter().filter(|w| !w.decoy && w.q <= 0.01))
            .map(|w| {
                (
                    assays[w.assay].peptide.as_str(),
                    assays[w.assay].sequence.as_str(),
                    time(w),
                )
            })
            .collect();
        let retention = Retention::learn(&sure);
        out.notes.insert("n_first", sure.len() as f64);
        let expected = |a: &Assay| retention.as_ref().map(|r| r.at(&a.peptide, &a.sequence));
        if let Some(r) = &retention {
            out.notes.insert("rt_spread", r.spread);
            for p in &mut looked {
                for side in 0..2 {
                    for c in &mut p.sides[side] {
                        let a = &assays[p.of[side]];
                        let rt = g.layout.windows[g.window_of(a)].rt[c.turn as usize];
                        let far = (rt - r.at(&a.peptide, &a.sequence)).abs() / r.spread;
                        c.features[9] = far.min(20.0) as f32;
                    }
                }
            }
        }
        let report = self.finish(&g, &assays, looked, (&scale, &expected), p, out, step)?;
        Ok((assays, report))
    }

    /// From the candidates to the answer.
    #[allow(clippy::too_many_arguments)]
    fn finish(
        &mut self,
        g: &Ground,
        assays: &[Assay],
        looked: Vec<Pair>,
        (scale, expected): (&Scale, &Expected),
        p: &Params,
        mut out: Report,
        step: Step,
    ) -> Result<Report> {
        let (won, weights) = judge(&looked);
        drop(looked);
        for (k, n) in super::candidates::NAMES.iter().enumerate() {
            out.notes.insert(
                n,
                weights.iter().map(|w| w[k]).sum::<f64>() / weights.len() as f64,
            );
        }
        let before = won.len();
        let won = settle(g, assays, scale, won);
        out.shared = before - won.len();
        let q = q_values(&won.iter().map(|w| (w.score, w.decoy)).collect::<Vec<_>>());
        let mut found: Vec<(u32, Found)> = (won.into_iter().zip(q))
            .map(|(w, q)| {
                let a = &assays[w.assay];
                let turn = w.candidate.turn;
                let window = &g.layout.windows[g.window_of(a)];
                let f = Found {
                    assay: w.assay,
                    decoy: w.decoy,
                    score: w.score,
                    q,
                    rt: window.rt[turn as usize],
                    scan: window.numbers[turn as usize],
                    expected: expected(a),
                    evidence: w.candidate.features,
                    measured: None,
                };
                (turn, f)
            })
            .collect();
        let mut by: Vec<Vec<usize>> = vec![vec![]; g.layout.windows.len()];
        for (i, (_, f)) in found.iter().enumerate().filter(|(_, f)| f.1.q <= p.q) {
            by[g.window_of(&assays[f.assay])].push(i);
        }
        let done = g.windows(
            self,
            |w| !by[w].is_empty(),
            &mut |d| step(0.8 + 0.2 * d),
            |w, place| {
                let mut work = Work::default();
                let one = |i: &usize| {
                    let (turn, f) = &found[*i];
                    let asked = Asked {
                        assay: &assays[f.assay],
                        decoy: f.decoy,
                        rt: None,
                    };
                    (*i, place.measure(&asked, scale, *turn as usize, &mut work))
                };
                by[w].iter().map(one).collect::<Vec<_>>()
            },
        )?;
        for (i, m) in done.into_iter().flat_map(|d| d.1) {
            found[i].1.measured = Some(m);
        }
        out.found = found.into_iter().map(|f| f.1).collect();
        crate::sortc::slice_by(&mut out.found, |a, b| {
            b.score.total_cmp(&a.score).then(a.assay.cmp(&b.assay))
        });
        Ok(out)
    }
}
