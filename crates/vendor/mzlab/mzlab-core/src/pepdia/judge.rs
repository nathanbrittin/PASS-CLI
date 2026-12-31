//! Who wins between a precursor and its decoy, and what happens to two precursors that are found on the same fragments.

use std::collections::{BinaryHeap, HashMap};

use super::assay::Assay;
use super::candidates::{Candidate, Scale, FEATURES};
use super::ground::{Ground, Pair};
use super::learn::{learn, Learned, Score, Side};
use crate::pepsearch::q_values;

/// Who won in a pair, and its error rate.
pub(super) struct Won {
    /// In the list of the assays.
    pub assay: usize,
    pub decoy: bool,
    pub candidate: Candidate,
    pub score: f64,
    pub q: f64,
    /// Its other places in time with their scores, the best last.
    rest: Vec<(f64, Candidate)>,
}

fn others(all: &[Candidate], best: usize, score: &Score) -> Vec<(f64, Candidate)> {
    let rest = all.iter().enumerate().filter(|(k, _)| *k != best);
    let mut out: Vec<_> = rest.map(|(_, c)| (score.of(c), *c)).collect();
    crate::sortc::slice_by(&mut out, |a, b| a.0.total_cmp(&b.0));
    out
}

pub(super) fn judge(looked: &[Pair]) -> (Vec<Won>, Vec<[f64; FEATURES]>) {
    let pairs: Vec<[Side; 2]> = looked
        .iter()
        .map(|p| {
            [
                Side {
                    candidates: &p.sides[0],
                },
                Side {
                    candidates: &p.sides[1],
                },
            ]
        })
        .collect();
    let Learned {
        best,
        weights,
        scores,
    } = learn(&pairs);
    let mut won = vec![];
    for (pair, [t, d]) in best.iter().enumerate() {
        let of = |s: &Option<(usize, f64)>| s.map_or(f64::NEG_INFINITY, |s| s.1);
        let decoy = of(d) >= of(t);
        if let Some((i, score)) = if decoy { d } else { t } {
            let side = usize::from(decoy);
            won.push(Won {
                assay: looked[pair].of[side],
                decoy,
                candidate: looked[pair].sides[side][*i],
                score: *score,
                q: 1.0,
                rest: others(&looked[pair].sides[side], *i, &scores[pair % scores.len()]),
            });
        }
    }
    let q = q_values(&won.iter().map(|w| (w.score, w.decoy)).collect::<Vec<_>>());
    won.iter_mut().zip(q).for_each(|(w, q)| w.q = q);
    (won, weights)
}

/// Two precursors of one window at the same time with the same fragments are one peptide seen twice: the best stays, and the other one goes to its next
/// place in time, or away.
pub(super) fn settle(g: &Ground, assays: &[Assay], scale: &Scale, won: Vec<Won>) -> Vec<Won> {
    // the fragments already taken: window, turn, m/z
    let mut taken: HashMap<(usize, u32), Vec<f32>> = HashMap::new();
    let mut free = |w: &Won| {
        let a = &assays[w.assay];
        let (window, turn) = (g.window_of(a), w.candidate.turn);
        let lead: Vec<f64> = (a.ions.iter().take(6))
            .map(|i| if w.decoy { i.decoy } else { i.mz })
            .collect();
        let met = |mz: &&f64| {
            let t = **mz * scale.fragment.0 * 1e-6;
            let near = |turn: u32| {
                let v = taken.get(&(window, turn));
                v.is_some_and(|v| v.iter().any(|m| (f64::from(*m) - **mz).abs() <= t))
            };
            (turn.saturating_sub(1)..=turn + 1).any(near)
        };
        let keep = lead.iter().filter(met).count() * 2 < lead.len();
        if keep {
            let own = taken.entry((window, turn)).or_default();
            own.extend(lead.iter().map(|m| *m as f32));
        }
        keep
    };
    let key = |w: &Won| (Rank(w.score), std::cmp::Reverse(w.assay));
    let mut heap: BinaryHeap<_> = (won.iter().enumerate()).map(|(k, w)| (key(w), k)).collect();
    let mut won: Vec<Option<Won>> = won.into_iter().map(Some).collect();
    let mut out = vec![];
    while let Some((_, k)) = heap.pop() {
        let Some(mut w) = won[k].take() else { continue };
        if free(&w) {
            out.push(w);
        } else if let Some((score, candidate)) = w.rest.pop() {
            (w.score, w.candidate) = (score, candidate);
            heap.push((key(&w), k));
            won[k] = Some(w);
        }
    }
    out
}

/// A score that can be put in order.
#[derive(PartialEq)]
struct Rank(f64);

impl Eq for Rank {}

impl PartialOrd for Rank {
    fn partial_cmp(&self, other: &Rank) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Rank {
    fn cmp(&self, other: &Rank) -> std::cmp::Ordering {
        self.0.total_cmp(&other.0)
    }
}
