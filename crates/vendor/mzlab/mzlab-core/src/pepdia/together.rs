//! Some runs together: the error rate of the whole experiment, and one quantity for each precursor from the same fragments in every run.

use std::collections::{BTreeMap, BTreeSet};

use super::assay::Assay;
use super::run::Report;
use crate::pepsearch::q_values;

/// Fragments summed for a quantity.
const SUMMED: usize = 3;

/// One precursor in the experiment.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Row {
    /// Index in the list of the assays.
    pub assay: usize,
    /// Best score in the runs, and its error rate among the best of all the precursors.
    pub score: f64,
    pub q: f64,
    /// Error rate of its sequence, each sequence counted once with its best precursor.
    pub peptide_q: f64,
    /// Places of the summed fragments in the list of the assay: the ones that follow the others best, in all the runs together.
    pub ions: Vec<usize>,
    /// By run; none where the precursor is not accepted.
    pub quantity: Vec<Option<f64>>,
}

/// A sequence in the experiment: it or its decoy, whichever has the better best score.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Sequence {
    pub name: String,
    /// Of the peptide it is the decoy of, for a decoy.
    pub proteins: Vec<String>,
    pub score: f64,
    pub decoy: bool,
    pub q: f64,
}

/// The precursors accepted in the experiment and in at least one run, and the sequences accepted, decoys too. The reports are of the same list of assays.
pub fn together(assays: &[Assay], runs: &[&Report], limit: f64) -> (Vec<Row>, Vec<Sequence>) {
    let mut best = vec![[f64::NEG_INFINITY; 2]; assays.len()];
    let mut seen: Vec<Vec<(usize, usize)>> = vec![vec![]; assays.len()];
    for (r, run) in runs.iter().enumerate() {
        for (k, f) in run.found.iter().enumerate() {
            let b = &mut best[f.assay][usize::from(f.decoy)];
            *b = b.max(f.score);
            if !f.decoy && f.q <= limit && f.measured.is_some() {
                seen[f.assay].push((r, k));
            }
        }
    }
    let won: Vec<(usize, f64, bool)> = (best.iter().enumerate())
        .filter_map(|(a, b)| winner(b).map(|(s, d)| (a, s, d)))
        .collect();
    let q = q_values(&won.iter().map(|w| (w.1, w.2)).collect::<Vec<_>>());
    let (rate_of, sequences) = sequences(assays.iter().zip(best), limit);
    let mut out = vec![];
    for ((assay, score, decoy), q) in won.into_iter().zip(q) {
        if decoy || q > limit || seen[assay].is_empty() {
            continue;
        }
        let areas: Vec<_> = (seen[assay].iter())
            .filter_map(|(r, k)| Some((*r, &runs[*r].found[*k].measured.as_ref()?.ions)))
            .collect();
        let ions = summed(&areas);
        let mut quantity = vec![None; runs.len()];
        for (r, own) in &areas {
            let sum: f64 = ions.iter().map(|i| own[*i].area).sum();
            quantity[*r] = (sum > 0.0).then_some(sum);
        }
        let peptide_q = rate_of.get(assays[assay].sequence.as_str());
        out.push(Row {
            assay,
            score,
            q,
            peptide_q: peptide_q.copied().unwrap_or(1.0),
            ions,
            quantity,
        });
    }
    (out, sequences)
}

/// The better score of a pair, and whether the decoy has it.
fn winner(b: &[f64; 2]) -> Option<(f64, bool)> {
    let top = b[0].max(b[1]);
    top.is_finite().then_some((top, b[1] >= b[0]))
}

/// The error rate of each sequence, and the ones under `limit`. All the precursors of one share a decoy sequence, so the pairs stay pairs.
pub(super) fn sequences<'a>(
    all: impl Iterator<Item = (&'a Assay, [f64; 2])>,
    limit: f64,
) -> (BTreeMap<&'a str, f64>, Vec<Sequence>) {
    let mut by: BTreeMap<&str, ([f64; 2], BTreeSet<&str>)> = BTreeMap::new();
    for (a, b) in all {
        let e = by.entry(a.sequence.as_str());
        let e = e.or_insert(([f64::NEG_INFINITY; 2], BTreeSet::new()));
        e.0 = [e.0[0].max(b[0]), e.0[1].max(b[1])];
        e.1.extend(a.proteins.iter().map(String::as_str));
    }
    let won: Vec<_> = (by.into_iter())
        .filter_map(|(s, (b, of))| winner(&b).map(|w| (s, of, w)))
        .collect();
    let q = q_values(&won.iter().map(|w| w.2).collect::<Vec<_>>());
    let rates = won.iter().zip(&q).map(|(w, q)| (w.0, *q)).collect();
    let sure = won.into_iter().zip(q).filter(|(_, q)| *q <= limit);
    let row = |((name, of, (score, decoy)), q): ((&str, BTreeSet<&str>, _), f64)| Sequence {
        name: name.to_string(),
        proteins: of.into_iter().map(String::from).collect(),
        score,
        decoy,
        q,
    };
    (rates, sure.map(row).collect())
}

fn summed(areas: &[(usize, &Vec<super::measure::Area>)]) -> Vec<usize> {
    let n = areas.first().map_or(0, |a| a.1.len());
    let mut all: Vec<(f64, usize)> = (0..n)
        .map(|i| (areas.iter().map(|a| a.1[i].follows).sum(), i))
        .collect();
    crate::sortc::by(&mut all, |a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
    let mut out: Vec<usize> = all.into_iter().take(SUMMED).map(|a| a.1).collect();
    crate::sortc::slice_ord(&mut out);
    out
}

#[cfg(test)]
#[path = "together_tests.rs"]
mod tests;
