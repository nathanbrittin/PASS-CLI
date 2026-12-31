//! Error rates by competition between targets and decoys: of the spectra, and of the peptides.
//! A spectrum gives its best match only, target or decoy; a peptide competes with its own decoy only (double competition: Lin et al. 2022,
//! 10.1021/acs.jproteome.2c00282).

use std::cmp::Ordering;
use std::collections::BTreeMap;

use mzlab_picchi::sortc;

use super::matching::Hit;

/// One peptide, or its decoy, that won.
#[derive(Debug, Clone, PartialEq)]
pub struct PeptideRow {
    pub peptide: usize,
    pub decoy: bool,
    /// Its best spectrum: an index in the list of the hits.
    pub best: usize,
    pub score: f64,
    pub q: f64,
}

#[derive(Debug, Clone, PartialEq, Default)]
pub struct Confidence {
    /// For each hit, the lowest error rate of a list of spectra that holds it.
    pub spectra: Vec<f64>,
    /// The peptides from the best score, modifications not told apart.
    pub peptides: Vec<PeptideRow>,
}

/// The q-value of each `(score, decoy)`: (decoys + 1) / targets among all the ones with at least its score, and never lower for a better score.
/// Equal scores enter together.
pub(crate) fn q_values(scores: &[(f64, bool)]) -> Vec<f64> {
    let mut order: Vec<usize> = (0..scores.len()).collect();
    sortc::slice_by(&mut order, |a, b| scores[*b].0.total_cmp(&scores[*a].0));
    let mut out = vec![1.0; scores.len()];
    let (mut targets, mut decoys) = (0usize, 0usize);
    let mut from = 0;
    while from < order.len() {
        let score = scores[order[from]].0;
        let same = order[from..]
            .iter()
            .take_while(|i| scores[**i].0 == score)
            .count();
        for i in &order[from..from + same] {
            match scores[*i].1 {
                true => decoys += 1,
                false => targets += 1,
            }
        }
        for i in &order[from..from + same] {
            out[*i] = ((decoys + 1) as f64 / targets.max(1) as f64).min(1.0);
        }
        from += same;
    }
    let mut lowest = 1.0f64;
    for i in order.iter().rev() {
        lowest = lowest.min(out[*i]);
        out[*i] = lowest;
    }
    out
}

/// The error rates of a whole search. `hits` are the best matches of all its spectra, decoys too.
pub fn confidence(hits: &[Hit]) -> Confidence {
    let scores: Vec<(f64, bool)> = hits.iter().map(|h| (h.score, h.decoy)).collect();
    // for each peptide, its best spectrum and the best one of its decoy
    let mut best: BTreeMap<usize, [Option<usize>; 2]> = BTreeMap::new();
    for (i, h) in hits.iter().enumerate() {
        let side = &mut best.entry(h.peptide).or_default()[usize::from(h.decoy)];
        if side.is_none_or(|k| hits[k].score < h.score) {
            *side = Some(i);
        }
    }
    let score = |i: Option<usize>| i.map_or(f64::NEG_INFINITY, |i| hits[i].score);
    let mut peptides: Vec<PeptideRow> = vec![];
    for (peptide, [target, decoy]) in best {
        let decoy_wins = score(decoy) >= score(target);
        if let Some(best) = if decoy_wins { decoy } else { target } {
            peptides.push(PeptideRow {
                peptide,
                decoy: decoy_wins,
                best,
                score: hits[best].score,
                q: 1.0,
            });
        }
    }
    let pairs: Vec<(f64, bool)> = peptides.iter().map(|p| (p.score, p.decoy)).collect();
    for (p, q) in peptides.iter_mut().zip(q_values(&pairs)) {
        p.q = q;
    }
    sortc::slice_by(&mut peptides, |a, b| {
        let by = b.score.total_cmp(&a.score);
        by.then(a.peptide.cmp(&b.peptide)).then(Ordering::Equal)
    });
    Confidence {
        spectra: q_values(&scores),
        peptides,
    }
}
