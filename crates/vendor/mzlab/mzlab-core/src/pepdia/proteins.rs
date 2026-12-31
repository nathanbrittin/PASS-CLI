//! The proteins behind the precursors of an experiment, and how much of each there is in every run: the groups, their error rate and the profiles of
//! `quant proteins` (`crate::proteins`), fed with the sequences and the quantities of a DIA study.

use std::collections::{BTreeMap, BTreeSet};

use super::assay::Assay;
use super::together::{Row, Sequence};
use crate::proteins::lfq::{factors, profile, Areas, Profile};
use crate::proteins::{infer, Choices, Evidence};

/// Proteins the sequences do not tell apart.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Protein {
    pub accessions: Vec<String>,
    pub score: f64,
    pub q: f64,
    /// Its sequences under the error rate asked, and those no other group has.
    pub peptides: usize,
    pub own: usize,
    /// How much there is in each run, from the precursors of its own sequences.
    pub profile: Profile,
}

/// What each run is multiplied by, and the groups of the accepted `sequences`, decoys too, under `choices.protein_q`, from the best score.
pub fn proteins(
    assays: &[Assay],
    sequences: &[Sequence],
    rows: &[Row],
    runs: usize,
    choices: &Choices,
) -> (Vec<f64>, Vec<Protein>) {
    let areas: Vec<Areas> = rows.iter().map(|r| r.quantity.clone()).collect();
    let level = match choices.normalize {
        true => factors(&areas, runs),
        false => vec![1.0; runs],
    };
    let names: BTreeSet<&str> = (sequences.iter())
        .flat_map(|s| s.proteins.iter().map(String::as_str))
        .collect();
    let names: Vec<&str> = names.into_iter().collect();
    let number = |name: &String| {
        let at = names.partition_point(|n| *n < name.as_str());
        u32::try_from(at).unwrap_or(0)
    };
    let sure: Vec<&Sequence> = (sequences.iter())
        .filter(|s| !s.proteins.is_empty())
        .collect();
    let evidence: Vec<Evidence> = (sure.iter())
        .map(|s| Evidence {
            proteins: s.proteins.iter().map(number).collect(),
            score: s.score,
            decoy: s.decoy,
        })
        .collect();
    let mut of: BTreeMap<&str, Vec<&Areas>> = BTreeMap::new();
    for (r, a) in rows.iter().zip(&areas) {
        let own = of.entry(assays[r.assay].sequence.as_str()).or_default();
        own.push(a);
    }
    let found = infer(&evidence).groups.into_iter().filter(|g| !g.decoy);
    let listed = found.filter_map(|g| {
        let q = g.q.filter(|q| *q <= choices.protein_q)?;
        // a sequence of two groups says nothing of either
        let own = (g.own.iter()).filter_map(|k| of.get(sure[*k].name.as_str()));
        let own: Vec<Areas> = own.flatten().map(|a| (*a).clone()).collect();
        Some(Protein {
            accessions: (g.members.iter())
                .filter_map(|m| names.get(*m as usize).map(|n| (*n).to_string()))
                .collect(),
            score: g.score,
            q,
            peptides: g.peptides.len(),
            own: g.own.len(),
            profile: profile(&own, &level, choices.common),
        })
    });
    let listed = listed.collect();
    (level, listed)
}

#[cfg(test)]
#[path = "proteins_tests.rs"]
mod tests;
