//! What some runs showed without a library, together: the library to read all of them with, and the error rates it rests on.

use std::collections::{BTreeMap, BTreeSet};

use super::assay::Assay;
use super::library::{Library, Row as Line};
use super::run::Report;
use super::together::{sequences, Row, Sequence};
use crate::error::Result;
use crate::pepsearch::q_values;

/// The error rates of the first look.
pub struct First {
    /// Error rate of each precursor (peptide and charge) and of each sequence, in all the runs together.
    precursors: BTreeMap<(String, i32), f64>,
    peptides: BTreeMap<String, f64>,
    sequences: Vec<Sequence>,
}

/// The best score of a precursor in the runs, its assay there, and the times where it was accepted.
type Best<'a> = (f64, &'a Assay, Vec<f64>);

impl First {
    /// The library, with each precursor as in the run where its score is the best, at the middle of its times. The error rate is that of all the runs together: the
    /// chance finds differ from run to run and would add up.
    pub fn of(runs: &[(&[Assay], &Report)], limit: f64) -> Result<(Library, First)> {
        let mut by: BTreeMap<(&str, i32, bool), Best> = BTreeMap::new();
        for (assays, report) in runs {
            for f in &report.found {
                let a = &assays[f.assay];
                let e = by
                    .entry((a.peptide.as_str(), a.charge, f.decoy))
                    .or_insert((f64::NEG_INFINITY, a, vec![]));
                if f.score > e.0 {
                    (e.0, e.1) = (f.score, a);
                }
                if f.q <= limit {
                    e.2.push(f.rt);
                }
            }
        }
        let scores: Vec<(f64, bool)> = by.iter().map(|(k, v)| (v.0, k.2)).collect();
        let sides = by.iter().map(|(k, v)| {
            let mut b = [f64::NEG_INFINITY; 2];
            b[usize::from(k.2)] = v.0;
            (v.1, b)
        });
        let (peptides, sequences) = sequences(sides, limit);
        let peptides = peptides.into_iter();
        let peptides = peptides.map(|(s, q)| (s.to_string(), q)).collect();
        let sure = by.into_iter().zip(q_values(&scores));
        let sure = sure.filter(|((k, v), q)| !k.2 && *q <= limit && !v.2.is_empty());
        let mut precursors = BTreeMap::new();
        let lines = sure.map(|((_, (_, a, times)), q)| {
            precursors.insert((a.peptide.clone(), a.charge), q);
            line(a, &times)
        });
        let mut library = Library::default();
        library.build(lines.collect())?;
        let first = First {
            precursors,
            peptides,
            sequences,
        };
        Ok((library, first))
    }

    /// The library holds only what was found once, by chance too, and its new decoys do not tell those apart. So a row keeps the higher of its two error
    /// rates, and the proteins rest on the decoys of the first look. Gives the sequences still there and those decoys.
    pub fn rates(self, assays: &[Assay], rows: &mut [Row]) -> Vec<Sequence> {
        let mut there = BTreeSet::new();
        for r in rows {
            let a = &assays[r.assay];
            let first = self.precursors.get(&(a.peptide.clone(), a.charge));
            r.q = r.q.max(first.copied().unwrap_or(0.0));
            let first = self.peptides.get(&a.sequence);
            r.peptide_q = r.peptide_q.max(first.copied().unwrap_or(0.0));
            there.insert(a.sequence.as_str());
        }
        let mut sequences = self.sequences;
        sequences.retain(|s| s.decoy || there.contains(s.name.as_str()));
        sequences
    }
}

fn line(a: &Assay, times: &[f64]) -> Line {
    let ion = |i: &super::assay::Ion| {
        (
            i.mz,
            f64::from(i.share),
            i.first,
            usize::from(i.number),
            i.charge,
        )
    };
    Line {
        peptide: a.peptide.clone(),
        charge: a.charge,
        rt: Some(mzlab_picchi::signal::median_or(times, 0.0)),
        proteins: a.proteins.join(";"),
        ions: a.ions.iter().map(ion).collect(),
    }
}
