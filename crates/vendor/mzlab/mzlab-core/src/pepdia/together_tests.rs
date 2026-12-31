//! Invented scores and areas of a few runs.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use super::super::measure::{Area, Measured};
use super::super::run::Found;
use super::*;

fn assay(sequence: &str, charge: i32) -> Assay {
    Assay {
        peptide: sequence.into(),
        sequence: sequence.into(),
        charge,
        mz: 500.0,
        rt: None,
        proteins: vec![],
        ions: vec![],
    }
}

/// Four fragments of area 100, 200, 300 and 400 times `times`; the last follows badly.
fn found(assay: usize, decoy: bool, score: f64, times: f64) -> Found {
    let area = |k: usize| Area {
        area: 100.0 * (k + 1) as f64 * times,
        follows: if k == 3 { 0.2 } else { 0.9 },
        ..Area::default()
    };
    Found {
        assay,
        decoy,
        score,
        q: 0.0,
        measured: Some(Measured {
            ions: (0..4).map(area).collect(),
            ..Measured::default()
        }),
        ..Found::default()
    }
}

fn report(found: Vec<Found>) -> Report {
    Report {
        found,
        ..Report::default()
    }
}

#[test]
fn the_same_fragments_are_summed_in_every_run() {
    let assays: Vec<Assay> = (0..200).map(|k| assay(&format!("P{k}"), 2)).collect();
    let all = |times| {
        report(
            (0..200)
                .map(|k| found(k, false, 9.0 - k as f64 / 100.0, times))
                .collect(),
        )
    };
    let (a, mut b) = (all(1.0), all(2.0));
    b.found.remove(5);
    let (rows, _) = together(&assays, &[&a, &b], 0.01);
    assert_eq!(rows.len(), 200);
    assert_eq!(rows[0].ions, [0, 1, 2]);
    assert_eq!(rows[0].quantity, [Some(600.0), Some(1200.0)]);
    assert_eq!(rows[5].quantity, [Some(600.0), None]);
}

#[test]
fn a_decoy_that_wins_in_one_run_takes_the_precursor_out() {
    let assays: Vec<Assay> = (0..200).map(|k| assay(&format!("P{}", k / 2), 2)).collect();
    let mut a: Vec<Found> = (0..200)
        .map(|k| found(k, false, 9.0 - k as f64 / 100.0, 1.0))
        .collect();
    a[199].score = -3.0;
    let b = vec![found(199, true, -2.0, 1.0)];
    let (a, b) = (report(a), report(b));
    let (rows, sequences) = together(&assays, &[&a, &b], 0.01);
    assert_eq!(sequences.len(), 100);
    assert_eq!(rows.len(), 199);
    // its sequence stays, held by the other precursor
    assert_eq!(rows[198].assay, 198);
    assert!(rows[198].peptide_q <= 0.01);
}
