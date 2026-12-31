//! Invented quantities of 200 proteins with two sequences each, and one sequence that two of them share.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use super::*;

fn assay(sequence: &str, proteins: &[&str]) -> Assay {
    Assay {
        peptide: sequence.into(),
        sequence: sequence.into(),
        charge: 2,
        mz: 500.0,
        rt: None,
        proteins: proteins.iter().map(|p| (*p).into()).collect(),
        ions: vec![],
    }
}

fn row(assay: usize, quantity: Vec<Option<f64>>) -> Row {
    Row {
        assay,
        quantity,
        ..Row::default()
    }
}

#[test]
fn the_profile_comes_from_own_sequences_at_the_same_level() {
    let name = |k: usize| format!("P{k:03}");
    let mut assays: Vec<Assay> = (0..400)
        .map(|k| assay(&format!("S{k}"), &[&name(k / 2)]))
        .collect();
    assays.push(assay("SHARED", &["P000", "P001"]));
    // nothing known of its protein: it is in no group
    assays.push(assay("ALONE", &[]));
    // the second run has 1.5 times as much of everything, and protein 0 four times that
    let mut rows: Vec<Row> = (0..402)
        .map(|k| {
            let (a, more) = (1000.0 + k as f64, if k < 2 { 4.0 } else { 1.0 });
            row(k, vec![Some(a), Some(1.5 * more * a)])
        })
        .collect();
    rows[400].quantity = vec![Some(1.0), Some(900.0)];
    rows[6].quantity[1] = None;
    rows[7].quantity[1] = None;
    let sequences: Vec<Sequence> = (assays.iter().enumerate())
        .map(|(k, a)| Sequence {
            name: a.sequence.clone(),
            proteins: a.proteins.clone(),
            score: 9.0 - k as f64 / 100.0,
            decoy: false,
            q: 0.0,
        })
        .collect();
    let choices = Choices {
        protein_q: 0.01,
        normalize: true,
        reference: None,
        common: 1,
        purity: 0.5,
    };
    let (level, found) = proteins(&assays, &sequences, &rows, 2, &choices);
    assert!((level[0] / level[1] - 1.5).abs() < 1e-9, "{level:?}");
    assert_eq!(found.len(), 200);
    assert_eq!(found[0].accessions, ["P000"]);
    assert_eq!((found[0].peptides, found[0].own), (3, 2));
    let ratio = |p: &Protein| Some(p.profile.abundance[1]? / p.profile.abundance[0]?);
    assert!((ratio(&found[0]).unwrap() - 4.0).abs() < 1e-9);
    assert!((ratio(&found[1]).unwrap() - 1.0).abs() < 1e-9);
    assert_eq!((ratio(&found[3]), found[3].profile.sum[1]), (None, None));
    let plain = Choices {
        normalize: false,
        ..choices
    };
    let (level, found) = proteins(&assays, &sequences, &rows, 2, &plain);
    assert_eq!(level, [1.0, 1.0]);
    assert!((ratio(&found[1]).unwrap() - 1.5).abs() < 1e-9);
}

#[test]
fn a_decoy_counts_against_its_protein() {
    let sequence = |k: usize, decoy: bool| Sequence {
        name: format!("{}{k}", if decoy { "D" } else { "S" }),
        proteins: vec![format!("P{k:03}")],
        score: 9.0 - k as f64 / 100.0,
        decoy,
        q: 0.0,
    };
    // the last ten proteins are decoys: nothing after the first two can be under 1 %
    let sequences: Vec<Sequence> = (0..310).map(|k| sequence(k, k >= 300)).collect();
    let choices = Choices {
        protein_q: 0.01,
        normalize: true,
        reference: None,
        common: 1,
        purity: 0.5,
    };
    let (_, found) = proteins(&[], &sequences, &[], 1, &choices);
    assert_eq!(found.len(), 300);
    let mixed: Vec<Sequence> = (0..300).map(|k| sequence(k, k % 30 == 29)).collect();
    let (_, found) = proteins(&[], &mixed, &[], 1, &choices);
    assert!(found.len() < 100, "{}", found.len());
}
