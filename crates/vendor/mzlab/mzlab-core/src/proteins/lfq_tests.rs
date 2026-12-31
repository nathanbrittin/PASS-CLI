//! The abundance of a protein from the areas of its peptides, on invented areas with a known answer.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use super::lfq::{factors, profile, Areas};

/// The areas of peptides that answer as `response`, for a protein with these amounts.
fn areas(response: &[f64], amounts: &[f64]) -> Vec<Areas> {
    let of = |r: &f64| {
        amounts
            .iter()
            .map(|a| (*a > 0.0).then_some(a * r))
            .collect()
    };
    response.iter().map(of).collect()
}

fn near(a: f64, b: f64) -> bool {
    (a / b - 1.0).abs() < 1e-9
}

#[test]
fn known_ratios_come_back_with_peptides_missing() {
    let mut ions = areas(&[1e6, 4e4, 3e5, 2e6], &[1.0, 2.0, 0.5]);
    // the tallest is not found in the second run: its sum falls, its abundance does not
    ions[3][1] = None;
    ions[1][2] = None;
    let p = profile(&ions, &[1.0; 3], 1);
    let v: Vec<f64> = p.abundance.iter().map(|v| v.unwrap()).collect();
    assert!(near(v[1] / v[0], 2.0) && near(v[2] / v[0], 0.5), "{v:?}");
    assert_eq!(p.ions, [4, 3, 3]);
    assert!(p.sum[1] < p.sum[0]);
    // the total signal is kept
    let sum: f64 = p.sum.iter().map(|v| v.unwrap()).sum();
    assert!(near(v.iter().sum(), sum));
}

#[test]
fn a_run_without_the_protein_has_no_number() {
    let p = profile(&areas(&[1e5, 2e5], &[1.0, 0.0, 3.0]), &[1.0; 3], 1);
    assert_eq!((p.sum[1], p.abundance[1], p.ions[1]), (None, None, 0));
    assert!(near(p.abundance[2].unwrap() / p.abundance[0].unwrap(), 3.0));
    let none = profile(&[], &[1.0; 2], 1);
    assert_eq!(none.abundance, [None, None]);
    // an area of zero is no area
    let zero = profile(&[vec![Some(0.0), Some(5.0)]], &[1.0; 2], 1);
    assert_eq!(zero.abundance, [None, Some(5.0)]);
}

#[test]
fn runs_with_no_peptide_in_common_are_not_compared() {
    let ions = vec![
        vec![Some(10.0), Some(20.0), None, None],
        vec![Some(1.0), Some(2.0), None, None],
        vec![None, None, Some(900.0), None],
    ];
    let p = profile(&ions, &[1.0; 4], 1);
    assert!(near(p.abundance[1].unwrap() / p.abundance[0].unwrap(), 2.0));
    assert_eq!((p.abundance[2], p.sum[2]), (None, Some(900.0)));
}

#[test]
fn one_wrong_peptide_does_not_move_the_ratio() {
    let mut ions = areas(&[1e5, 2e5, 3e5, 4e5, 5e5], &[1.0, 1.0]);
    ions[4][1] = Some(5e7);
    let p = profile(&ions, &[1.0; 2], 1);
    assert!(near(p.abundance[0].unwrap(), p.abundance[1].unwrap()));
}

#[test]
fn a_limit_on_the_common_peptides_is_kept() {
    let ions = areas(&[1e5], &[1.0, 2.0]);
    assert!(profile(&ions, &[1.0; 2], 1).abundance[1].is_some());
    // each run stands alone: the one with more signal keeps its number
    let two = profile(&ions, &[1.0; 2], 2).abundance;
    assert_eq!(two, [None, Some(2e5)]);
}

#[test]
fn the_factors_undo_the_amount_injected() {
    // 8 of 10 proteins do not change, two go up 8 times in the second run, which has half the sample
    let mut ions = areas(&[1e4, 2e4, 3e5, 4e6, 5e4, 6e5, 7e4, 8e5], &[1.0, 0.5, 1.0]);
    ions.extend(areas(&[3e5, 3e6], &[1.0, 4.0, 1.0]));
    let f = factors(&ions, 3);
    assert!(near(f[1] / f[0], 2.0) && near(f[2] / f[0], 1.0), "{f:?}");
    // a run that shares nothing keeps its areas
    let alone = vec![
        vec![Some(1.0), Some(2.0), None],
        vec![None, None, Some(7.0)],
    ];
    let f = factors(&alone, 3);
    assert!(near(f[0] / f[1], 2.0));
    assert_eq!(f[2], 1.0);
}
