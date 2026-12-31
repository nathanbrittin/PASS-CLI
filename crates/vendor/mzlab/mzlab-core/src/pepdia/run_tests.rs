//! The extraction on the invented runs of `tests/data/pepdia` (`tests/pepdia_data.py`): 240 peptides are there, 160 of the library are not.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::collections::{BTreeMap, BTreeSet};

use super::*;
use crate::idxread::Index;
use crate::json::{parse, Value};
use crate::pepsearch::{Database, Fasta, Settings};
use crate::routes::Routes;

pub(super) const A: &[u8] = include_bytes!("../../../../tests/data/pepdia/run_a.mzML");
pub(super) const B: &[u8] = include_bytes!("../../../../tests/data/pepdia/run_b.mzML");
pub(super) const LIBRARY: &[u8] = include_bytes!("../../../../tests/data/pepdia/library.tsv");
pub(super) const FASTA: &[u8] = include_bytes!("../../../../tests/data/pepdia/proteins.fasta");
const TRUTH: &[u8] = include_bytes!("../../../../tests/data/pepdia/truth.json");

pub(super) fn routes(mzml: &[u8]) -> Routes<Vec<u8>> {
    let size = mzml.len() as u64;
    let p = crate::upload::prepare(&mut mzml.to_vec(), size, "run.mzML").unwrap();
    let idx = crate::mzidx::build_mzml_to_vec(&p.table, mzml, 64 << 20)
        .unwrap()
        .0;
    let n = idx.len() as u64;
    Routes::new(Index::open(idx, n).unwrap())
}

/// Sequence to time and height.
fn truth() -> BTreeMap<String, (f64, f64)> {
    let doc = parse(TRUTH).unwrap();
    let n = |v: &Value, k: &str| v.get(k).unwrap().f64().unwrap();
    let one = |v: &Value| {
        let name = v.get("sequence").unwrap().str().unwrap().to_string();
        (name, (n(v, "rt"), n(v, "height")))
    };
    doc.arr().iter().map(one).collect()
}

fn asked(threads: usize) -> Params {
    Params {
        threads,
        ..Params::default()
    }
}

fn library() -> Library {
    Library::read(LIBRARY).unwrap()
}

fn database() -> Database {
    let mut s = Settings::standard().unwrap();
    s.variable = vec![];
    s.charges = (2, 3);
    Database::new(Fasta::read(FASTA).unwrap(), &s).unwrap()
}

/// How many of the accepted ones are there, at the right time; and how many are not.
fn checked(assays: &[Assay], r: &Report) -> (usize, usize) {
    let truth = truth();
    let (mut right, mut wrong) = (0, 0);
    for f in r.found.iter().filter(|f| !f.decoy && f.q <= 0.01) {
        let there = truth.get(&assays[f.assay].sequence);
        match there.is_some_and(|t| (t.0 - f.rt).abs() < 0.15) {
            true => right += 1,
            false => wrong += 1,
        }
    }
    (right, wrong)
}

#[test]
fn a_library_finds_the_peptides_that_are_there() {
    let lib = library();
    assert_eq!((lib.assays.len(), lib.decoys), (400, 0));
    let mut r = routes(A);
    let one = r
        .peptide_dia(&lib.assays, &asked(1), &mut |_| true)
        .unwrap();
    let (right, wrong) = checked(&lib.assays, &one);
    assert!(right >= 216 && wrong <= 4, "{right} {wrong}");
    let more = r
        .peptide_dia(&lib.assays, &asked(4), &mut |_| true)
        .unwrap();
    assert_eq!(one, more);
    // the tolerance and the shift of the fragments, as they were invented: 3 ppm, sd 2
    assert!((one.notes["fragment_shift"] - 3.0).abs() < 0.5);
}

#[test]
fn a_fasta_file_finds_them_too() {
    let mut r = routes(A);
    let (assays, out) = r
        .peptide_dia_free(&database(), &asked(2), &mut |_| true)
        .unwrap();
    let (right, wrong) = checked(&assays, &out);
    assert!(right >= 200 && wrong <= 4, "{right} {wrong}");
}

#[test]
fn two_runs_give_the_ratios() {
    let lib = library();
    let reports = [A, B].map(|run| {
        routes(run)
            .peptide_dia(&lib.assays, &asked(2), &mut |_| true)
            .unwrap()
    });
    let (rows, _) = together(&lib.assays, &reports.iter().collect::<Vec<_>>(), 0.01);
    let half: BTreeSet<String> = (1..=20).map(|n| format!("INV{n:02}")).collect();
    let mut ratios = [vec![], vec![]];
    for r in &rows {
        if let [Some(a), Some(b)] = r.quantity[..] {
            let k = usize::from(half.contains(&lib.assays[r.assay].proteins[0]));
            ratios[k].push(b / a);
        }
    }
    for (v, want) in ratios.iter().zip([1.0, 0.5]) {
        let middle = mzlab_picchi::signal::median_or(v, 0.0);
        assert!(
            v.len() > 90 && (middle / want - 1.0).abs() < 0.03,
            "{middle}"
        );
    }
}

#[test]
fn a_run_without_windows_is_refused_and_a_stop_is_obeyed() {
    let dda = include_bytes!("../../../../tests/data/pepsearch/run.mzML");
    let lib = library();
    let e = routes(dda).peptide_dia(&lib.assays, &asked(1), &mut |_| true);
    assert_eq!(e.unwrap_err().key, "err.pepdia.noDia");
    let e = routes(A).peptide_dia(&lib.assays, &asked(1), &mut |_| false);
    assert_eq!(e.unwrap_err().key, "err.load.cancelled");
}

#[test]
fn the_number_of_threads_changes_nothing() {
    let db = database();
    let run = |threads| {
        routes(A)
            .peptide_dia_free(&db, &asked(threads), &mut |_| true)
            .unwrap()
    };
    let (one, four) = (run(1), run(4));
    assert_eq!(one.0, four.0);
    assert_eq!(one.1, four.1);
    let lib = library();
    let run = |threads| {
        routes(B)
            .peptide_dia(&lib.assays, &asked(threads), &mut |_| true)
            .unwrap()
    };
    assert_eq!(run(1), run(4));
}

#[test]
fn a_library_for_other_windows_finds_nothing() {
    let mut lib = library();
    for a in &mut lib.assays {
        // the windows are 100 wide
        a.mz += if a.mz < 650.0 { 100.0 } else { -200.0 };
    }
    let out = routes(A)
        .peptide_dia(&lib.assays, &asked(2), &mut |_| true)
        .unwrap();
    let n = out.found.iter().filter(|f| !f.decoy && f.q <= 0.01).count();
    assert!(n <= 4, "{n}");
}

#[test]
fn what_one_run_finds_is_a_library_for_the_others() {
    let db = database();
    let runs = [A, B].map(|run| {
        routes(run)
            .peptide_dia_free(&db, &asked(2), &mut |_| true)
            .unwrap()
    });
    let both: Vec<_> = runs.iter().map(|(a, r)| (&a[..], r)).collect();
    let (lib, first) = First::of(&both, 0.01).unwrap();
    let out = routes(B)
        .peptide_dia(&lib.assays, &asked(2), &mut |_| true)
        .unwrap();
    let (right, wrong) = checked(&lib.assays, &out);
    assert!(right >= 200 && wrong <= 4, "{right} {wrong}");
    // the decoys of the first look count against the proteins, and no row says less than its first error rate
    let (mut rows, _) = together(&lib.assays, &[&out], 0.01);
    let before = rows.clone();
    let sequences = first.rates(&lib.assays, &mut rows);
    let decoys = sequences.iter().filter(|s| s.decoy).count();
    assert!(sequences.len() - decoys >= 200, "{}", sequences.len());
    assert!(sequences.iter().all(|s| !s.proteins.is_empty()));
    assert!(rows.iter().zip(&before).all(|(a, b)| a.q >= b.q));
}
