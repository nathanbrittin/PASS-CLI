//! The lock-mass function and the resolution of a file that names no analyzer, on invented files.
use super::*;
use crate::idxread::LOCK;

#[path = "waters_fixture.rs"]
pub(crate) mod fixture;
use fixture::Waters;

const FILE: Waters = Waters {
    surveys: 60,
    every: 20,
    step: 0.013,
    energy: Some(6.0),
    reference: true,
    declared: false,
};

fn table(w: Waters) -> Table {
    let mut data = w.mzml();
    let n = data.len() as u64;
    read(&mut data, n).unwrap()
}

fn locked(t: &Table) -> usize {
    t.rows.iter().filter(|r| r.kind == Some(LOCK)).count()
}

#[test]
fn a_sparse_full_range_function_is_the_lock_mass() {
    let t = table(FILE);
    assert_eq!((t.rows.len(), locked(&t)), (63, 3));
    assert!(t
        .rows
        .iter()
        .all(|r| (r.kind == Some(LOCK)) == (r.level == 2)));
    // named also when the analyzer is declared: the two rules do not depend on each other
    assert_eq!(
        locked(&table(Waters {
            declared: true,
            ..FILE
        })),
        3
    );
}

#[test]
fn an_mse_function_that_alternates_with_the_survey_is_not_a_lock_mass() {
    for every in [1, 2, 5] {
        assert_eq!(
            locked(&table(Waters { every, ..FILE })),
            0,
            "one in {every}"
        );
    }
}

/// MSe scans thinned after the run (6 for 60 survey scans, spread over it): as sparse as a lock mass, but at a high energy and with the ions of the sample.
#[test]
fn a_thinned_mse_function_stays_ms2_and_each_proof_is_needed() {
    let mse = Waters {
        every: 10,
        energy: Some(30.0),
        reference: false,
        ..FILE
    };
    assert_eq!(locked(&table(mse)), 0);
    // one proof alone is a doubt: high energy, no energy written, or ions that change
    for (energy, reference) in [(Some(30.0), true), (None, true), (Some(6.0), false)] {
        let w = Waters {
            energy,
            reference,
            ..mse
        };
        assert_eq!(locked(&table(w)), 0, "{energy:?} {reference}");
    }
    // both proofs at the same density: the lock mass
    assert_eq!(locked(&table(Waters { every: 10, ..FILE })), 6);
}

#[test]
fn close_centroids_say_high_resolution_and_unit_centroids_stay_low() {
    let t = table(FILE);
    assert!(
        t.hr1
            && t.rows
                .iter()
                .filter(|r| r.level == 1)
                .all(|r| r.an == FROM_DATA)
    );
    let low = table(Waters { step: 0.4, ..FILE });
    assert!(!low.hr1 && low.rows.iter().all(|r| r.an == "?"));
}

#[test]
fn a_declared_analyzer_is_never_replaced() {
    let t = table(Waters {
        step: 0.4,
        declared: true,
        ..FILE
    });
    assert!(t.hr1 && t.rows.iter().all(|r| r.an == "TOFMS"));
}

#[test]
fn the_look_at_the_peaks_reads_only_a_few_scans() {
    struct Counting(Vec<u8>, u64);
    impl ReadAt for Counting {
        fn read_at(&mut self, off: u64, buf: &mut [u8]) -> Result<()> {
            self.1 += buf.len() as u64;
            self.0.read_at(off, buf)
        }
    }
    let bytes = |declared| {
        let data = Waters {
            surveys: 400,
            every: 0,
            declared,
            ..FILE
        }
        .mzml();
        let n = data.len() as u64;
        let mut c = Counting(data, 0);
        read(&mut c, n).unwrap();
        (c.1, n)
    };
    let ((plain, n), (looked, _)) = (bytes(true), bytes(false));
    assert!(
        looked - plain <= n * 13 / 400,
        "{looked} bytes against {plain}"
    );
}

fn six(w: Waters) -> Table {
    let mut data = w.six_functions();
    let n = data.len() as u64;
    read(&mut data, n).unwrap()
}

/// 240 turns of functions 1 to 5, with function 6 once every 20: 12 scans.
const SIX: Waters = Waters {
    surveys: 240,
    declared: true,
    ..FILE
};

#[test]
fn ms1_functions_that_take_turns_are_named_and_the_sparse_one_is_the_lock_mass() {
    let t = six(SIX);
    assert_eq!((t.rows.len(), locked(&t)), (240 * 5 + 12, 12));
    for r in &t.rows {
        let f = r.native.split(['=', ' ']).nth(1).unwrap();
        let name = if f == "2" {
            String::new()
        } else {
            format!("function {f} MS")
        };
        assert_eq!(*r.filter, name, "{}", r.native);
        assert_eq!((r.kind == Some(LOCK), r.level == 2), (f == "6", f == "2"));
    }
}

#[test]
fn a_sparse_ms1_function_that_follows_the_sample_is_not_the_lock_mass() {
    assert_eq!(
        locked(&six(Waters {
            reference: false,
            ..SIX
        })),
        0
    );
    // under 12 scans there is too little to look at
    assert_eq!(
        locked(&six(Waters {
            surveys: 200,
            ..SIX
        })),
        0
    );
}

#[test]
fn one_ms1_function_and_functions_in_turn_of_time_keep_the_empty_filter() {
    assert!(table(FILE).rows.iter().all(|r| r.filter.is_empty()));
    // function 3 starts when function 1 ends: one survey in two pieces
    let mut rows = six(SIX).rows;
    rows.retain(|r| r.native.starts_with("function=1 ") || r.native.starts_with("function=3 "));
    for r in &mut rows {
        r.filter = "".into();
        r.rt += if r.native.starts_with("function=3 ") {
            10.0
        } else {
            0.0
        };
    }
    super::undeclared::name_functions(&mut rows);
    assert!(rows.iter().all(|r| r.filter.is_empty()));
}
