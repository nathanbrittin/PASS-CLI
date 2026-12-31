//! The answer and its tables on the invented runs of `tests/data/pepdia`.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use super::super::run_tests::{routes, A, B, FASTA, LIBRARY};
use super::*;
use crate::json::{parse, Value};

fn asked(q: &str, known: &[u8], runs: usize) -> Result<String> {
    let mut all: Vec<_> = [("a.mzML", A), ("b, second.mzML", B)][..runs]
        .iter()
        .map(|(name, bytes)| Run {
            name: (*name).into(),
            routes: routes(bytes),
        })
        .collect();
    let known = Proteins {
        name: "known",
        bytes: known,
    };
    let mut last = 0.0;
    let mut step = |d: f64| {
        assert!((last..=1.0 + 1e-9).contains(&d), "{last} {d}");
        last = d;
        true
    };
    extraction(&mut all, &Query::parse(q), &known, 2, &mut step)
}

fn rows(v: &Value) -> usize {
    v.get("precursors").unwrap().arr().len()
}

#[test]
fn two_runs_and_a_library() {
    let text = asked("", LIBRARY, 2).unwrap();
    let doc = parse(text.as_bytes()).unwrap();
    assert_eq!(doc.get("schema").unwrap().str(), Some("peptide-dia/1"));
    assert_eq!(doc.get("runs").unwrap().arr().len(), 2);
    let n = rows(&doc);
    assert!(n >= 216, "{n}");
    // the table is the one of the command, and has a line for each precursor
    let csv = asked("format=csv", LIBRARY, 2).unwrap();
    assert_eq!(csv, table::csv(&text, "precursors").unwrap());
    assert_eq!(csv.lines().count(), n + 1);
    let head = csv.lines().next().unwrap();
    assert!(head.ends_with(",a.mzML,\"b, second.mzML\""), "{head}");
    let runs = table::csv(&text, "runs").unwrap();
    assert!(runs.lines().count() > 2 * n - n / 5);
    // four scans a turn, a turn every 0.1 minutes: the number of the scan says its time
    for r in
        (doc.get("precursors").unwrap().arr().iter()).flat_map(|p| p.get("runs").unwrap().arr())
    {
        let Some(scan) = r.get("scan").and_then(Value::f64) else {
            continue;
        };
        let rt = r.get("rt").unwrap().f64().unwrap();
        assert!((rt - (scan - 1.0) * 0.025).abs() < 1e-3, "{scan} {rt}");
    }
}

#[test]
fn what_a_fasta_file_gives_is_a_library_again() {
    for runs in [1, 2] {
        let text = asked("variable=none", FASTA, runs).unwrap();
        let doc = parse(text.as_bytes()).unwrap();
        let kind = doc.get("source").unwrap().get("kind").unwrap();
        assert_eq!(kind.str(), Some("fasta"));
        let n = rows(&doc);
        assert!(n >= 200, "{n}");
        let saved = table::csv(&text, "library").unwrap();
        let again = Library::read(saved.as_bytes()).unwrap();
        assert_eq!((again.assays.len(), again.left.len()), (n, 0));
    }
}

#[test]
fn an_odd_request_is_refused() {
    for (q, name) in [
        ("frag=0.5Da", "frag"),
        ("q=0.5", "q"),
        ("format=csv&table=odd", "table"),
        ("enzyme=trypsin", "enzyme"),
    ] {
        let e = asked(q, LIBRARY, 1).unwrap_err();
        assert_eq!(e.key, "err.request.badValue", "{q}");
        assert!(format!("{e:?}").contains(name), "{q} {e:?}");
    }
}
