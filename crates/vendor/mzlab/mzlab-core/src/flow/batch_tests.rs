//! The batch without its I/O: which files go on after a failure, the states of the document, Cancel and a file that fails in two steps.

use super::*;
use crate::flow::Room;
use crate::json::{parse, Value};
use crate::step::registry_from_value;

const ROOM: Room = Room {
    budget_mb: 512.0,
    workers: 2,
};

/// The descriptors the presets use (`docs/schemi/steps*.json`): this crate does not hold them.
fn registry() -> Vec<Step> {
    let lists = [
        include_str!("../../../../docs/schemi/steps-1.json"),
        include_str!("../../../../docs/schemi/steps-cli-1.json"),
    ];
    let read = |t: &&str| registry_from_value(&parse(t.as_bytes()).unwrap()).unwrap();
    lists.iter().flat_map(read).collect()
}

fn file(name: &str, acquisition: &str) -> Facts {
    Facts {
        name: name.into(),
        sha256: crate::budget::sha256_hex(name.as_bytes()),
        bytes: Some(1_048_576),
        kind: "mzml".into(),
        acquisition: acquisition.into(),
        resolution: "lr".into(),
        polarity: vec![1],
        lc: "inst".into(),
        mixed: false,
        windows_ok: false,
        samples: 1,
        sample: String::new(),
        container: String::new(),
        lock_mass: String::new(),
        functions: String::new(),
        role: String::new(),
        time_min: None,
        polarity_from: String::new(),
        acquired: String::new(),
    }
}

fn batch(names: &[&str]) -> Batch {
    batch_of(names.iter().map(|n| file(n, "full")).collect())
}

fn batch_of(facts: Vec<Facts>) -> Batch {
    Batch::new(facts, Options::default(), registry(), vec![]).unwrap()
}

fn lost(file: &str, step: &str) -> Lost {
    Lost {
        file: file.into(),
        step: step.into(),
        error_key: "err.file.damaged".into(),
    }
}

fn doc(b: &Batch) -> Value {
    parse(b.json(ROOM, &|_| true).as_bytes()).unwrap()
}

fn text<'a>(v: &'a Value, path: &[&str]) -> &'a str {
    let at = path.iter().fold(v, |v, k| v.get(k).unwrap());
    at.str().unwrap_or("")
}

fn states(d: &Value) -> Vec<String> {
    let g = &d.get("groups").unwrap().arr()[0];
    let files = g.get("files").unwrap().arr();
    files
        .iter()
        .map(|f| text(f, &["state"]).to_string())
        .collect()
}

#[test]
fn a_file_that_fails_in_two_steps_is_one_lost_file_and_the_others_go_on() {
    let mut b = batch(&["a.mzML", "b.mzML"]);
    assert!(b.begin(0));
    // two failures, two files in the group: still one file left
    let pass = Pass {
        lost: vec![lost("b.mzML", "est"), lost("b.mzML", "det")],
        ..Pass::default()
    };
    assert!(b.report(0, pass));
    assert_eq!(b.now(0).unwrap().files, ["a.mzML"]);
    assert_eq!(b.now(0).unwrap().id, b.auto.groups[0].id);
    assert!(!b.report(0, Pass::default()));
    let d = doc(&b);
    assert_eq!(states(&d), ["done", "error"]);
    let g = &d.get("groups").unwrap().arr()[0];
    assert_eq!(text(g, &["state"]), "partial");
    assert_eq!(text(g, &["table", "rt_correction"]), "none: one file");
    assert_eq!(b.code(), 1);
    let then = g.get("retry").and_then(|r| r.get("then")).unwrap().arr();
    let then: Vec<&str> = then.iter().filter_map(Value::str).collect();
    assert_eq!(then, ["ali", "gap", "csv"]);
}

#[test]
fn every_file_lost_or_a_failure_of_the_whole_group_ends_it() {
    let mut b = batch(&["a.mzML"]);
    let pass = Pass {
        lost: vec![lost("a.mzML", "idx")],
        ..Pass::default()
    };
    assert!(!b.report(0, pass));
    assert_eq!(
        text(&doc(&b).get("groups").unwrap().arr()[0], &["state"]),
        "failed"
    );
    let mut b = batch(&["a.mzML", "b.mzML"]);
    let pass = Pass {
        whole: Some(("ali".into(), "error.featMemory".into())),
        ..Pass::default()
    };
    assert!(!b.report(0, pass));
    let d = doc(&b);
    assert_eq!(states(&d), ["not processed", "not processed"]);
    let g = &d.get("groups").unwrap().arr()[0];
    assert_eq!(text(g, &["problem", "instance"]), "ali");
}

#[test]
fn a_step_the_table_does_not_need_leaves_the_group_partial_with_its_table() {
    let fail = |step: &str| {
        let mut b = Batch::new(
            vec![Facts {
                resolution: "hr".into(),
                mixed: false,
                windows_ok: true,
                ..file("a.mzML", "dia")
            }],
            Options::default(),
            registry(),
            vec![],
        )
        .unwrap();
        let mut pass = Pass::default();
        let problem = Problem {
            instance: step.into(),
            error_key: "error.memoryBudget".into(),
            params: vec![("budget_mb".into(), "900".into())],
        };
        b.failed(0, &mut pass, problem);
        assert!(!b.report(0, pass));
        doc(&b).get("groups").unwrap().arr()[0].clone()
    };
    let g = fail("ms2");
    assert_eq!(text(&g, &["state"]), "partial");
    assert!(g.get("table").unwrap().get("csv").is_some());
    assert_eq!(text(&g, &["problem", "instance"]), "ms2");
    // the memory of this computer is not in the document
    assert!(!text(&g, &["problem", "error_key"]).is_empty());
    assert!(g.get("problem").unwrap().get("params").is_none());
    for step in ["det", "gap", "csv"] {
        assert_eq!(text(&fail(step), &["state"]), "failed", "{step}");
    }
}

/// Three samples of one file, as the CLI (its SHA-256) and the page (its name) give them, and a file of its own.
#[test]
fn the_size_of_a_file_with_more_samples_counts_once() {
    for page in [false, true] {
        let mut files: Vec<Facts> = ["x.wiff@1", "x.wiff@2", "x.wiff@3", "y.mzML"]
            .map(|n| file(n, "mrm"))
            .into();
        for f in &mut files[..3] {
            if page {
                f.container = "x.wiff".into();
            } else {
                f.sha256 = "ab".repeat(32);
            }
        }
        let d = doc(&batch_of(files));
        let g = &d.get("groups").unwrap().arr()[0];
        let mb = g.get("preflight").unwrap().get("input_mb");
        assert_eq!(mb.and_then(Value::f64), Some(2.0), "page: {page}");
    }
}

#[test]
fn before_the_start_the_files_are_planned_and_a_stop_leaves_them_not_processed() {
    let mut b = batch(&["a.mzML", "b.mzML"]);
    let d = doc(&b);
    assert_eq!((b.code(), states(&d)[0].as_str()), (0, "planned"));
    let g = &d.get("groups").unwrap().arr()[0];
    let pre = g.get("preflight").unwrap();
    let num = |k: &str| pre.get(k).and_then(Value::f64);
    assert_eq!(
        (num("input_mb"), num("budget_mb")),
        (Some(2.0), Some(512.0))
    );
    b.unreached(0);
    assert_eq!(
        (b.code(), states(&doc(&b))[0].as_str()),
        (9, "not processed")
    );
    // a stop in the middle, with a file that had already failed
    let mut b = batch(&["a.mzML", "b.mzML"]);
    let pass = Pass {
        lost: vec![lost("b.mzML", "idx")],
        stopped: true,
        ..Pass::default()
    };
    assert!(!b.report(0, pass));
    assert_eq!(states(&doc(&b)), ["not processed", "error"]);
}

#[test]
fn a_plan_that_fails_the_check_is_never_started() {
    let mrm = vec![file("m.mzML", "mrm")];
    let mut b = Batch::new(mrm, Options::default(), registry(), vec![]).unwrap();
    assert_eq!(b.begin(0), b.auto.groups[0].problems.is_empty());
    assert_eq!(
        b.code(),
        if b.auto.groups[0].problems.is_empty() {
            0
        } else {
            3
        }
    );
}
