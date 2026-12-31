//! A batch with the TP option whose own steps fail (the molecule is absent from the files): the group keeps its table and says what was not done.

use super::super::auto_tp::TpRequest;
use super::*;
use crate::flow::Room;
use crate::json::{parse, Value};
use crate::step::registry_from_value;

fn batch() -> Batch {
    let lists = [
        include_str!("../../../../docs/schemi/steps-1.json"),
        include_str!("../../../../docs/schemi/steps-cli-1.json"),
        include_str!("../../../../docs/schemi/steps-tabui-1.json"),
    ];
    let read = |t: &&str| registry_from_value(&parse(t.as_bytes()).unwrap()).unwrap();
    let fact = |name: &str| Facts {
        name: name.into(),
        sha256: crate::budget::sha256_hex(name.as_bytes()),
        kind: "mzml".into(),
        acquisition: "full".into(),
        resolution: "hr".into(),
        polarity: vec![1],
        lc: "inst".into(),
        samples: 1,
        ..Facts::default()
    };
    let opts = Options {
        tp: Some(TpRequest {
            query: "C10H12N2O2".into(),
            ..TpRequest::default()
        }),
        ..Options::default()
    };
    let facts = vec![fact("a.mzML"), fact("b.mzML")];
    Batch::new(facts, opts, lists.iter().flat_map(read).collect(), vec![]).unwrap()
}

fn problem(instance: &str, key: &str) -> Problem {
    Problem {
        instance: instance.into(),
        error_key: key.into(),
        params: vec![("mz".into(), "123.4".into())],
    }
}

fn absent() -> Problem {
    problem("tpl", "err.flow.link.parent")
}

fn group(b: &Batch) -> Value {
    let room = Room {
        budget_mb: 512.0,
        workers: 2,
    };
    let d = parse(b.json(room, &|_| true).as_bytes()).unwrap();
    d.get("groups").unwrap().arr()[0].clone()
}

fn text<'a>(v: &'a Value, path: &[&str]) -> Option<&'a str> {
    path.iter().try_fold(v, |v, k| v.get(k))?.str()
}

fn ended(whole: Vec<Problem>) -> (Batch, Value) {
    let mut b = batch();
    assert!(b.begin(0));
    let mut pass = Pass::default();
    for p in whole {
        b.failed(0, &mut pass, p);
    }
    assert!(!b.report(0, pass));
    let g = group(&b);
    (b, g)
}

#[test]
fn when_only_the_search_of_the_molecule_fails_the_table_stands() {
    let (b, g) = ended(vec![absent()]);
    assert_eq!(text(&g, &["state"]), Some("partial"));
    assert!(text(&g, &["table", "file"]).is_some());
    assert_eq!(text(&g, &["problem", "instance"]), Some("tpl"));
    assert_eq!(text(&g, &["problem", "params", "mz"]), Some("123.4"));
    assert_eq!(b.code(), 1);
    assert!(b.text().contains("not done: tpl err.flow.link.parent"));
}

#[test]
fn a_failure_of_the_table_still_ends_the_group_and_is_the_one_said() {
    let (_, g) = ended(vec![absent(), problem("csv", "err.cli.out")]);
    assert_eq!(text(&g, &["state"]), Some("failed"));
    assert_eq!(text(&g, &["table", "file"]), None);
    assert_eq!(text(&g, &["problem", "instance"]), Some("csv"));
    assert_eq!(text(&g, &["problem", "params", "mz"]), None);
}

#[test]
fn a_file_lost_together_with_the_search_still_runs_the_others_again() {
    let mut b = batch();
    b.begin(0);
    let lost = Lost {
        file: "b.mzML".into(),
        step: "idx".into(),
        error_key: "err.file.damaged".into(),
    };
    let first = Pass {
        lost: vec![lost],
        search: Some(absent()),
        ..Pass::default()
    };
    assert!(b.report(0, first));
    assert_eq!(b.now(0).unwrap().files, ["a.mzML"]);
    // the molecule is found in the files that are left: nothing more to say
    assert!(!b.report(0, Pass::default()));
    let g = group(&b);
    assert_eq!(text(&g, &["state"]), Some("partial"));
    assert!(g.get("problem").is_none());
}
