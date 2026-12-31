//! A group with the plan of the user: it runs as it is, loses only the files that are not there or failed, and keeps the sample list of the user.

use super::*;
use crate::flow::auto::{Facts, Options};
use crate::flow::batch::{Lost, Pass, Problem};
use crate::flow::{plan_json, Room};
use crate::json::parse as json;
use crate::step::registry_from_value;

fn registry() -> Vec<Step> {
    let lists = [
        include_str!("../../../../docs/schemi/steps-1.json"),
        include_str!("../../../../docs/schemi/steps-cli-1.json"),
    ];
    let read = |t: &&str| registry_from_value(&json(t.as_bytes()).unwrap()).unwrap();
    lists.iter().flat_map(read).collect()
}

fn batch(names: &[&str]) -> Batch {
    let one = |n: &&str| Facts {
        name: (*n).into(),
        sha256: sha256_hex(n.as_bytes()),
        bytes: Some(1_048_576),
        kind: "mzml".into(),
        acquisition: "full".into(),
        resolution: "lr".into(),
        polarity: vec![1],
        lc: "inst".into(),
        samples: 1,
        ..Facts::default()
    };
    let facts = names.iter().map(one).collect();
    Batch::new(facts, Options::default(), registry(), vec![]).unwrap()
}

/// The automatic plan with one step more, which reads the finished table and which no automatic plan has.
fn mine(b: &Batch) -> Plan {
    let mut p = b.now(0).unwrap().plan.clone();
    let mut extra = p.instance("csv").or(p.steps.last()).unwrap().clone();
    extra.id = "mine".into();
    p.steps.push(extra);
    p
}

fn doc(b: &Batch) -> String {
    let room = Room {
        budget_mb: 512.0,
        workers: 1,
    };
    b.json(room, &|_| true)
}

#[test]
fn the_plan_of_the_user_runs_as_it_is_and_the_document_says_so() {
    let mut b = batch(&["a.mzML", "b.mzML"]);
    let plan = mine(&b);
    assert!(!b.is_own(0) && !doc(&b).contains("own_plan"));
    b.use_plan(0, plan.clone(), None).unwrap();
    assert!(b.is_own(0) && doc(&b).contains(",\"own_plan\":true,\"state\":\"planned\""));
    assert_eq!(plan_json(&b.now(0).unwrap().plan), plan_json(&plan));
}

#[test]
fn a_failed_file_leaves_the_plan_of_the_user_and_the_other_steps_stay() {
    let mut b = batch(&["a.mzML", "b.mzML", "c.mzML"]);
    b.use_plan(0, mine(&b), None).unwrap();
    assert!(b.begin(0));
    let lost = Lost {
        file: "b.mzML".into(),
        step: "det".into(),
        error_key: "err.file.damaged".into(),
    };
    let pass = Pass {
        lost: vec![lost],
        ..Pass::default()
    };
    assert!(b.report(0, pass));
    let g = b.now(0).unwrap();
    assert_eq!(g.files, ["a.mzML", "c.mzML"]);
    assert!(g.plan.input("b.mzML").is_none() && g.plan.instance("mine").is_some());
    assert!(!plan_json(&g.plan).contains("b.mzML"));
    assert!(!g.samples_json.contains("b.mzML"));
    let list = g.plan.input("samples.json").unwrap();
    assert_eq!(list.sha256, sha256_hex(g.samples_json.as_bytes()));
}

#[test]
fn files_only_one_side_knows_are_left_out_and_never_planned_again() {
    let mut b = batch(&["a.mzML", "b.mzML", "new.mzML"]);
    let old = batch(&["a.mzML", "b.mzML", "gone.mzML"]);
    b.use_plan(0, mine(&old), None).unwrap();
    let g = b.now(0).unwrap();
    assert_eq!(g.files, ["a.mzML", "b.mzML"]);
    assert!(g.problems.is_empty(), "{:?}", g.problems);
    let text = plan_json(&g.plan);
    assert!(!text.contains("gone.mzML") && !text.contains("new.mzML"));
    let left = &b.auto.skipped[0];
    assert_eq!(
        (left.file.as_str(), left.reason),
        ("new.mzML", "not_in_plan")
    );

    let mut b = batch(&["x.mzML"]);
    b.use_plan(0, mine(&old), None).unwrap();
    assert!(!b.begin(0) && b.code() == 3);
    assert!(doc(&b).contains("err.flow.input.missing"));
}

#[test]
fn the_sample_list_of_the_user_gives_the_roles() {
    let mut b = batch(&["a.mzML", "b.mzML"]);
    let mut list = samples::from_json(b.now(0).unwrap().samples_json.as_bytes()).unwrap();
    list[1].kind = "blank".into();
    let text = samples::to_json(&list);
    b.use_plan(0, mine(&b), Some(text.clone())).unwrap();
    let g = b.now(0).unwrap();
    assert_eq!(g.roles[1].role, "blank");
    assert_eq!(
        g.plan.input("samples.json").unwrap().sha256,
        sha256_hex(text.as_bytes())
    );
}

#[test]
fn a_step_after_the_table_that_fails_keeps_the_table_only_in_the_plan_of_the_user() {
    let mut b = batch(&["a.mzML", "b.mzML"]);
    let last = b.now(0).unwrap().plan.steps.last().unwrap().id.clone();
    assert!(!b.extra(0, &last));
    b.use_plan(0, mine(&b), None).unwrap();
    assert!(b.extra(0, "mine") && !b.extra(0, "det"));
    b.begin(0);
    let mut pass = Pass::default();
    let problem = Problem {
        instance: "mine".into(),
        error_key: "err.cli.out".into(),
        params: Vec::new(),
    };
    b.failed(0, &mut pass, problem);
    assert!(!b.report(0, pass));
    let d = doc(&b);
    assert!(d.contains("\"state\":\"partial\"") && !d.contains("\"table\":null"));
}

#[test]
fn a_failed_file_leaves_the_conditions_of_the_plan_of_the_user() {
    let names = ["acid_1.mzML", "acid_2.mzML", "base_1.mzML", "blank_1.mzML"];
    let mut b = batch(&names);
    let plan = mine(&b);
    assert!(plan_json(&plan).contains("acid=acid_1.mzML,acid_2.mzML;base=base_1.mzML"));
    b.use_plan(0, plan, None).unwrap();
    assert!(b.begin(0));
    let lost = Lost {
        file: "acid_2.mzML".into(),
        step: "det".into(),
        error_key: "err.file.damaged".into(),
    };
    let pass = Pass {
        lost: vec![lost],
        ..Pass::default()
    };
    assert!(b.report(0, pass));
    let text = plan_json(&b.now(0).unwrap().plan);
    assert!(text.contains("acid=acid_1.mzML;base=base_1.mzML"), "{text}");
}
