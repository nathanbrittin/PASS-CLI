//! The `states` member of an activity in `prov/1`: written for the steps that take a `states` parameter, in the order of the vocabulary, and nowhere else.

use super::states::{accepted, has, parse, words};
use super::*;

fn p(v: &str) -> Vec<(String, Value)> {
    vec![("states".to_string(), Value::Str(v.to_string()))]
}

#[test]
fn a_list_is_read_in_the_order_of_the_vocabulary() {
    let m = parse("na, forced,detected,forced").unwrap();
    assert_eq!(words(m).collect::<Vec<_>>(), ["detected", "forced", "na"]);
    assert!(has(m, "forced") && !has(m, "filled") && !has(m, "bogus"));
    assert_eq!(parse("fored"), Err("fored"));
    assert_eq!(parse(" , "), Err(""));
}

#[test]
fn the_default_is_the_old_behaviour_and_a_bad_list_falls_back_to_it() {
    let names = |m| words(m).collect::<Vec<_>>();
    assert_eq!(names(accepted("quant.curve", &[])), ["detected"]);
    assert_eq!(
        names(accepted("table.stats", &[])),
        ["detected", "forced", "filled", "absent", "na"]
    );
    assert_eq!(
        accepted("table.stats", &p("bogus")),
        accepted("table.stats", &[])
    );
    assert_eq!(
        names(accepted("table.stats", &p("forced,detected"))),
        ["detected", "forced"]
    );
    assert_eq!(accepted("table.kmd", &[]), 0);
    for step in ["table.pca", "table.compare"] {
        assert_eq!(accepted(step, &[]), accepted("table.stats", &[]));
        assert_eq!(
            names(accepted(step, &p("forced,detected"))),
            ["detected", "forced"]
        );
    }
}

#[test]
fn only_an_activity_with_states_writes_the_member() {
    let mut a = Activity {
        instance: "s".into(),
        step: "table.stats@1".into(),
        algorithm: None,
        preset: None,
        params: Vec::new(),
        params_sha256: "00".into(),
        estimates: Vec::new(),
        by_file: Vec::new(),
        origin: Vec::new(),
        files: Vec::new(),
        states: 0,
        used: Vec::new(),
        generated: Vec::new(),
        ms: 0.0,
        heap_peak_bytes: None,
        mem: None,
        warnings: Vec::new(),
        error: None,
        cached: false,
        references: Vec::new(),
    };
    let mut run = Run::default();
    run.activities.push(a.clone());
    let plain = prov_json(&Agent::default(), None, &run);
    assert!(!plain.contains("\"states\""));
    a.states = parse("detected,forced").unwrap();
    run.activities[0] = a;
    let with = prov_json(&Agent::default(), None, &run);
    assert!(with.contains(r#""params_sha256":"00","states":["detected","forced"],"used":[]"#));
}
