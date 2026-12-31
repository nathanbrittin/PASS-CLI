//! `statcmp::compare` on a table with cell states and no blank: a detected value is never noise, so a few strong rows at time 0 do not bury the products.

use crate::json::Value;
use crate::statcmp::{compare, CmpIn, CmpOpts};

const NAMES: [&str; 4] = ["t0", "t1", "t2", "t3"];

/// Invented: a parent that is the only row detected at time 0, three products that appear later and a row detected nowhere.
fn table() -> Vec<(&'static str, [f64; 4])> {
    vec![
        ("parent", [2.5e8, 2e8, 1e8, 4e7]),
        ("p1", [0.0, 2e7, 6e7, 1e8]),
        ("p2", [0.0, 3e7, 5e7, 8e7]),
        ("p3", [0.0, 2.5e7, 4e7, 6e7]),
        ("gone", [0.0, 0.0, 0.0, 0.0]),
    ]
}

fn run(data: &[(&str, [f64; 4])], names: &[&str], detected: bool) -> Value {
    let ids: Vec<String> = data.iter().map(|d| d.0.to_string()).collect();
    let matrix: Vec<Vec<f64>> = data.iter().map(|d| d.1.to_vec()).collect();
    let names: Vec<String> = names.iter().map(|s| s.to_string()).collect();
    let (mz, rt) = (vec![200.0; data.len()], vec![5.0; data.len()]);
    let inp = CmpIn {
        path: "t.mzfeat",
        sha256: "00",
        ids: &ids,
        mz: &mz,
        rt: &rt,
        matrix: &matrix,
        names: &names,
        meta: None,
    };
    let o = CmpOpts {
        ref_sel: "t0".into(),
        detected,
        ..CmpOpts::default()
    };
    compare(&inp, &o).ok().expect("compare")
}

fn class(doc: &Value, id: &str) -> String {
    let rows = doc.get("rows").map(Value::arr).unwrap_or(&[]);
    let r = rows
        .iter()
        .find(|r| r.get("id").and_then(Value::str) == Some(id))
        .expect("row");
    r.get("class")
        .and_then(Value::str)
        .unwrap_or("")
        .to_string()
}

fn origin(doc: &Value) -> String {
    doc.get("params")
        .and_then(|p| p.get("pseudocount_origin"))
        .and_then(Value::str)
        .unwrap_or("")
        .to_string()
}

#[test]
fn products_absent_at_time_zero_are_candidates_and_the_parent_falls() {
    let doc = run(&table(), &NAMES, true);
    assert_eq!(origin(&doc), "detected");
    assert_eq!(
        doc.get("params")
            .and_then(|p| p.get("pseudocount"))
            .and_then(Value::f64),
        Some(2e7)
    );
    let found: Vec<String> = ["p1", "p2", "p3"].iter().map(|i| class(&doc, i)).collect();
    assert_eq!(found, ["candidate"; 3]);
    assert_eq!(class(&doc, "parent"), "decreasing");
    assert_eq!(class(&doc, "gone"), "no_signal");
    assert!(doc
        .get("warnings")
        .map(Value::arr)
        .unwrap_or(&[])
        .is_empty());
}

#[test]
fn a_table_of_windows_keeps_the_median_of_the_time_zero_values() {
    let doc = run(&table(), &NAMES, false);
    assert_eq!(origin(&doc), "reference");
    assert_eq!(
        class(&doc, "p1"),
        "no_signal",
        "the median rule buries them: 3 x 2.5e8"
    );
}

#[test]
fn a_row_detected_at_time_zero_is_never_absent_from_the_reference() {
    let mut data = table();
    data.push(("weak", [2e7, 3e7, 5e7, 9e7]));
    let doc = run(&data, &NAMES, true);
    let weak = doc
        .get("rows")
        .map(Value::arr)
        .unwrap_or(&[])
        .iter()
        .find(|r| r.get("id").and_then(Value::str) == Some("weak"))
        .expect("row");
    assert_eq!(
        weak.get("absent_in_reference").and_then(Value::bool),
        Some(false)
    );
}

#[test]
fn a_reference_with_no_detected_value_is_a_warning() {
    let data: Vec<(&str, [f64; 4])> =
        vec![("a", [0.0, 5e7, 6e7, 7e7]), ("b", [0.0, 0.0, 3e7, 4e7])];
    let doc = run(&data, &NAMES, true);
    assert_eq!(origin(&doc), "detected");
    let w = doc.get("warnings").map(Value::arr).unwrap_or(&[]);
    assert_eq!(w.len(), 1);
    assert_eq!(
        w[0].get("key").and_then(Value::str),
        Some("warn.noDetectedReference")
    );
    assert_eq!(class(&doc, "a"), "candidate");
}
