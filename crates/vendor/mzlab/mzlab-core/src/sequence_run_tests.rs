use super::*;
use crate::json::parse;

fn seq(names: &[&str]) -> Sequence {
    let rows = names
        .iter()
        .map(|n| Row {
            raw_file: (*n).to_string(),
            injection_volume: 5.0,
            instrument_method: "C:\\methods\\grad_a.meth".to_string(),
            ..Row::default()
        })
        .collect();
    Sequence {
        rows,
        ..Sequence::default()
    }
}

fn doc(run: &str, inj: Option<f64>, method: Option<&str>) -> Value {
    let s = seq(&["blank_01", "std_10ppb", "sample_a", "sample_b", "blank_02"]);
    parse(run_order(&s, "batch.sld", run, inj, method).as_bytes()).unwrap()
}

fn int_of(v: &Value, k: &str) -> i64 {
    v.get(k).and_then(Value::f64).unwrap() as i64
}

#[test]
fn row_and_neighbours_of_a_run() {
    let v = doc("Sample_A.raw", Some(5.0), Some("grad_a.meth"));
    assert_eq!((int_of(&v, "position"), int_of(&v, "rows")), (3, 5));
    let around: Vec<_> = v
        .get("around")
        .unwrap()
        .arr()
        .iter()
        .map(|a| {
            let s = |k: &str| a.get(k).and_then(Value::str).unwrap().to_string();
            (s("where"), s("role"), int_of(a, "position"))
        })
        .collect();
    let row = |w: &str, r: &str, p: i64| (w.to_string(), r.to_string(), p);
    assert_eq!(
        around,
        vec![
            row("before", "blank", 1),
            row("before", "standard", 2),
            row("after", "blank", 5)
        ]
    );
    assert!(v.get("differences").unwrap().arr().is_empty());
}

#[test]
fn what_the_row_plans_differently_is_listed() {
    let v = doc("sample_b", Some(2.0), Some("grad_b.meth"));
    let keys: Vec<_> = v
        .get("differences")
        .unwrap()
        .arr()
        .iter()
        .map(|d| d.get("key").and_then(Value::str).unwrap())
        .collect();
    assert_eq!(keys, ["injection_uL", "method_file"]);
}

#[test]
fn a_run_outside_the_sequence_has_no_row() {
    let v = doc("other_run", None, None);
    assert_eq!(v.get("found"), Some(&Value::Bool(false)));
    assert!(v.get("position").is_none());
}

#[test]
fn the_concentration_of_a_series_is_no_standard() {
    let s = seq(&["blank_01", "drug_25ppm_t10", "drug_25ppm_ads"]);
    let doc = run_order(&s, "batch.sld", "drug_25ppm_t10", None, None);
    let v = parse(doc.as_bytes()).unwrap();
    let roles: Vec<_> = v
        .get("around")
        .unwrap()
        .arr()
        .iter()
        .map(|a| a.get("role").and_then(Value::str).unwrap())
        .collect();
    assert_eq!(roles, ["blank"]);
}
