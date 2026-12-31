//! Tests of `union` on one aligned table with `datafile:<F>:feature_state` columns: a file is a series, the accepted states decide which rows are in it.

use crate::json::{parse, Value};

/// Four rows over files a, b, c: detected everywhere, detected then filled, forced (targeted) in one file only, a row seen in c alone.
const ALIGNED: &str = "id,mz,rt,rt_range:min,rt_range:max,charge,datafile:a:area,datafile:a:feature_state,datafile:b:area,datafile:b:feature_state,datafile:c:area,datafile:c:feature_state\n\
1,100,1.0,0.9,1.1,1,5,DETECTED,5,DETECTED,5,DETECTED\n\
2,110,2.0,1.9,2.1,1,5,DETECTED,3,FILLED,,UNKNOWN\n\
3,120,3.0,2.9,3.1,1,5,TARGETED,,UNKNOWN,,UNKNOWN\n\
4,130,4.0,3.9,4.1,1,,UNKNOWN,,UNKNOWN,5,DETECTED\n";

fn run(params: &str) -> Value {
    let t = crate::jsonb::write(&Value::Str(ALIGNED.to_string()));
    let req = format!("{{\"tables\":[{{\"name\":\"t\",\"text\":{t}}}],\"params\":{params}}}");
    parse(super::route(&req).unwrap().as_bytes()).unwrap()
}

fn count(v: &Value, key: &str) -> usize {
    v.get("counts").unwrap().get(key).unwrap().f64().unwrap() as usize
}

#[test]
fn the_default_takes_detected_and_filled_and_leaves_the_forced_cell_out() {
    let v = run("{}");
    assert_eq!((count(&v, "rows_in"), count(&v, "targets")), (6, 3));
    let names: Vec<&str> = v
        .get("series")
        .unwrap()
        .arr()
        .iter()
        .map(|s| s.get("name").unwrap().str().unwrap())
        .collect();
    assert_eq!(names, ["t:a", "t:b", "t:c"]);
    assert_eq!(
        v.get("params").unwrap().get("states").unwrap().str(),
        Some("detected,filled")
    );
    // every file says how many rows its states left out
    let a = v
        .get("choices")
        .unwrap()
        .arr()
        .iter()
        .find(|c| c.get("series").unwrap().str() == Some("t:a"))
        .unwrap();
    assert_eq!(a.get("what").unwrap().str(), Some("states_accepted"));
    assert_eq!(a.get("excluded_targeted").unwrap().f64(), Some(1.0));
    assert_eq!(a.get("excluded_unknown").unwrap().f64(), Some(1.0));
}

#[test]
fn the_states_parameter_changes_the_rows_and_a_bad_word_is_refused() {
    let v = run("{\"states\":\"detected,filled,targeted\"}");
    assert_eq!((count(&v, "rows_in"), count(&v, "targets")), (7, 4));
    let v = run("{\"states\":\"detected\"}");
    assert_eq!((count(&v, "rows_in"), count(&v, "targets")), (5, 3));
    let t = crate::jsonb::write(&Value::Str(ALIGNED.to_string()));
    let req = format!(
        "{{\"tables\":[{{\"name\":\"t\",\"text\":{t}}}],\"params\":{{\"states\":\"found\"}}}}"
    );
    assert_eq!(super::route(&req).unwrap_err().key, "err.union.param");
}

#[test]
fn a_table_without_state_columns_is_one_series_and_keeps_its_document_keys() {
    let t = crate::jsonb::write(&Value::Str("id,mz,rt\n1,100,1.0\n".to_string()));
    let req = format!("{{\"tables\":[{{\"name\":\"t\",\"text\":{t}}}],\"params\":{{}}}}");
    let v = parse(super::route(&req).unwrap().as_bytes()).unwrap();
    assert!(v.get("params").unwrap().get("states").is_none());
    assert_eq!(v.get("series").unwrap().arr().len(), 1);
}
