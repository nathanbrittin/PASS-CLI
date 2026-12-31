#![allow(clippy::unwrap_used, clippy::indexing_slicing)]
use super::{check, check_files};
use crate::json::{self, Value};

fn doc(s: &str) -> (serde_json::Value, bool) {
    let (t, ok) = check(s.as_bytes()).unwrap();
    (serde_json::from_str(&t).unwrap(), ok)
}

#[test]
fn a_valid_layout_is_ok_and_keeps_the_names_it_was_made_on() {
    let (d, ok) = doc(
        r#"{"schema":"layout/1","name":"ten XICs","made_on":["a.mzML"],"panels":[{"type":"chrom","trace":"TIC","level":1},{"type":"xic","mz":"302.1","tol":"0.5 Da","rt_range":["1","2.5"],"row":0}]}"#,
    );
    assert!(ok);
    assert_eq!(d["panels"], 2);
    assert_eq!(d["made_on"][0], "a.mzML");
    assert_eq!(d["unknown"].as_array().unwrap().len(), 0);
}

#[test]
fn an_unknown_key_is_reported_and_never_fatal() {
    let (d, ok) =
        doc(r#"{"schema":"layout/1","future":1,"panels":[{"type":"spec","colour":"red"}]}"#);
    assert!(ok);
    assert_eq!(
        d["unknown"],
        serde_json::json!(["/future", "/panels/0/colour"])
    );
}

#[test]
fn a_wrong_type_is_a_problem_row_with_its_place() {
    let (d, ok) = doc(
        r#"{"schema":"layout/1","panels":[{"type":"xic","mz":302.1,"rt_range":["1"],"level":1.5},{"type":"pie"},{}]}"#,
    );
    assert!(!ok);
    let rows: Vec<(String, String)> = d["problems"]
        .as_array()
        .unwrap()
        .iter()
        .map(|p| {
            (
                p["key"].as_str().unwrap().into(),
                p["place"].as_str().unwrap().into(),
            )
        })
        .collect();
    assert!(rows.contains(&("layout.notText".into(), "/panels/0/mz".into())));
    assert!(rows.contains(&("layout.notPair".into(), "/panels/0/rt_range".into())));
    assert!(rows.contains(&("layout.notCount".into(), "/panels/0/level".into())));
    assert!(rows.contains(&("layout.badType".into(), "/panels/1/type".into())));
    assert!(rows.contains(&("layout.missing".into(), "/panels/2/type".into())));
}

#[test]
fn text_that_is_not_a_layout_is_an_error() {
    assert!(check(b"nope").is_err());
    assert!(check(br#"{"schema":"other/1"}"#).is_err());
    assert!(check(br#"{"panels":[]}"#).is_err());
}

#[test]
fn a_missing_panels_list_is_a_problem_and_an_empty_one_is_fine() {
    assert!(!doc(r#"{"schema":"layout/1"}"#).1);
    assert!(doc(r#"{"schema":"layout/1","panels":[]}"#).1);
}

fn channels(list: &str) -> (String, String) {
    (
        "a.mzML".into(),
        format!(r#"{{"schema":"channels/1","channels":[{list}]}}"#),
    )
}

#[test]
fn panels_the_file_lacks_are_skipped_with_a_reason() {
    let lay = br#"{"schema":"layout/1","panels":[{"type":"chrom","trace":"tic"},{"type":"chrom","trace":"x9"},{"type":"mrm"},{"type":"spec"},{"type":"map"}]}"#;
    let f = channels(
        r#"{"id":"tic","family":"tic","ms_level":0,"has_spectra":false},{"id":"ms1","family":"ms","ms_level":1,"has_spectra":true}"#,
    );
    let (t, ok) = check_files(lay, &[f]).unwrap();
    assert!(ok);
    let v = json::parse(t.as_bytes()).unwrap();
    let rows = v.get("files").unwrap().arr()[0]
        .get("panels")
        .unwrap()
        .arr();
    let why: Vec<_> = rows
        .iter()
        .map(|r| r.get("reason").and_then(Value::str).unwrap())
        .collect();
    assert_eq!(why, ["", "no_trace", "no_mrm", "", ""]);
}

#[test]
fn a_file_with_only_a_trace_has_no_spectra_or_map() {
    let lay = br#"{"schema":"layout/1","panels":[{"type":"xic"},{"type":"map"}]}"#;
    let f = channels(r#"{"id":"tic","family":"tic","ms_level":0,"has_spectra":false}"#);
    let t = check_files(lay, &[f]).unwrap().0;
    assert!(t.contains("no_spectra") && t.contains("no_full_scan"));
}

#[test]
fn no_data_file_means_no_files_key() {
    let t = check(br#"{"schema":"layout/1","panels":[]}"#).unwrap().0;
    assert!(!t.contains("files"));
}

#[test]
fn the_route_gives_the_text_of_the_command() {
    let lay = r#"{"schema":"layout/1","panels":[{"type":"mrm"}]}"#;
    let f = channels(r#"{"id":"tic","family":"tic","ms_level":0,"has_spectra":false}"#);
    let body =
        serde_json::json!({"layout": lay, "files": [{"name": f.0, "channels": f.1}]}).to_string();
    let want = check_files(lay.as_bytes(), &[f]).unwrap().0;
    assert_eq!(super::route(&body).unwrap(), want);
    assert_eq!(
        super::route(&serde_json::json!({"layout": lay}).to_string()).unwrap(),
        check(lay.as_bytes()).unwrap().0
    );
    assert_eq!(
        super::route("nope").unwrap_err().key,
        "err.layout.notLayout"
    );
}
