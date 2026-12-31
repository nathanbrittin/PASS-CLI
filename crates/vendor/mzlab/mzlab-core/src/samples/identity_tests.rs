use super::*;
use crate::samples::{from_json, to_json};

#[test]
fn browser_route_keeps_request_order_and_rejects_bad_documents() {
    let a = Sample::new("first", "aa", 1);
    let b = Sample::new("second", "bb", 2);
    let targets = to_json(&[a.clone(), b.clone()]);
    let keys = to_json(std::slice::from_ref(&b));
    let run = |keys: &str| {
        super::super::route_all(
            "resolve_samples",
            &format!(r#"{{"keys":{keys},"targets":{targets}}}"#),
        )
    };
    assert_eq!(run(&keys).unwrap(), "[1]");
    let mut first = a;
    first.order = 3;
    assert_eq!(run(&to_json(&[b.clone(), first])).unwrap(), "[1,0]");
    assert!(run(&to_json(&[b.clone(), b])).is_err());
    assert!(run(r#"{"schema":"samples/1","samples":false}"#).is_err());
}

#[test]
fn study_keys_survive_reordering_and_renaming() {
    let mut a = Sample::new("first/raw", "aa", 1);
    assert!(!to_json(std::slice::from_ref(&a)).contains("injection_id"));
    a.experiment_id = "series A".into();
    a.phase_id = "light".into();
    a.condition_id = "control".into();
    a.reactor_id = "R".into();
    a.sample_id = "S".into();
    a.injection_id = "I".into();
    a.channel_id = "positive".into();
    a.sub = "left".into();
    a.set_time(Some(0.0), "h");
    let mut b = a.clone();
    b.order = 2;
    b.channel_id = "negative".into();
    b.file = "other/raw".into();
    b.set_time(None, "h");
    let doc = to_json(&[b.clone(), a.clone()]);
    let saved = from_json(doc.as_bytes()).unwrap();
    assert_eq!(saved, [a.clone(), b.clone()]);
    assert_eq!(doc, to_json(&saved));
    b.file = "renamed".into();
    b.sha256 = "AA".into();
    assert_eq!(resolve_samples(&[b, a], &saved).unwrap(), [1, 0]);
}

#[test]
fn conflicts_duplicates_and_ambiguous_names_are_atomic_errors() {
    let mut a = Sample::new("folder/a.raw", "aa", 1);
    a.injection_id = "first".into();
    let mut b = Sample::new("other/a.raw", "bb", 2);
    b.injection_id = "second".into();
    let rows = [a.clone(), b.clone()];
    let legacy = Sample::new("a.raw", "", 0);
    assert!(resolve_samples(&[a.clone(), legacy.clone()], &rows).is_err());
    assert_eq!(resolve_samples(&[legacy], &rows[..1]).unwrap(), [0]);
    assert!(resolve_samples(&[a.clone(), a.clone()], &rows).is_err());
    a.sha256 = b.sha256;
    assert!(resolve_samples(&[a], &rows).is_err());
}
