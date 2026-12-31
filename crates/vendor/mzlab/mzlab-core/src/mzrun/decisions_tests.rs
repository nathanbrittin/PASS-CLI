//! Tests of `decisions`: a session log, and the lines it refuses.

use super::decisions::decisions;
use crate::json::Value;

const LOG: &str = r#"{"actor":"user","op":"stat_pca","t":"T1"}
{"actor":"agent","after":"blank","before":"sample","op":"decision_role","t":"T2","target":"S01"}

{"kind":"param","target":"detect.ppm","before":5,"after":8,"actor":"user","note_sha256":"aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa"}
{"kind":"feature","target":"F7","before":null,"after":"keep"}"#;

#[test]
fn a_session_log_gives_the_decisions_in_order() {
    let (d, skipped) = decisions(LOG).unwrap();
    assert_eq!(skipped, 1);
    let text = crate::flow::value_text(&Value::Arr(d.clone()));
    assert!(text.starts_with(r#"[{"actor":"agent","after":"blank","before":"sample","kind":"role","seq":1,"target":"S01"}"#));
    assert_eq!(d.len(), 3);
    assert_eq!(d[2].get("seq").and_then(Value::f64), Some(3.0));
    assert!(d[2].get("actor").is_none(), "no actor stays none");
    // an array gives the same decisions as the lines
    let arr = format!(
        "[{}]",
        LOG.lines()
            .filter(|l| !l.is_empty())
            .collect::<Vec<_>>()
            .join(",")
    );
    assert_eq!(decisions(&arr).unwrap().0, d);
}

#[test]
fn a_bad_line_is_named() {
    let key = |t: &str| decisions(t).unwrap_err();
    let detail = |t: &str| {
        key(t)
            .params
            .iter()
            .find(|(k, _)| *k == "detail")
            .map(|(_, v)| v.clone())
            .unwrap_or_default()
    };
    assert_eq!(
        detail(r#"{"kind":"colour","target":"x","before":1,"after":2}"#),
        "kind"
    );
    assert_eq!(detail(r#"{"kind":"role","before":1,"after":2}"#), "target");
    assert_eq!(
        detail(r#"{"kind":"role","target":"x","after":2}"#),
        "before"
    );
    assert_eq!(
        detail(r#"{"kind":"role","target":"x","before":1,"after":2,"seq":4}"#),
        "seq"
    );
    assert_eq!(
        detail(r#"{"kind":"role","target":"x","before":1,"after":2,"input_sha256":"AB"}"#),
        "input_sha256"
    );
    assert_eq!(detail("{"), "not JSON");
    assert_eq!(detail("[1]"), "not an object");
    assert_eq!(
        key(r#"{"kind":"role","target":"x","before":1,"after":2,"actor":"robot"}"#).key,
        "err.oplog.actor"
    );
}
