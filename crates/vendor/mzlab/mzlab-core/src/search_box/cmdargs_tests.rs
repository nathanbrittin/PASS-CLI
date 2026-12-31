//! Commands with arguments typed in the search box: invented cases.
use super::*;

fn ask(text: &str, extra: &str) -> Value {
    let body = format!(r#"{{"text":{}{extra}}}"#, quote(text));
    parse(route(&body).unwrap().as_bytes()).unwrap()
}
fn rows(v: &Value) -> Vec<&Value> {
    v.get("groups")
        .unwrap()
        .arr()
        .iter()
        .flat_map(|g| g.get("rows").unwrap().arr())
        .collect()
}
const SCANS: &str = r#","contam":[],"scans":true"#;

fn action(text: &str) -> (String, Value) {
    let v = ask(text, SCANS);
    let r = rows(&v);
    assert_eq!(r.len(), 1, "{text}");
    let a = r[0].get("action").unwrap();
    (
        a.get("verb").and_then(Value::str).unwrap().to_string(),
        a.get("args").unwrap().clone(),
    )
}
fn num(a: &Value, k: &str) -> f64 {
    a.get(k).and_then(Value::f64).unwrap_or(f64::NAN)
}

#[test]
fn a_spectrum_at_a_time_or_averaged_over_a_range() {
    let (verb, a) = action("spectrum 4.2");
    assert_eq!(verb, "cmd_spec");
    assert_eq!((num(&a, "rt0"), num(&a, "rt1")), (4.2, 4.2));
    for q in ["spectrum 4.1-4.3", "Spectrum 4.1 - 4.3", "spectrum 4.1–4.3"] {
        let (verb, a) = action(q);
        assert_eq!(verb, "cmd_spec", "{q}");
        assert_eq!((num(&a, "rt0"), num(&a, "rt1")), (4.1, 4.3), "{q}");
    }
}

#[test]
fn a_map_limited_to_an_mz_range() {
    let (verb, a) = action("map 250-400");
    assert_eq!(verb, "cmd_map");
    assert_eq!((num(&a, "mz0"), num(&a, "mz1")), (250.0, 400.0));
}

#[test]
fn three_d_opens_the_3d_map_with_no_arguments() {
    for q in ["3d", "3D", "3 d"] {
        let (verb, a) = action(q);
        assert_eq!(verb, "cmd_3d", "{q}");
        assert!(a.get("mz0").is_none(), "{q}");
    }
}

#[test]
fn export_presets_carry_the_chosen_format() {
    let (verb, a) = action("export table csv");
    assert_eq!(verb, "cmd_export");
    assert_eq!(a.get("what").and_then(Value::str), Some("table"));
    assert_eq!(a.get("format").and_then(Value::str), Some("csv"));
    let (verb, a) = action("Export MzML");
    assert_eq!(verb, "cmd_export");
    assert_eq!(a.get("what").and_then(Value::str), Some("mzml"));
}

#[test]
fn zoom_on_rt_or_mz() {
    let (verb, a) = action("zoom rt 3-5");
    assert_eq!(verb, "cmd_zoom");
    assert_eq!(a.get("axis").and_then(Value::str), Some("rt"));
    assert_eq!((num(&a, "a"), num(&a, "b")), (3.0, 5.0));
    let (_, a) = action("zoom mz 300-310.5");
    assert_eq!(a.get("axis").and_then(Value::str), Some("mz"));
    assert_eq!((num(&a, "a"), num(&a, "b")), (300.0, 310.5));
}

#[test]
fn nothing_runs_on_a_guess() {
    // reversed or empty ranges, a missing axis, and no scan files: no command row
    for q in [
        "spectrum 4.3-4.1",
        "map 400-250",
        "map 300-300",
        "zoom 3-5",
        "zoom rt 5-3",
        "zoom x 3-5",
        "3d 4",
        "export table",
        "export table xlsx",
        "export mzml csv",
        "2d",
    ] {
        let v = ask(q, SCANS);
        assert!(
            rows(&v).iter().all(|r| {
                !matches!(
                    r.get("action")
                        .and_then(|a| a.get("verb"))
                        .and_then(Value::str),
                    Some("cmd_spec" | "cmd_map" | "cmd_zoom" | "cmd_3d" | "cmd_export")
                )
            }),
            "{q}"
        );
    }
    let v = ask("spectrum 4.2", r#","contam":[]"#);
    assert!(rows(&v).iter().all(|r| r
        .get("action")
        .and_then(|a| a.get("verb"))
        .and_then(Value::str)
        != Some("cmd_spec")));
}
