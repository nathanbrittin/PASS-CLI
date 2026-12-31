//! Reuse the exported limits without carrying any of the original window state.
use super::{
    table_text,
    tests::{rows, trace},
};

#[test]
fn exported_limits_replay_both_trace_edges() {
    let tr = trace(Some(321.0), None, "A", &[(0.0, 8000.0), (9.9867, 6000.0)]);
    let files = format!(r#"[{{"name":"edges","transitions":[{tr}]}}]"#);
    let integrate = |a: &str, b: &str| {
        let windows = format!(r#"[{{"file":0,"tr":0,"a":{a},"b":{b},"baseline":"zero"}}]"#);
        table_text(&files, &windows, false).unwrap()
    };
    for (a, b, start, end) in [
        ("-0.002", "0.252", "0", "0.2533"),
        ("9.732", "10", "9.7333", "9.9867"),
    ] {
        let csv = integrate(a, b);
        let row = &rows(&csv)[0];
        assert_eq!(row[3], if start == "0" { "0.000" } else { "9.987" });
        assert_eq!((row[5].as_str(), row[6].as_str()), (start, end));
        for col in [4, 7, 8] {
            assert!(row[col].parse::<f64>().unwrap() > 0.0, "{csv}");
        }
        assert_eq!(integrate(&row[5], &row[6]), csv);
    }
}
