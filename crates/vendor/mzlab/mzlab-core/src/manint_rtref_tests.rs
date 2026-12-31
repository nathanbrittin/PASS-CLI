//! The RT reference of the integrations table: the shift each sample's reference channel gives, the windows moved by it and the last column.

use super::*;
use crate::manint::table_text;

/// A channel of Q1 `q1` with a Gaussian peak at `apex` (min) over a small deterministic ripple, 0.01 min per point from 0 to 8 min.
fn channel(q1: f64, apex: f64) -> String {
    let (mut t, mut y) = (Vec::new(), Vec::new());
    for i in 0..800 {
        let x = i as f64 * 0.01;
        t.push(format!("{x:.2}"));
        let ripple = ((i * 7919) % 13) as f64;
        y.push(format!(
            "{:.1}",
            100.0 + ripple + 5000.0 * (-((x - apex) / 0.06).powi(2)).exp()
        ));
    }
    format!(
        "{{\"q1\":{q1},\"rt\":[{}],\"y\":[{}]}}",
        t.join(","),
        y.join(",")
    )
}

/// Two samples: the second runs `drift` min late (reference at 5 + drift, target at 3 + drift).
fn files(drift: f64) -> String {
    let s = |n: &str, d: f64| {
        format!(
            "{{\"name\":\"{n}.mzML\",\"transitions\":[{},{}]}}",
            channel(200.1, 3.0 + d),
            channel(300.2, 5.0 + d)
        )
    };
    format!("[{},{}]", s("a", 0.0), s("b", drift))
}

const WINDOWS: &str = r#"[{"file":0,"tr":0,"a":2.8,"b":3.2},{"file":1,"tr":0,"a":2.8,"b":3.2,"baseline":"line","line":[2.8,100,3.2,100],"noise":[1,2]}]"#;

#[test]
fn each_sample_moves_its_windows_by_its_reference_shift() {
    let f = files(0.3);
    let ev = evidence_text(&f, "300.2@5").unwrap();
    assert!(ev.contains("\"sample_id\":0,\"file\":\"a.mzML\",\"channel\":300.2,\"match_da\":0.5,\"rt_shift_min\":0,"), "{ev}");
    assert!(ev.contains("\"sample_id\":1,\"file\":\"b.mzML\",\"channel\":300.2,\"match_da\":0.5,\"rt_shift_min\":0.3,"), "{ev}");
    let w = windows_text(WINDOWS, &ev).unwrap();
    assert_eq!(
        w,
        r#"[{"file":0,"tr":0,"a":2.8,"b":3.2,"rt_ref_shifts":[0,0.3]},{"file":1,"tr":0,"a":3.1,"b":3.5,"baseline":"line","line":[3.1,100,3.5,100],"noise":[1.3,2.3],"rt_ref_shifts":[0,0.3]}]"#
    );
    let csv = column_text(&table_text(&f, &w, true).unwrap(), &ev).unwrap();
    let head: Vec<&str> = csv.lines().next().unwrap().split(',').collect();
    assert_eq!(head.last(), Some(&"rt_shift_min"));
    let rows: Vec<Vec<&str>> = csv
        .lines()
        .skip(1)
        .map(|l| l.split(',').collect())
        .collect();
    // both apexes found inside their windows, the second sample's row says its shift, the sum row none
    assert_eq!(rows[0][4], "3.000");
    assert_eq!(rows[1][4], "3.300");
    assert_eq!(rows[0].last(), Some(&"0"));
    assert_eq!(rows[1].last(), Some(&"0.3"));
    assert_eq!(rows[2][1], "sum");
    assert_eq!(rows[2].last(), Some(&""));
}

#[test]
fn the_object_shape_keeps_its_keys_and_an_unmoved_sample_keeps_its_window() {
    let ev = evidence_text(&files(0.0), "300.2@5").unwrap();
    let doc = r#"{"windows":[{"file":0,"tr":0,"a":2.8,"b":3.2}],"columns":["state"]}"#;
    assert_eq!(windows_text(doc, &ev).unwrap(), doc);
}

#[test]
fn a_sample_without_the_channel_or_a_search_too_narrow_moves_nothing() {
    let f = files(0.3);
    let ev = evidence_text(&f, "400@5").unwrap();
    assert!(ev.contains("\"channel\":null"), "{ev}");
    assert!(ev.contains("\"status\":\"not_found\""), "{ev}");
    assert_eq!(windows_text(WINDOWS, &ev).unwrap(), WINDOWS);
    let narrow = evidence_text(&f, "300.2@4:0.1").unwrap();
    assert!(!narrow.contains("\"status\":\"ok\""), "{narrow}");
}

#[test]
fn a_bad_spec_is_refused_by_its_key() {
    assert_eq!(
        evidence_text(&files(0.0), "300.2").unwrap_err().key,
        "err.rt.ref.spec"
    );
    assert_eq!(
        evidence_text(&files(0.0), "300.2@5:9").unwrap_err().key,
        "err.rt.ref.span"
    );
}

#[test]
fn a_quoted_label_does_not_move_the_sample_cell() {
    assert_eq!(field(r#"x,"a,b",3,"#, 2), "3");
    assert_eq!(field("x,y", 5), "");
}

#[test]
fn a_follow_window_reaches_each_sample_moved_by_the_difference_of_their_shifts() {
    // the window drawn on the first sample follows to the second, which runs 0.3 min late: the reference explains all of it
    let f = files(0.3);
    let ev = evidence_text(&f, "300.2@5").unwrap();
    let drawn = r#"{"windows":[{"file":0,"tr":0,"a":2.8,"b":3.2,"follow":true}],"max_shift":0.1}"#;
    let w = windows_text(drawn, &ev).unwrap();
    let csv = column_text(&table_text(&f, &w, false).unwrap(), &ev).unwrap();
    let rows: Vec<Vec<&str>> = csv
        .lines()
        .skip(1)
        .map(|l| l.split(',').collect())
        .collect();
    // apex, start, end, origin, shift_min, rt_shift_min (after the cut and shape columns): only what the reference did not explain is left, so max_shift 0.1 refuses nothing
    let pick = |r: &Vec<&str>| [r[4], r[6], r[7], r[13], r[16], r[20]].map(str::to_string);
    assert_eq!(
        pick(&rows[1]),
        ["3.300", "3.1", "3.5", "applied", "0.000", "0.3"].map(str::to_string)
    );
    // --shifts (`follow_text`) gives the same edges for the moved window
    let one = crate::json::parse(w.as_bytes()).unwrap();
    let mut o = crate::json::Out::default();
    crate::json::write_value(&mut o, &crate::manint::windows_list(&one).unwrap()[0]);
    let s = crate::manint::follow_text(&f, &o.0).unwrap();
    assert!(
        s.starts_with(r#"[{"file":1,"tr":0,"a":3.1,"b":3.5,"shift":0.3,"found_shift":0"#),
        "{s}"
    );
    // the same peak, only later: its shape matches the source's
    assert!(s.contains(r#""origin":"applied","shape":1,"#), "{s}");
    // without the reference the same window searches from the first sample's place and max_shift refuses the move
    let plain = table_text(&f, drawn, false).unwrap();
    let r1: Vec<&str> = plain.lines().nth(2).unwrap().split(',').collect();
    assert_eq!((r1[6], r1[13]), ("2.8", "too_far"));
}

#[test]
fn of_two_channels_at_one_m_z_the_one_measured_at_the_expected_time_is_the_reference() {
    // two isomers in scheduled windows, 1-4 and 6-10 min; the second runs 0.2 min late
    let tr = |a: usize, b: usize, apex: f64| {
        let t: Vec<f64> = (a * 100..b * 100).map(|i| i as f64 / 100.0).collect();
        let y: Vec<String> = t
            .iter()
            .map(|x| format!("{}", 1e5 * (-((x - apex) / 0.05).powi(2) / 2.0).exp()))
            .collect();
        let rt: Vec<String> = t.iter().map(|x| format!("{x}")).collect();
        format!(
            r#"{{"q1":301.1,"q3":120,"rt":[{}],"y":[{}]}}"#,
            rt.join(","),
            y.join(",")
        )
    };
    let f = format!(
        r#"[{{"name":"a.mzML","transitions":[{},{}]}}]"#,
        tr(1, 4, 2.5),
        tr(6, 10, 8.2)
    );
    let shift = |spec: &str| {
        let r = measure_all(&f, Spec::parse(spec).unwrap()).unwrap();
        (r[0].shift.status, r[0].shift.shift)
    };
    assert_eq!(shift("301.1@8"), ("ok", 0.2));
    assert_eq!(shift("301.1@2.5"), ("ok", 0.0));
    // no channel at that time: the first one says so, as before
    assert_eq!(shift("301.1@5"), ("not_found", 0.0));
}
