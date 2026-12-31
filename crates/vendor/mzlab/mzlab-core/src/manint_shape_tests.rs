//! `shape` of a followed window (synthetic traces): the same peak later scores near 1, a peak with a shoulder clearly less, a window too narrow
//! for `SHAPE_MIN` points leaves the cell empty and says how many it had; the source row has no shape.

use super::super::tests::trace;
use super::super::*;
use super::SHAPE_MIN;

/// The `shape` and `shape_points` cells of each sample's row, by sample name.
fn shapes(files: &str, a: f64, b: f64) -> Vec<(String, String, String)> {
    let w = format!(r#"[{{"file":0,"tr":0,"a":{a},"b":{b},"follow":true}}]"#);
    let t = table_text(files, &w, false).unwrap();
    let head: Vec<&str> = t.lines().next().unwrap().split(',').collect();
    assert_eq!(&head[head.len() - 2..], ["shape", "shape_points"], "{t}");
    t.lines()
        .skip(1)
        .map(|l| {
            let c: Vec<&str> = l.split(',').collect();
            (
                c[1].to_string(),
                c[c.len() - 2].to_string(),
                c[c.len() - 1].to_string(),
            )
        })
        .collect()
}

fn files() -> String {
    let f = |name: &str, peaks: &[(f64, f64)]| {
        format!(
            "{{\"name\":\"{name}\",\"transitions\":[{}]}}",
            trace(Some(310.2), Some(150.1), "", peaks)
        )
    };
    format!(
        "[{},{},{}]",
        f("src.mzML", &[(3.0, 9e4)]),
        f("later.mzML", &[(3.04, 4e4)]),
        f("shoulder.mzML", &[(3.0, 9e4), (3.1, 7e4)])
    )
}

#[test]
fn the_same_peak_later_matches_and_a_shoulder_does_not() {
    let r = shapes(&files(), 2.85, 3.15);
    let of = |n: &str| r.iter().find(|x| x.0 == n).unwrap().clone();
    assert_eq!(
        (of("src").1, of("src").2),
        (String::new(), String::new()),
        "the source row has no shape: {r:?}"
    );
    let later: f64 = of("later").1.parse().unwrap();
    let shoulder: f64 = of("shoulder").1.parse().unwrap();
    assert!(later > 0.99, "{r:?}");
    assert!(shoulder < 0.95 && later - shoulder > 0.05, "{r:?}");
    assert!(
        of("later").2.parse::<usize>().unwrap() >= SHAPE_MIN,
        "{r:?}"
    );
}

#[test]
fn too_few_points_leave_the_shape_empty_with_the_count() {
    let r = shapes(&files(), 2.99, 3.03);
    let later = r.iter().find(|x| x.0 == "later").unwrap();
    assert_eq!(later.1, "", "{r:?}");
    let n: usize = later.2.parse().unwrap();
    assert!(n > 0 && n < SHAPE_MIN, "{r:?}");
}

#[test]
fn the_shifts_document_carries_the_shape() {
    let s = follow_text(&files(), r#"{"file":0,"tr":0,"a":2.85,"b":3.15}"#).unwrap();
    assert!(
        s.contains("\"shape\":0.9") || s.contains("\"shape\":1,"),
        "{s}"
    );
    assert!(s.contains("\"shape_points\":"), "{s}");
}

/// `cut_pct`, `origin` and `flag` of each sample for the window `a..b` drawn on the first one.
fn cuts(files: &str, a: f64, b: f64, more: &str) -> Vec<[String; 4]> {
    let w = format!(
        r#"{{"windows":[{{"file":0,"tr":0,"a":{a},"b":{b},"follow":true{more}}}],"columns":["state"]}}"#
    );
    let t = table_text(files, &w, true).unwrap();
    let head: Vec<&str> = t.lines().next().unwrap().split(',').collect();
    let at = |n: &str| head.iter().position(|h| *h == n).unwrap();
    t.lines()
        .skip(1)
        .map(|l| {
            let c: Vec<&str> = l.split(',').collect();
            assert_eq!(c.len(), head.len(), "{l}");
            ["sample", "origin", "flag", "cut_pct"].map(|n| c[at(n)].to_string())
        })
        .collect()
}

#[test]
fn a_window_that_a_drifted_peak_leaves_on_one_side_says_how_much_it_cuts() {
    let f = |name: &str, at: f64| {
        let t = trace(Some(310.2), None, "", &[(at, 9e4)]);
        format!("{{\"name\":\"{name}\",\"transitions\":[{t}]}}")
    };
    let all = format!("[{},{}]", f("src.mzML", 3.0), f("later.mzML", 3.08));
    let of = |a: f64, b: f64, more: &str| cuts(&all, a, b, more)[1].clone();
    // the line between the edges climbs the flank it cuts, so it takes more of the area away
    for (base, most) in [
        (r#","baseline":"zero""#, 40.0),
        (r#","baseline":"edges""#, 90.0),
    ] {
        let [name, origin, flag, pct] = of(2.87, 3.13, base);
        assert_eq!(
            (&*name, &*origin, &*flag),
            ("later", "applied", CUT_EDGE),
            "{base}"
        );
        let pct: f64 = pct.parse().unwrap();
        assert!((10.0..most).contains(&pct), "{base} {pct}");
    }
    // a wide window holds the peak in both places
    assert_eq!(of(2.6, 3.4, "")[1..], ["applied", "", ""]);
    // a peak outside the window moves it, so nothing is cut
    assert_eq!(of(2.96, 3.04, "")[1..], ["shifted", "", ""]);
    // a move the user refused is told too
    let kept = of(2.96, 3.04, r#","max_shift":0"#);
    assert_eq!((&*kept[1], &*kept[2]), ("too_far", CUT_EDGE));
}

#[test]
fn batch_identity_requires_explicit_mode_and_preserves_exact_masses() {
    let files = r#"[{"polarity":"positive","transitions":[
        {"q1":121,"intensity_unit":"counts"},
        {"q1":121,"q3":null,"intensity_unit":"counts"},
        {"q1":121.001,"q3":null,"intensity_unit":"counts"},
        {"q1":122,"q3":null,"unit":"counts"},
        {"q1":123,"q3":null,"ce":"bad","intensity_unit":"counts"}
    ]}]"#;
    let answer = follow_text(files, r#"{"batch_identity":true}"#).unwrap();
    let rows = parse(answer.as_bytes()).unwrap();
    let identity = |i| rows.at(i).unwrap().get("identity").unwrap();
    for i in [0, 3, 4] {
        assert!(identity(i).is_null());
    }
    assert_ne!(identity(1).get("transition"), identity(2).get("transition"));
    assert!(!identity(1).is_null() && !identity(2).is_null());
    assert!(follow_text(files, r#"{"batch_identity":false}"#).is_err());
}

#[test]
fn a_run_that_switches_polarity_takes_the_one_of_the_channel() {
    let answer = |file: &str, own: &str| {
        let files = format!(
            r#"[{{"polarity":"{file}","transitions":[{{"q1":121,"q3":77,{own}"intensity_unit":"counts"}}]}}]"#
        );
        let text = follow_text(&files, r#"{"batch_identity":true}"#).unwrap();
        let id = parse(text.as_bytes()).unwrap();
        let id = id.at(0).unwrap().get("identity").unwrap();
        id.get("polarity").and_then(Value::str).map(str::to_string)
    };
    let negative = r#""polarity":"negative","#;
    assert_eq!(answer("mixed", negative).as_deref(), Some("-"));
    assert_eq!(answer("negative", negative).as_deref(), Some("-"));
    assert_eq!(answer("positive", negative), None);
    assert_eq!(answer("mixed", ""), None);
}
