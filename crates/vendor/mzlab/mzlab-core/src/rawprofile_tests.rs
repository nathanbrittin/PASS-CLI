//! The shape classes of `raw profile` on hand-made series (one per class, with the threshold that decides each), the Spearman rho with ties, and
//! the route: series by role and `series`, order by time, the sigma and upper limit of the rows, the files not in `samples/1` and the refusals.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use super::*;

fn class(y: &[f64]) -> Class {
    let peak: Vec<bool> = y.iter().map(|v| *v > 0.0).collect();
    classify(
        &single(y, &peak),
        peak.iter().all(|p| *p),
        &Shape::default(),
    )
}

/// A point for each value.
fn single(y: &[f64], peak: &[bool]) -> Levels {
    let xs: Vec<f64> = (0..y.len()).map(|i| i as f64).collect();
    levels(&xs, y, peak, true)
}

#[test]
fn each_class_from_a_series_made_for_it() {
    assert_eq!(class(&[0.0, 0.0, 0.0]).shape, "absent");
    assert_eq!(class(&[0.0, 5.0, 0.0, 0.0, 7.0, 0.0]).shape, "sporadic");
    assert_eq!(class(&[100.0, 120.0, 110.0, 130.0]).shape, "flat");
    assert_eq!(class(&[0.0, 10.0, 40.0, 80.0, 100.0]).shape, "rise");
    let d = class(&[1000.0, 200.0, 40.0, 8.0]);
    assert_eq!(d.shape, "decay");
    assert_eq!(d.fold_per_step, Some(5.0));
    assert_eq!(class(&[0.0, 50.0, 100.0, 60.0, 10.0]).shape, "rise_fall");
    assert_eq!(class(&[100.0, 10.0, 90.0, 5.0, 100.0]).shape, "irregular");
}

#[test]
fn the_rule_names_the_values_and_thresholds() {
    let c = class(&[0.0, 10.0, 40.0, 80.0, 100.0]);
    assert_eq!(
        c.rule,
        "peak at 4 of 5 points; rho 1 >= rho_min 0.8; last 1 of max >= 1 - end_frac 0.8 -> rise"
    );
    assert_eq!(c.rho, Some(1.0));
    // a stricter flat ratio turns the flat series into an irregular one, with the number shown
    let s = Shape {
        flat_ratio: 1.2,
        ..Shape::default()
    };
    let y = [100.0, 130.0, 110.0, 120.0];
    let c = classify(&single(&y, &[true; 4]), true, &s);
    assert_ne!(c.shape, "flat");
    assert!(c.rule.contains("max/min 1.3"), "{}", c.rule);
    // two consecutive peaks are never sporadic
    assert_ne!(
        class(&[0.0, 0.0, 0.0, 5.0, 6.0, 0.0, 0.0]).shape,
        "sporadic"
    );
}

#[test]
fn spearman_uses_average_ranks() {
    assert_eq!(spearman(&[1.0, 2.0]), None);
    assert_eq!(spearman(&[3.0, 3.0, 3.0]), None);
    assert_eq!(spearman(&[3.0, 2.0, 1.0]), Some(-1.0));
    let r = spearman(&[0.0, 0.0, 1.0, 2.0]).unwrap();
    assert!((r - 0.9486832980505138).abs() < 1e-12, "{r}");
}

fn answer(verdict: &str, area: f64) -> String {
    format!(
        r#"{{"ms_level":1,"scan_time_s":0.6,"ion_quantum":{{"cps":200}},"rows":[{{"mz":250,"verdict":"{verdict}","area":{area},"height":{h},"counts_sigma":2.5,"ul_alpha":0.05,"ul_area":{ul}}}]}}"#,
        h = area / 10.0,
        ul = if verdict == "nothing" { "36.4" } else { "null" }
    )
}

/// Series A at 1, 2 and 3 h and three washes without a time, written by `samples::to_json` (the document `sample table` writes).
fn samples_doc() -> String {
    let mut cs = Vec::new();
    for (i, (f, t)) in [
        ("A2.mzML", Some(2.0)),
        ("A1.mzML", Some(1.0)),
        ("A3.mzML", Some(3.0)),
        ("W1.mzML", None),
        ("W2.mzML", None),
        ("W3.mzML", None),
    ]
    .iter()
    .enumerate()
    {
        let mut c = Sample::new(f, "", i as u32 + 1);
        if t.is_some() {
            c.series = "A".into();
            c.set_time(*t, "h");
        } else {
            c.kind = "blank".into();
            c.blank_kind = Some("wash".into());
        }
        cs.push(c);
    }
    crate::samples::to_json(&cs)
}

fn route(query: &str, files: &[(&str, &str, f64)]) -> Result<String> {
    let a: Vec<String> = files
        .iter()
        .map(|(f, v, x)| format!(r#"{{"file":"{f}","answer":{}}}"#, answer(v, *x)))
        .collect();
    route_json(&format!("[{}]", a.join(",")), &samples_doc(), query)
}

#[test]
fn the_route_orders_by_time_and_keeps_washes_apart() {
    let files = [
        ("A3.mzML", "peak", 900.0),
        ("A1.mzML", "nothing", 0.0),
        ("A2.mzML", "peak", 500.0),
        ("W1.mzML", "peak", 1000.0),
        ("W2.mzML", "peak", 200.0),
        ("W3.mzML", "peak", 40.0),
        ("X.mzML", "peak", 1.0),
    ];
    let v = parse(route("", &files).unwrap().as_bytes()).unwrap();
    assert_eq!(v.get("schema").unwrap().str(), Some(SCHEMA));
    let rows = v.get("rows").unwrap().arr();
    let names: Vec<&str> = rows
        .iter()
        .map(|r| r.get("file").unwrap().str().unwrap())
        .collect();
    assert_eq!(
        names,
        ["A1.mzML", "A2.mzML", "A3.mzML", "W1.mzML", "W2.mzML", "W3.mzML"]
    );
    // sigma = counts_sigma x quantum x scan time; the upper limit only on a nothing row
    assert_eq!(rows[1].get("sigma").unwrap().f64(), Some(300.0));
    assert_eq!(rows[0].get("ul").unwrap().f64(), Some(36.4));
    assert!(rows[1].get("ul").unwrap().is_null());
    let s = v.get("series").unwrap().arr();
    assert_eq!(s[0].get("shape").unwrap().str(), Some("rise"));
    assert_eq!(s[0].get("x").unwrap().str(), Some("time_min"));
    assert_eq!(s[1].get("role").unwrap().str(), Some("wash"));
    assert_eq!(s[1].get("x").unwrap().str(), Some("injection_order"));
    assert_eq!(s[1].get("shape").unwrap().str(), Some("decay"));
    assert_eq!(s[1].get("fold_per_step").unwrap().f64(), Some(5.0));
    let w = v.get("warnings").unwrap().arr();
    assert_eq!(
        w[0].get("key").unwrap().str(),
        Some("warn.raw.profile.notInSamples")
    );
    // height: the same order, no sigma and no upper limit
    let h = parse(route("quantity=height", &files).unwrap().as_bytes()).unwrap();
    assert_eq!(h.get("quantity").unwrap().str(), Some("height"));
    assert!(h.get("rows").unwrap().arr()[1]
        .get("sigma")
        .unwrap()
        .is_null());
}

/// The document of `(file, sha256, time)` samples of series B and the profile of `(file, sha256, area)` answers.
fn timed(samples: &[(&str, &str, f64)], files: &[(&str, &str, f64)]) -> Value {
    let cs: Vec<Sample> = samples
        .iter()
        .enumerate()
        .map(|(i, (f, h, t))| {
            let mut c = Sample::new(f, h, i as u32 + 1);
            c.series = "B".into();
            c.set_time(Some(*t), "min");
            c
        })
        .collect();
    let a: Vec<String> = files
        .iter()
        .map(|(f, h, x)| {
            let sha = if h.is_empty() {
                String::new()
            } else {
                format!(r#""sha256":"{h}","#)
            };
            format!(r#"{{"file":"{f}",{sha}"answer":{}}}"#, answer("peak", *x))
        })
        .collect();
    let doc = route_json(
        &format!("[{}]", a.join(",")),
        &crate::samples::to_json(&cs),
        "",
    );
    parse(doc.unwrap().as_bytes()).unwrap()
}

/// Two replicates at each time: the fold is that from one time to the next, not from one replicate to the other (0.99 before).
#[test]
fn replicates_of_one_time_are_one_point() {
    let y = [
        ("a", 0.0, 1010.0),
        ("b", 0.0, 990.0),
        ("c", 10.0, 490.0),
        ("d", 10.0, 510.0),
        ("e", 20.0, 252.0),
        ("f", 20.0, 248.0),
    ];
    let v = timed(
        &y.map(|(f, t, _)| (f, "", t)),
        &y.map(|(f, _, a)| (f, "", a)),
    );
    let s = &v.get("series").unwrap().arr()[0];
    let n = |k: &str| s.get(k).unwrap().f64();
    assert_eq!(s.get("shape").unwrap().str(), Some("decay"));
    assert_eq!(n("fold_per_step"), Some(2.0));
    assert_eq!(n("rho"), Some(-1.0));
    assert_eq!((n("max"), n("max_at")), (Some(1000.0), Some(0.0)));
    assert_eq!(n("last_frac"), Some(0.25));
    assert_eq!((n("n"), n("n_peak")), (Some(6.0), Some(6.0)));
    assert_eq!(s.get("x_values").unwrap().arr().len(), 6);
    let rule = s.get("shape_rule").unwrap().str().unwrap();
    assert!(rule.starts_with("peak at 3 of 3 points"), "{rule}");
}

fn times(v: &Value) -> Vec<(Option<f64>, Option<f64>)> {
    v.get("rows")
        .unwrap()
        .arr()
        .iter()
        .map(|r| (r.get("time").unwrap().f64(), r.get("value").unwrap().f64()))
        .collect()
}

/// Two files of one name in different folders: each has its own time by SHA-256; without one, neither gets the time of the other.
#[test]
fn two_files_of_one_name_never_share_a_time() {
    let samples = [("B.mzML", "aa", 0.0), ("B.mzML", "bb", 60.0)];
    let v = timed(&samples, &[("B.mzML", "bb", 50.0), ("B.mzML", "aa", 500.0)]);
    assert_eq!(
        times(&v),
        [(Some(0.0), Some(500.0)), (Some(60.0), Some(50.0))]
    );
    let v = timed(&samples, &[("B.mzML", "", 50.0), ("B.mzML", "", 500.0)]);
    assert_eq!(times(&v), []);
    let w = v.get("warnings").unwrap().arr();
    assert_eq!(w.len(), 2);
    assert_eq!(
        w[0].get("key").unwrap().str(),
        Some("warn.raw.profile.sameName")
    );
    // one sample, two files of its name: the one with its bytes has it, the other is not in the document
    let v = timed(
        &samples[..1],
        &[("B.mzML", "bb", 50.0), ("B.mzML", "aa", 500.0)],
    );
    assert_eq!(times(&v), [(Some(0.0), Some(500.0))]);
    // a file written again since (other bytes) is still found by its name
    let v = timed(&samples[..1], &[("d/B.mzML", "cc", 7.0)]);
    assert_eq!(times(&v), [(Some(0.0), Some(7.0))]);
}

#[test]
fn the_route_refuses_bad_values_and_several_masses() {
    for q in [
        "quantity=volume",
        "rho_min=0",
        "rho_min=1.5",
        "end_frac=1",
        "inner_frac=0",
        "flat_ratio=0.9",
    ] {
        assert_eq!(
            route(q, &[]).unwrap_err().key,
            "err.raw.profile.param",
            "{q}"
        );
    }
    let two = r#"[{"file":"A1.mzML","answer":{"rows":[{"verdict":"peak"},{"verdict":"peak"}]}}]"#;
    assert_eq!(
        route_json(two, &samples_doc(), "").unwrap_err().key,
        "err.raw.profile.oneMass"
    );
    assert!(route_json("[]", "{}", "").is_err());
}

#[test]
fn the_sigma_of_scans_filled_for_different_times_follows_the_area_of_their_ions() {
    let sigma = |net: &str| {
        let a = answer("peak", 500.0)
            .replace(r#""cps":200"#, r#""cps":200,"fill_ref_ms":20"#)
            .replace(
                r#""counts_sigma""#,
                &format!(r#""counts_net":{net},"counts_sigma""#),
            );
        let q = format!(r#"[{{"file":"A1.mzML","answer":{a}}}]"#);
        let v = parse(route_json(&q, &samples_doc(), "").unwrap().as_bytes()).unwrap();
        v.get("rows").unwrap().arr()[0].get("sigma").unwrap().f64()
    };
    // 500 of area in 10 ions: 50 each
    assert_eq!(sigma("10"), Some(125.0));
    assert_eq!(sigma("0"), None);
}
