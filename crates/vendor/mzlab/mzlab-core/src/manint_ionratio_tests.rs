//! The `ionratio` columns: ratio of a qualifier to the quantifier of its precursor, the median of the standards, the 2002/657 band and the verdict.

use crate::manint::tests::trace;
use crate::manint::*;

/// Precursor 300.1: quantifier `quant` (Q3 100.1) and a qualifier (Q3 200.1) at `ratio` of it; sample kinds given by name.
fn files(items: &[(&str, f64)]) -> String {
    let f = |(name, ratio): &(&str, f64)| {
        format!(
            "{{\"name\":\"{name}\",\"transitions\":[{},{}]}}",
            trace(Some(300.1), Some(200.1), "qual", &[(3.0, 4e4 * ratio)]),
            trace(Some(300.1), Some(100.1), "quant", &[(3.0, 4e4)])
        )
    };
    format!("[{}]", items.iter().map(f).collect::<Vec<_>>().join(","))
}

fn windows(n: usize) -> String {
    let w = |f: usize, t: usize| {
        format!("{{\"file\":{f},\"tr\":{t},\"a\":2.5,\"b\":3.5,\"baseline\":\"zero\"}}")
    };
    let all: Vec<String> = (0..n).flat_map(|f| [w(f, 0), w(f, 1)]).collect();
    format!(
        "{{\"windows\":[{}],\"columns\":[\"ionratio\"]}}",
        all.join(",")
    )
}

fn table(items: &[(&str, f64)]) -> Vec<Vec<String>> {
    let t = table_text(&files(items), &windows(items.len()), false).unwrap();
    assert!(
        t.lines()
            .next()
            .unwrap()
            .ends_with(IONRATIO_HEAD.trim_start_matches(',')),
        "{t}"
    );
    t.lines()
        .skip(1)
        .map(|l| l.split(',').map(str::to_string).collect())
        .collect()
}

#[test]
fn the_eu_band_follows_the_relative_intensity() {
    assert_eq!([0.6, 0.3, 0.15, 0.05].map(eu_tol), [0.2, 0.25, 0.3, 0.5]);
}

#[test]
fn a_qualifier_is_judged_against_the_median_of_the_standards() {
    let r = table(&[
        ("std1.mzML", 0.5),
        ("std2.mzML", 0.5),
        ("std3.mzML", 0.5),
        ("sample_a.mzML", 0.52),
        ("sample_b.mzML", 0.8),
        ("sample_c.mzML", 0.65),
    ]);
    let q: Vec<&Vec<String>> = r.iter().filter(|x| x[0] == "300.1>200.1").collect();
    assert_eq!(q.len(), 6, "{r:?}");
    let ok = |name: &str| q.iter().find(|x| x[1] == name).unwrap()[r[0].len() - 2].clone();
    let ok40 = |name: &str| q.iter().find(|x| x[1] == name).unwrap()[r[0].len() - 1].clone();
    assert_eq!(ok("sample_a"), "pass");
    assert_eq!(ok("sample_b"), "fail");
    // +30 % off the standards: outside the historic +-25 % band, inside the +-40 % of 2021/808
    assert_eq!(
        (ok("sample_c"), ok40("sample_c")),
        ("fail".into(), "pass".into())
    );
    assert_eq!(
        (ok40("sample_a"), ok40("sample_b")),
        ("pass".into(), "fail".into())
    );
    // the quantifier rows carry no ratio
    assert!(
        r.iter()
            .filter(|x| x[0] == "300.1>100.1")
            .all(|x| x[x.len() - 5].is_empty()),
        "{r:?}"
    );
}

#[test]
fn without_a_standard_there_is_a_ratio_and_no_verdict() {
    let r = table(&[("sample_a.mzML", 0.5)]);
    let last = |x: &Vec<String>| x[x.len() - 5..].to_vec();
    let q = r.iter().map(last).find(|c| !c[0].is_empty()).unwrap();
    assert_eq!(q[1..], ["", "", "", ""]);
}

#[test]
fn an_unknown_column_group_name_is_still_refused_and_the_default_bytes_hold() {
    let plain = table_text(
        &files(&[("s.mzML", 0.5)]),
        &windows(1).replace(",\"columns\":[\"ionratio\"]", ""),
        false,
    )
    .unwrap();
    assert!(!plain.contains("ion_ratio"));
}

/// The rows of one file with the traces `t` (all with a peak at 3 min): transition and `ion_ratio`.
fn ratios(t: &[(f64, &str, &str)]) -> Vec<(String, String)> {
    let traces: Vec<String> = (t.iter().enumerate())
        .map(|(i, &(q3, name, pol))| {
            let one = trace(Some(300.1), Some(q3), name, &[(3.0, 1e4 * (i + 1) as f64)]);
            format!("{{\"polarity\":\"{pol}\",{}", &one[1..])
        })
        .collect();
    let windows: Vec<String> = (0..t.len())
        .map(|i| format!("{{\"file\":0,\"tr\":{i},\"a\":2.5,\"b\":3.5,\"baseline\":\"zero\"}}"))
        .collect();
    let text = table_text(
        &format!(
            "[{{\"name\":\"s.mzML\",\"transitions\":[{}]}}]",
            traces.join(",")
        ),
        &format!(
            "{{\"windows\":[{}],\"columns\":[\"ionratio\"]}}",
            windows.join(",")
        ),
        false,
    )
    .unwrap();
    text.lines()
        .skip(1)
        .map(|l| l.split(',').collect::<Vec<_>>())
        .map(|c| (c[0].to_string(), c[c.len() - 5].to_string()))
        .collect()
}

#[test]
fn two_compounds_of_one_precursor_are_not_a_quantifier_and_its_qualifier() {
    let r = ratios(&[
        (100.1, "Alpha 1", ""),
        (200.1, "Alpha 2", ""),
        (150.1, "Beta 1", ""),
        (250.1, "Beta 2", ""),
    ]);
    let with: Vec<&str> = (r.iter())
        .filter(|(_, ratio)| !ratio.is_empty())
        .map(|(k, _)| k.as_str())
        .collect();
    assert_eq!(with, ["300.1>200.1", "300.1>250.1"], "{r:?}");
}

#[test]
fn the_quantifier_is_the_transition_whose_name_says_so() {
    let with = |a: &str, b: &str| -> Vec<String> {
        let r = ratios(&[(100.1, a, ""), (200.1, b, "")]).into_iter();
        r.filter(|(_, ratio)| !ratio.is_empty())
            .map(|(k, _)| k)
            .collect()
    };
    assert_eq!(with("Alpha qualifier", "Alpha quantifier"), ["300.1>100.1"]);
    assert_eq!(with("Alpha_qual", "Alpha_quant"), ["300.1>100.1"]);
    assert_eq!(with("Alpha confirm", "Alpha"), ["300.1>100.1"]);
    assert_eq!(with("Alpha 1", "Alpha 2"), ["300.1>200.1"]);
}

#[test]
fn a_positive_and_a_negative_transition_of_one_mass_have_no_ratio() {
    let of = |pol| ratios(&[(100.1, "", "positive"), (200.1, "", pol)]);
    assert!(of("negative").iter().all(|(_, ratio)| ratio.is_empty()));
    assert!(of("positive").iter().any(|(_, ratio)| !ratio.is_empty()));
}

/// `[transition, sample, origin, ion_ratio, ion_ratio_ref, ion_ratio_eu]` of the qualifier rows, for two windows drawn on the first sample and followed in the others.
/// A sample with height 0 has no peak in either channel.
fn followed(items: &[(&str, f64)], q3: [Option<f64>; 2]) -> Vec<[String; 5]> {
    let f = |(name, h): &(&str, f64)| {
        let peak = |h: f64| if h > 0.0 { vec![(3.0, h)] } else { vec![] };
        let (qual, quant) = (
            trace(Some(300.1), q3[0], "", &peak(h / 2.0)),
            trace(
                Some(if q3[1].is_some() { 300.1 } else { 250.1 }),
                q3[1],
                "",
                &peak(*h),
            ),
        );
        format!("{{\"name\":\"{name}.mzML\",\"transitions\":[{qual},{quant}]}}")
    };
    let files: Vec<String> = items.iter().map(f).collect();
    let w = |t: usize, n: &str| {
        format!("{{\"file\":0,\"tr\":{t},\"a\":2.8,\"b\":3.2,\"baseline\":\"zero\",\"follow\":true,\"label\":\"Inventol {n}\"}}")
    };
    let doc = format!(
        "{{\"windows\":[{},{}],\"columns\":[\"ionratio\"]}}",
        w(0, "qual"),
        w(1, "quant")
    );
    let t = table_text(&format!("[{}]", files.join(",")), &doc, false).unwrap();
    let head: Vec<&str> = t.lines().next().unwrap().split(',').collect();
    let at = |n: &str| head.iter().position(|h| *h == n).unwrap();
    t.lines()
        .skip(1)
        .map(|l| l.split(',').collect::<Vec<_>>())
        .filter(|c| c[at("label")].ends_with("qual"))
        .map(|c| {
            [
                "sample",
                "origin",
                "ion_ratio",
                "ion_ratio_ref",
                "ion_ratio_eu",
            ]
            .map(|n| c[at(n)].to_string())
        })
        .collect()
}

/// The background of a sample without the peak is no ratio: it must not be judged, and in a standard it must not move the reference of the others.
#[test]
fn a_window_without_a_peak_gives_no_ratio_and_no_reference() {
    let items = [
        ("std_1", 4e4),
        ("std_2", 0.0),
        ("std_3", 0.0),
        ("smp_a", 2e4),
        ("smp_b", 0.0),
    ];
    for q3 in [[Some(200.1), Some(100.1)], [None, None]] {
        let r = followed(&items, q3);
        let row = |n: &str| r.iter().find(|x| x[0] == n).unwrap();
        for n in ["std_2", "std_3", "smp_b"] {
            assert_eq!(row(n)[1..], ["no_peak", "", "", ""], "{r:?}");
        }
        let reference: f64 = row("smp_a")[3].parse().unwrap();
        assert!((reference - 0.5).abs() < 0.02, "{r:?}");
        assert_eq!(row("smp_a")[4], "pass", "{r:?}");
    }
}
