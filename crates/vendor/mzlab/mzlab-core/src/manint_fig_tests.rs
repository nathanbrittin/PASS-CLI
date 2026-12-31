//! The optional figure columns of `manint::table_text` (`columns`: `sn`, `fig`, `quality`): measured on a Gaussian of known width, empty where they
//! cannot be measured, and the bytes without them unchanged.

use crate::manint::tests::trace;
use crate::manint::*;

fn files() -> String {
    format!(
        "[{{\"name\":\"s1.mzML\",\"transitions\":[{}]}}]",
        trace(Some(237.1), None, "A", &[(3.0, 8e4)])
    )
}

fn win(extra: &str) -> String {
    format!("{{\"file\":0,\"tr\":0,\"a\":2.5,\"b\":3.5,\"baseline\":\"edges\"{extra}}}")
}

fn cells(doc: &str) -> (Vec<String>, Vec<String>) {
    let t = table_text(&files(), doc, false).unwrap();
    let mut l = t
        .lines()
        .map(|l| l.split(',').map(str::to_string).collect::<Vec<_>>());
    (l.next().unwrap(), l.next().unwrap())
}

#[test]
fn the_object_form_without_columns_is_the_array_form() {
    let w = win("");
    let a = table_text(&files(), &format!("[{w}]"), true).unwrap();
    let o = table_text(&files(), &format!("{{\"windows\":[{w}]}}"), true).unwrap();
    assert_eq!(a, o);
}

#[test]
fn figures_of_a_gaussian_peak() {
    let w = win("");
    let (h, r) = cells(&format!(
        "{{\"windows\":[{w}],\"columns\":[\"fig\",\"quality\"]}}"
    ));
    let n = HEAD.trim_end().split(',').count();
    assert_eq!(
        &h[n..],
        [
            "w_half_min",
            "plates",
            "tailing",
            "gaussian",
            "asymmetry",
            "noise_score"
        ]
    );
    let v = |i: usize| r[n + i].parse::<f64>().unwrap();
    // sigma 3.2 s: FWHM 0.1256 min, N = 5.54 (3 / 0.1256)^2 = 3160
    assert!((v(0) - 0.1256).abs() < 0.004, "w1/2 {}", v(0));
    assert!((v(1) / 3160.0 - 1.0).abs() < 0.06, "plates {}", v(1));
    assert!((v(2) - 1.0).abs() < 0.05, "tailing {}", v(2));
    assert!(v(3) > 0.99 && (v(4) - 1.0).abs() < 0.1);
}

#[test]
fn the_snr_needs_a_noise_zone() {
    let none = format!("{{\"windows\":[{}],\"columns\":[\"sn\"]}}", win(""));
    let (h, r) = cells(&none);
    let n = HEAD.trim_end().split(',').count();
    assert_eq!(h[n], "sn_zone");
    assert_eq!(r[n], "");
    let zone = format!(
        "{{\"windows\":[{}],\"columns\":[\"sn\"]}}",
        win(",\"noise\":[0.5,1.5]")
    );
    let (_, r) = cells(&zone);
    assert!(r[n].parse::<f64>().unwrap() > 100.0, "{}", r[n]);
}

#[test]
fn the_state_column_names_how_the_window_was_made() {
    let (h, r) = cells(&format!(
        "{{\"windows\":[{}],\"columns\":[\"state\"]}}",
        win("")
    ));
    let n = HEAD.trim_end().split(',').count();
    assert_eq!((h[n].as_str(), r[n].as_str()), ("state", "forced"));
    // `forced` is a given window (origin manual): the table without the column keeps its bytes
    let plain = table_text(&files(), &format!("[{}]", win("")), false).unwrap();
    let with = table_text(
        &files(),
        &format!("{{\"windows\":[{}],\"columns\":[\"state\"]}}", win("")),
        false,
    )
    .unwrap();
    let cut = |t: &str| {
        t.lines()
            .map(|l| l.rsplitn(3, ',').nth(2).unwrap().to_string())
            .collect::<Vec<_>>()
            .join("\n")
    };
    assert_eq!(cut(&with) + "\n", plain);
}

#[test]
fn a_window_too_narrow_gives_empty_cells_and_an_unknown_group_is_refused() {
    let w = "{\"file\":0,\"tr\":0,\"a\":3.0,\"b\":3.01,\"baseline\":\"edges\"}";
    let (_, r) = cells(&format!("{{\"windows\":[{w}],\"columns\":[\"fig\"]}}"));
    let n = HEAD.trim_end().split(',').count();
    assert_eq!(&r[n..], ["", "", ""]);
    let e = table_text(
        &files(),
        &format!("{{\"windows\":[{}],\"columns\":[\"x\"]}}", win("")),
        false,
    );
    assert!(e.is_err());
}

#[test]
fn the_sum_row_keeps_the_columns_aligned() {
    let w = win("");
    let t = table_text(
        &files(),
        &format!("{{\"windows\":[{w}],\"columns\":[\"sn\",\"fig\",\"quality\"]}}"),
        true,
    )
    .unwrap();
    let widths: Vec<usize> = t.lines().map(|l| l.split(',').count()).collect();
    assert!(widths.iter().all(|&n| n == widths[0]), "{widths:?}");
}

#[test]
fn changing_the_noise_zone_only_changes_manual_snr() {
    let files = r#"[{"name":"s1.mzML","transitions":[{
        "rt":[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16],
        "y":[0.1,0.1,0.1,0.1,0.1,0.1,0.1,2,0,1,0,2,0,4,10,4,0]
    }]}]"#;
    let row = |zone: &str| {
        let doc = format!(
            r#"{{"windows":[{{"file":0,"tr":0,"a":12,"b":16,"baseline":"zero","noise":{zone}}}],"columns":["sn"]}}"#
        );
        let csv = table_text(files, &doc, false).unwrap();
        let mut lines = csv.lines();
        assert!(lines.next().unwrap().ends_with(",sn_zone"));
        let (peak, sn) = lines.next().unwrap().rsplit_once(',').unwrap();
        (peak.to_owned(), sn.to_owned())
    };
    // The five counts [2, 0, 1, 0, 2] have zero slope, mean 1 and sample SD 1: the 10 counts of the apex are 9 above them.
    let (peak, sn) = row("[7,11]");
    assert_eq!(sn, "9.0");
    for zone in ["[0,6]", "[7,10]"] {
        let (same_peak, unavailable) = row(zone);
        assert_eq!(same_peak, peak, "{zone}");
        assert_eq!(unavailable, "", "{zone}");
    }
}

#[test]
fn the_noise_group_adds_three_cells_and_never_changes_an_area() {
    let w = win(",\"noise\":[0.5,1.5]");
    let (h0, r0) = cells(&format!("{{\"windows\":[{w}],\"columns\":[\"sn\"]}}"));
    let (h1, r1) = cells(&format!(
        "{{\"windows\":[{w}],\"columns\":[\"sn\",\"noise\"]}}"
    ));
    assert_eq!(h1.len(), h0.len() + 3);
    assert_eq!(&h1[h0.len()..], ["noise_scans", "noise_sd", "noise_flag"]);
    assert_eq!(
        &r1[..h0.len()],
        &r0[..],
        "the columns before it keep their bytes"
    );
    let w2 = win(",\"noise\":[2.0,2.9]");
    let (_, r2) = cells(&format!("{{\"windows\":[{w2}],\"columns\":[\"noise\"]}}"));
    let ia = h0.iter().position(|c| c == "area").unwrap();
    assert_eq!(
        r2[ia], r0[ia],
        "another noise region leaves the area as it is"
    );
    let (_, r3) = cells(&format!(
        "{{\"windows\":[{}],\"columns\":[\"noise\"]}}",
        win("")
    ));
    assert_eq!(&r3[r3.len() - 3..], ["", "", ""], "no region: empty cells");
}

#[test]
fn a_file_only_noise_region_is_not_measured_on_the_samples_that_follow_the_window() {
    let one = crate::manint::tests::trace(Some(237.1), None, "A", &[(3.0, 8e4)]);
    let f = |n: &str| format!("{{\"name\":\"{n}\",\"transitions\":[{one}]}}");
    let files = format!("[{},{}]", f("s1.mzML"), f("s2.mzML"));
    let doc = |scope: &str| {
        format!("{{\"windows\":[{{\"file\":0,\"tr\":0,\"a\":2.5,\"b\":3.5,\"baseline\":\"edges\",\"follow\":true,\"noise\":[0.5,1.5]{scope}}}],\"columns\":[\"sn\",\"noise\"]}}")
    };
    let rows = |d: &str| -> Vec<Vec<String>> {
        let t = table_text(&files, d, false).unwrap();
        t.lines()
            .skip(1)
            .map(|l| l.split(',').map(str::to_string).collect())
            .collect()
    };
    let head: Vec<String> = table_text(&files, &doc(""), false)
        .unwrap()
        .lines()
        .next()
        .unwrap()
        .split(',')
        .map(str::to_string)
        .collect();
    let i = head.iter().position(|c| c == "noise_scans").unwrap();
    let shared = rows(&doc(""));
    assert!(
        shared.iter().all(|r| !r[i].is_empty()),
        "legacy: every sample measures the region"
    );
    let own = rows(&doc(",\"noise_scope\":\"file\""));
    assert_eq!(own.len(), 2);
    assert!(
        !own[0][i].is_empty() && own[1][i].is_empty(),
        "only the window's own sample: {own:?}"
    );
}
