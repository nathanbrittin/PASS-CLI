//! The `auto` column group of `manint::table_text` (MANINT-VS-AUTO): a clean peak integrated by hand differs little from the automatic one, a
//! shoulder cut by hand differs a lot, a window with no peak is `absent`, an automatic row is `na`; and the summary of the table.

use crate::manint::tests::trace;
use crate::manint::*;

fn files() -> String {
    format!(
        "[{{\"name\":\"s1.mzML\",\"transitions\":[{},{}]}}]",
        trace(Some(237.1), None, "A", &[(3.0, 8e4)]),
        trace(Some(251.1), None, "B", &[(5.0, 8e4), (5.12, 3e4)])
    )
}

fn win(tr: usize, a: f64, b: f64, extra: &str) -> String {
    format!("{{\"file\":0,\"tr\":{tr},\"a\":{a},\"b\":{b},\"baseline\":\"edges\"{extra}}}")
}

/// The rows of the table with the group on, as maps of column -> cell.
fn rows(
    windows: &[String],
    params: &str,
) -> (String, Vec<std::collections::HashMap<String, String>>) {
    let doc = format!(
        "{{\"windows\":[{}],\"columns\":[\"auto\"]{params}}}",
        windows.join(",")
    );
    let csv = table_text(&files(), &doc, false).unwrap();
    let mut l = csv.lines();
    let head: Vec<String> = l.next().unwrap().split(',').map(str::to_string).collect();
    let out = l
        .map(|r| {
            head.iter()
                .cloned()
                .zip(r.split(',').map(str::to_string))
                .collect()
        })
        .collect();
    (csv, out)
}

fn num(r: &std::collections::HashMap<String, String>, k: &str) -> f64 {
    r[k].parse().unwrap_or_else(|_| panic!("{k} = {:?}", r[k]))
}

#[test]
fn the_head_ends_with_the_group() {
    let (csv, _) = rows(&[win(0, 2.8, 3.2, "")], "");
    assert!(csv.lines().next().unwrap().ends_with(AUTO_HEAD), "{csv}");
}

#[test]
fn a_clean_peak_differs_little() {
    let (_, r) = rows(&[win(0, 2.8, 3.2, "")], "");
    assert_eq!(r[0]["auto_state"], "detected");
    assert!(num(&r[0], "auto_diff_pct").abs() < 5.0, "{:?}", r[0]);
    assert!(num(&r[0], "auto_start_min") < 3.0 && num(&r[0], "auto_end_min") > 3.0);
    assert!(num(&r[0], "auto_area") > 0.0);
}

#[test]
fn a_shoulder_cut_by_hand_differs_a_lot() {
    let (_, r) = rows(&[win(1, 4.8, 5.06, "")], "");
    assert_eq!(r[0]["auto_state"], "detected");
    assert!(num(&r[0], "auto_diff_pct") > 15.0, "{:?}", r[0]);
}

#[test]
fn no_peak_is_absent_and_an_engine_row_is_na() {
    let auto = ",\"origin\":\"auto\",\"grp\":3.0";
    let (_, r) = rows(&[win(0, 6.0, 6.4, ""), win(0, 2.8, 3.2, auto)], "");
    let none = r.iter().find(|x| x["start_min"] == "6").unwrap();
    assert_eq!(none["auto_state"], "absent");
    assert_eq!(
        (none["auto_area"].as_str(), none["auto_diff_pct"].as_str()),
        ("", "")
    );
    let eng = r.iter().find(|x| x["origin"] == "auto").unwrap();
    assert_eq!(
        (eng["auto_state"].as_str(), eng["auto_area"].as_str()),
        ("na", "")
    );
}

#[test]
fn the_numbers_of_the_peaks_window_are_read() {
    // an S/N floor no peak reaches: the same window finds nothing
    let (_, r) = rows(&[win(0, 2.8, 3.2, "")], ",\"auto_params\":{\"sn\":1e9}");
    assert_eq!(r[0]["auto_state"], "absent");
    let doc = format!(
        "{{\"windows\":[{}],\"columns\":[\"auto\"],\"auto_params\":{{\"max_fwhm\":-1}}}}",
        win(0, 2.8, 3.2, "")
    );
    assert!(table_text(&files(), &doc, false).is_err());
}

#[test]
fn the_summary_counts_and_ranks_the_differences() {
    let ws = [
        win(0, 2.8, 3.2, ""),
        win(1, 4.8, 5.06, ""),
        win(0, 6.0, 6.4, ""),
    ];
    let doc = format!("{{\"windows\":[{}],\"columns\":[\"auto\"]}}", ws.join(","));
    let csv = table_text(&files(), &doc, true).unwrap();
    let (_, r) = rows(&ws, "");
    let d: Vec<f64> = r
        .iter()
        .filter_map(|x| x["auto_diff_pct"].parse::<f64>().ok())
        .map(f64::abs)
        .collect();
    let (lo, hi) = (
        d.iter().cloned().fold(f64::MAX, f64::min),
        d.iter().cloned().fold(0.0, f64::max),
    );
    assert_eq!(
        auto_summary(&csv),
        format!("{{\"rows\":3,\"compared\":2,\"absent\":1,\"median_abs_diff_pct\":{:.1},\"max_abs_diff_pct\":{hi:.1}}}", (lo + hi) / 2.0)
    );
    assert_eq!(auto_summary("channel,sample,area\n"), "null");
}

#[test]
fn the_ion_scale_table_refuses_the_auto_group() {
    let files = r#"[{"name":"S1.mzML","transitions":[{"rt":[1.0,1.1,1.2],"y":[0.0,5.0,0.0]}]}]"#;
    let w = r#"{"windows":[{"file":0,"tr":0,"a":1.0,"b":1.2}],"columns":["auto"]}"#;
    let e = crate::manint::table_text_ions(files, w, false, r#"{"samples":[]}"#).unwrap_err();
    assert_eq!(e.key, "err.manint.autoIons");
    assert!(crate::manint::table_text(files, w, false).is_ok());
}
