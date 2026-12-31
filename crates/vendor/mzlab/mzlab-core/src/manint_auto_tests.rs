//! `manint_auto::auto_text` on synthetic SIM traces (a flat background of 50, Gaussian peaks): the peaks of three files grouped by apex, the one with no
//! counterpart marked, the drift tolerance, the log of each file and the windows read back by `table_text`.

use super::tests::trace;
use super::{auto_text, table_text};

fn files(peaks: &[&[(f64, f64)]]) -> String {
    let f = |i: usize, p: &[(f64, f64)]| {
        format!(
            "{{\"name\":\"s{i}.mzML\",\"transitions\":[{}]}}",
            trace(Some(180.1), None, "", p)
        )
    };
    let l: Vec<String> = peaks.iter().enumerate().map(|(i, p)| f(i, p)).collect();
    format!("[{}]", l.join(","))
}

fn num(t: &str, key: &str) -> f64 {
    let at = t.find(&format!("\"{key}\":")).unwrap() + key.len() + 3;
    t[at..].split([',', '}']).next().unwrap().parse().unwrap()
}

// s0 and s1 share the peak at 3.0 min (s1 at 3.05), s2 has none; the peak at 6.0 min is only in s0
fn three() -> String {
    files(&[&[(3.0, 8e4), (6.0, 5e4)], &[(3.05, 6e4)], &[]])
}

#[test]
fn peaks_at_the_same_time_are_one_group_and_one_alone_has_no_counterpart() {
    let t = auto_text(&three(), "{}").unwrap();
    assert_eq!(num(&t, "groups"), 2.0);
    assert_eq!(num(&t, "unmatched"), 1.0);
    assert_eq!(t.matches("\"origin\":\"auto\"").count(), 2);
    assert_eq!(t.matches("\"origin\":\"unmatched\"").count(), 1);
    // the log: every file, with the apexes it found (s2 none)
    assert_eq!(t.matches("\"peaks\":[").count(), 3);
    assert!(t.contains("\"file\":2,\"tr\":0,\"peaks\":[]"), "{t}");
}

#[test]
fn the_tolerance_decides_whether_a_drifted_peak_is_the_same() {
    let f = files(&[&[(3.0, 8e4)], &[(3.5, 6e4)]]);
    let tight = auto_text(&f, "{\"rt_tol_min\":0.1}").unwrap();
    assert_eq!(
        (num(&tight, "groups"), num(&tight, "unmatched")),
        (2.0, 2.0)
    );
    let wide = auto_text(&f, "{\"rt_tol_min\":0.6}").unwrap();
    assert_eq!((num(&wide, "groups"), num(&wide, "unmatched")), (1.0, 0.0));
}

#[test]
fn one_file_alone_has_nothing_to_match() {
    let t = auto_text(&files(&[&[(3.0, 8e4)]]), "{}").unwrap();
    assert_eq!((num(&t, "groups"), num(&t, "unmatched")), (1.0, 0.0));
}

#[test]
fn the_windows_are_the_table_rows_grouped_by_peak_then_file() {
    let t = auto_text(&three(), "{}").unwrap();
    let w = &t[t.find("\"windows\":").unwrap() + 10..t.find(",\"log\"").unwrap()];
    let csv = table_text(&three(), w, false).unwrap();
    let rows: Vec<Vec<&str>> = csv
        .lines()
        .skip(1)
        .map(|l| l.split(',').collect())
        .collect();
    assert_eq!(rows.len(), 3, "{csv}");
    // sample, origin (columns 1 and 13, after the time): the first peak of s0 then s1, then the peak of s0 alone
    let who: Vec<(&str, &str)> = rows.iter().map(|r| (r[1], r[13])).collect();
    assert_eq!(who, [("s0", "auto"), ("s1", "auto"), ("s0", "unmatched")]);
    assert!(rows.iter().all(|r| r[5].parse::<f64>().unwrap() > 0.0));
}

#[test]
fn every_auto_window_carries_the_detected_state_beside_its_sn() {
    let t = auto_text(&three(), "{}").unwrap();
    assert_eq!(
        t.matches("\"state\":\"detected\"").count(),
        t.matches("\"sn\":").count()
    );
    assert!(t.matches("\"state\":").count() >= 3, "{t}");
    // the windows go back into the table with the state column: the engine's own peaks are `detected`
    let w = &t[t.find("\"windows\":").unwrap() + 10..t.find(",\"log\"").unwrap()];
    let doc = format!("{{\"windows\":{w},\"columns\":[\"state\"]}}");
    let csv = table_text(&three(), &doc, false).unwrap();
    assert!(
        csv.lines().skip(1).all(|l| l.ends_with(",detected,")),
        "{csv}"
    );
}

#[test]
fn the_same_request_gives_the_same_bytes() {
    assert_eq!(
        auto_text(&three(), "{}").unwrap(),
        auto_text(&three(), "").unwrap()
    );
}

#[test]
fn a_file_read_in_part_is_listed_and_a_whole_one_changes_nothing() {
    let read = |scans: usize, cause: &str| {
        format!("\"read\":{{\"scans\":{scans},\"cause\":\"{cause}\"}},\"transitions\"")
    };
    let whole = three().replace("\"transitions\"", &read(0, ""));
    assert_eq!(
        auto_text(&whole, "{}").unwrap(),
        auto_text(&three(), "{}").unwrap()
    );
    let list = format!(
        "[{{\"name\":\"a\\\"b.mzML\",{}:[]}},{{\"name\":\"c.mzML\",{}:[]}},{{\"name\":\"d.mzML\",{}:[]}}]",
        read(0, "warn.file.damaged"),
        read(0, ""),
        read(12, "")
    );
    let t = auto_text(&list, "{}").unwrap();
    assert!(
        t.ends_with(
            ",\"unmatched\":0,\"partial\":[{\"file\":0,\"name\":\"a\\\"b.mzML\",\"cause\":\"warn.file.damaged\",\"channels\":0},\
             {\"file\":1,\"name\":\"c.mzML\",\"cause\":\"warn.file.noChannel\",\"channels\":0}]}"
        ),
        "{t}"
    );
}

/// Counting traces of the peaks `at` (RT, height in counts; sigma 0.08 min), one point every 0.5 s over 4 min, one trace for each file.
fn counted(files: usize, at: impl Fn(usize) -> Vec<(f64, f64)>) -> String {
    let mut seed = 11u64;
    let mut uniform = move || {
        seed = seed
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((seed >> 33) as f64 + 0.5) / (1u64 << 31) as f64
    };
    let t: Vec<String> = (0..480)
        .map(|i| format!("{:.5}", i as f64 / 120.0))
        .collect();
    let mut file = |n: usize| {
        let y: Vec<String> = (0..480)
            .map(|i| {
                let top = |(c, h): &(f64, f64)| {
                    h * (-0.5 * ((i as f64 / 120.0 - c) / 0.08).powi(2)).exp()
                };
                let mean = at(n).iter().map(top).sum::<f64>() + 0.3;
                let (limit, mut k, mut p) = ((-mean).exp(), 0, uniform());
                while p > limit {
                    k += 1;
                    p *= uniform();
                }
                k.to_string()
            })
            .collect();
        format!(
            "{{\"name\":\"s{n}.mzML\",\"transitions\":[{{\"q1\":300.1,\"q3\":150.1,\"rt\":[{}],\"y\":[{}]}}]}}",
            t.join(","),
            y.join(",")
        )
    };
    let l: Vec<String> = (0..files).map(&mut file).collect();
    format!("[{}]", l.join(","))
}

/// The areas of the windows of each file, in the order of the time.
fn areas(files: &str, n: usize) -> Vec<Vec<f64>> {
    let t = auto_text(files, "{}").unwrap();
    let w = &t[t.find("\"windows\":").unwrap() + 10..t.find(",\"log\"").unwrap()];
    let csv = table_text(files, w, false).unwrap();
    let mut out = vec![Vec::new(); n];
    for l in csv.lines().skip(1) {
        let c: Vec<&str> = l.split(',').collect();
        out[c[1][1..].parse::<usize>().unwrap()].push(c[5].parse().unwrap());
    }
    out
}

/// One file of the list `files`, alone.
fn alone(files: &str, n: usize) -> Vec<Vec<f64>> {
    let list = files
        .trim_matches(['[', ']'])
        .replace("},{\"name\"", "}\n{\"name\"");
    (list.lines().enumerate())
        .map(|(i, f)| {
            let one = f.replacen(&format!("\"s{i}.mzML\""), "\"s0.mzML\"", 1);
            areas(&format!("[{one}]"), 1).remove(0)
        })
        .take(n)
        .collect()
}

/// height x sigma x sqrt(2 pi), in counts x s.
fn truth(h: f64) -> f64 {
    h * 0.08 * 60.0 * (2.0 * std::f64::consts::PI).sqrt()
}

#[test]
fn two_touching_peaks_are_two_windows_in_every_file() {
    let files = counted(20, |_| vec![(1.76, 100.0), (2.0, 200.0)]);
    let one = alone(&files, 20);
    let split = one.iter().filter(|a| a.len() == 2).count();
    assert!(
        (10..20).contains(&split),
        "alone {split} files split the pair"
    );
    // the log says where a file was cut
    let t = auto_text(&files, "{}").unwrap();
    assert_eq!(t.matches("\"split\":[1.8").count(), 20 - split, "{t}");
    for a in areas(&files, 20) {
        assert_eq!(a.len(), 2, "{a:?}");
        for (a, h) in a.iter().zip([100.0, 200.0]) {
            assert!((a / truth(h) - 1.0).abs() < 0.2, "{a} against {}", truth(h));
        }
    }
}

#[test]
fn a_file_gives_the_same_windows_alone_when_no_valley_is_shared() {
    // single peaks of any height, and a pair that only two files of eight hold
    for h in [10.0, 60.0, 900.0] {
        let files = counted(8, |_| vec![(2.0, h)]);
        assert_eq!(alone(&files, 8), areas(&files, 8), "{h}");
    }
    let files = counted(8, |n| {
        let second = if n < 2 { 600.0 } else { 0.0 };
        vec![(1.7, second), (2.0, 900.0)]
    });
    assert_eq!(alone(&files, 8), areas(&files, 8));
}
