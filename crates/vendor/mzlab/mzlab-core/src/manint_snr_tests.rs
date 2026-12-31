//! The S/N of a trace with a unit: an absorbance whose baseline drifts with the solvent, also under its own zero.

use super::super::tests::rows_with_time;
use super::super::*;

/// 10 min at 0.6 s: an absorbance that starts at `start` and falls by 5 a minute, noise within 0.1, a peak of 10 at 2 min and one of 4 at 8 min.
fn uv(name: &str, start: f64, unit: &str) -> String {
    let (mut t, mut y, mut seed) = (Vec::new(), Vec::new(), 7u64);
    for i in 0..1000 {
        let x = i as f64 * 0.01;
        let peak = |c: f64, h: f64| h * (-0.5 * ((x - c) * 60.0 / 4.0).powi(2)).exp();
        seed = (seed.wrapping_mul(6364136223846793005)).wrapping_add(1442695040888963407);
        let noise = 0.2 * ((seed >> 33) as f64 / (1u64 << 31) as f64) - 0.1;
        t.push(format!("{x:.4}"));
        y.push(format!(
            "{:.4}",
            start - 5.0 * x + peak(2.0, 10.0) + peak(8.0, 4.0) + noise
        ));
    }
    format!(
        "{{\"name\":\"{name}.mzML\",\"transitions\":[{{\"panel\":\"XWC\",\"label\":\"254 nm\",\"unit\":\"{unit}\",\"rt\":[{}],\"y\":[{}]}}]}}",
        t.join(","),
        y.join(",")
    )
}

/// The table of the two peaks of the first of `files`, applied to the others too.
fn table(files: &[String]) -> Vec<Vec<String>> {
    let w = |a: f64, b: f64| {
        format!(
            "{{\"file\":0,\"tr\":0,\"a\":{a},\"b\":{b},\"baseline\":\"edges\",\"follow\":true}}"
        )
    };
    let windows = format!("[{},{}]", w(1.7, 2.3), w(7.7, 8.3));
    rows_with_time(&table_text(&format!("[{}]", files.join(",")), &windows, false).unwrap())
}

fn col(row: &[String], name: &str) -> String {
    let at = HEAD.trim().split(',').position(|x| x == name).unwrap();
    row[at].clone()
}

#[test]
fn the_snr_of_an_absorbance_has_no_drift_in_it() {
    let at = |start: f64| -> Vec<f64> {
        table(&[uv("a", start, "mAU·s")])
            .iter()
            .map(|r| col(r, "snr").parse().unwrap())
            .collect()
    };
    let up = at(100.0);
    // the SD of the noise is 0.058: the peaks stand some 170 and 70 times above it
    assert!((110.0..230.0).contains(&up[0]), "{up:?}");
    assert!((up[0] / up[1] - 2.5).abs() < 0.15, "{up:?}");
    for start in [20.0, 0.0, -60.0] {
        assert_eq!(at(start), up, "from {start}");
    }
}

#[test]
fn an_identical_absorbance_has_the_peaks_of_its_copy() {
    for start in [100.0, 20.0, -60.0] {
        let got = table(&[uv("a", start, "mAU·s"), uv("b", start, "mAU·s")]);
        assert_eq!(got.len(), 4);
        for pair in got.chunks(2) {
            assert_eq!(col(&pair[1], "origin"), "applied", "from {start}: {pair:?}");
            for name in ["area", "height", "snr", "apex_rt_min"] {
                assert_eq!(col(&pair[0], name), col(&pair[1], name), "{name}");
            }
        }
    }
}

/// Where there is nothing but drift and noise the window finds no peak.
#[test]
fn a_drift_is_no_peak() {
    let w = "[{\"file\":0,\"tr\":0,\"a\":1.7,\"b\":2.3,\"baseline\":\"edges\",\"follow\":true}]";
    let empty = uv("b", 20.0, "mAU·s");
    let blank = {
        // the same drift and noise without the peaks
        let v = parse(empty.as_bytes()).unwrap();
        let tr = &v.get("transitions").unwrap().arr()[0];
        let (t, y) = (nums(tr.get("rt")), nums(tr.get("y")));
        let y: Vec<String> = (t.iter().zip(&y))
            .map(|(x, v)| {
                let peak = |c: f64, h: f64| h * (-0.5 * ((x - c) * 15.0).powi(2)).exp();
                format!("{:.4}", v - peak(2.0, 10.0) - peak(8.0, 4.0))
            })
            .collect();
        let head = &empty[..empty.find("\"y\":[").unwrap()];
        format!("{head}\"y\":[{}]}}]}}", y.join(","))
    };
    let files = format!("[{},{blank}]", uv("a", 20.0, "mAU·s"));
    let got = rows_with_time(&table_text(&files, w, false).unwrap());
    assert_eq!(col(&got[1], "origin"), "no_peak", "{got:?}");
}

/// A trace without a unit is an ion trace: its S/N is still the one of `peak1d`.
#[test]
fn an_ion_trace_keeps_its_snr() {
    let got = table(&[uv("a", 100.0, "")]);
    let v = parse(uv("a", 100.0, "").as_bytes()).unwrap();
    let tr = &v.get("transitions").unwrap().arr()[0];
    let (t, y) = (nums(tr.get("rt")), nums(tr.get("y")));
    let f = crate::peak1d::find_peak(&t, &y, Some(2.0), 0.3, 3, 3).unwrap();
    assert_eq!(col(&got[0], "snr"), format!("{:.1}", f.snr));
}
