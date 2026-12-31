//! The shape gates on `peak auto-lr` (`lr_auto_json_gated`) and `peak table --auto` (`manint::auto_text`): off = the bytes of before, a blip that
//! misses `min_half` stays with its numbers as `forced` beside the peak that passes, a value out of range is `err.peak.shapeGate`.

use super::*;
use crate::peakq_lrauto::{lr_auto_integrate, lr_auto_json, lr_auto_json_gated, LrAutoParams};

/// 7 min at 1.5 s per scan: a background of 200 with a small ripple, a broad peak at 2 min (sigma 3.6 s) and a blip of two scans over half height at 5 min.
fn trace() -> (Vec<f64>, Vec<f64>) {
    let rt: Vec<f64> = (0..280).map(|i| f64::from(i) * 0.025).collect();
    let g = |t: f64, c: f64, w: f64, h: f64| h * (-((t - c) / w).powi(2) / 2.0).exp();
    let y = rt
        .iter()
        .enumerate()
        .map(|(i, &t)| {
            g(t, 2.0, 0.06, 2.0e4) + g(t, 5.0, 0.02, 8.0e3) + 200.0 + f64::from(i as u32 % 5) * 30.0
        })
        .collect();
    (rt, y)
}

fn gates(k: &str, v: &str) -> ShapeGates {
    let mut g = ShapeGates::default();
    assert_eq!(g.set(k, v), Some(true));
    g
}

#[test]
fn gates_off_keep_the_bytes_of_auto_lr() {
    let (rt, y) = trace();
    let r = lr_auto_integrate(&rt, &y, rt[0], rt[279], LrAutoParams::default());
    let g = ShapeGates::default();
    let cs = g.lr_checks(&rt, &y, &r);
    assert_eq!(
        lr_auto_json_gated(&rt, &r, Some((&g, &cs))),
        lr_auto_json(&rt, &r)
    );
    assert!(!lr_auto_json(&rt, &r).contains("shape_checks"));
}

#[test]
fn a_blip_that_misses_min_half_is_forced_with_its_numbers_beside_the_peak_that_passes() {
    let (rt, y) = trace();
    let r = lr_auto_integrate(&rt, &y, rt[0], rt[279], LrAutoParams::default());
    assert_eq!(r.peaks.len(), 2, "{r:?}");
    let g = gates("min_half", "3");
    let cs = g.lr_checks(&rt, &y, &r);
    let off = lr_auto_json(&rt, &r);
    let on = lr_auto_json_gated(&rt, &r, Some((&g, &cs)));
    let v: Vec<&str> = on.split("{\"lo\":").skip(1).collect();
    assert!(v[0].contains("\"state\":\"detected\""), "{}", v[0]);
    assert!(v[1].contains("\"state\":\"forced\""), "{}", v[1]);
    assert!(
        v[1].contains("{\"name\":\"half_pts\",\"value\":"),
        "{}",
        v[1]
    );
    assert!(
        v[1].contains("\"limit\":3,\"op\":\">=\",\"pass\":false"),
        "{}",
        v[1]
    );
    // the numbers are kept: the bytes before the state word are those of the gates off
    let head = |s: &str| s[..s.find("\"state\"").unwrap()].to_string();
    let off_rows: Vec<String> = off.split("{\"lo\":").skip(1).map(head).collect();
    let on_rows: Vec<String> = v.iter().map(|s| head(s)).collect();
    assert_eq!(off_rows, on_rows);
    assert!(
        on.contains("\"min_half\":3,\"max_fwhm\":0,\"max_asym\":0}"),
        "{on}"
    );
    // one peak still detected: the trace is detected; every peak forced makes the trace forced
    assert!(
        on.contains("],\"state\":\"detected\",\"peaks\"")
            || on.contains("},\"state\":\"detected\",\"peaks\""),
        "{on}"
    );
    let all = gates("min_half", "500");
    let cs = all.lr_checks(&rt, &y, &r);
    let on = lr_auto_json_gated(&rt, &r, Some((&all, &cs)));
    assert!(on.contains(",\"state\":\"forced\",\"peaks\""), "{on}");
}

#[test]
fn auto_windows_carry_the_gate_and_the_table_says_forced_with_bad_shape() {
    use crate::manint::{auto_text, table_text};
    let (rt, y) = trace();
    let tr = |y: &[f64]| {
        let n = |v: &[f64]| {
            v.iter()
                .map(|x| x.to_string())
                .collect::<Vec<_>>()
                .join(",")
        };
        format!(
            "{{\"q1\":180.1,\"q3\":null,\"name\":\"\",\"rt\":[{}],\"y\":[{}]}}",
            n(&rt),
            n(y)
        )
    };
    let files = format!("[{{\"name\":\"s0.mzML\",\"transitions\":[{}]}}]", tr(&y));
    let off = auto_text(&files, "{}").unwrap();
    assert_eq!(off, auto_text(&files, "{\"min_half\":0}").unwrap());
    let on = auto_text(&files, "{\"min_half\":3}").unwrap();
    assert!(
        on.starts_with("{\"schema\":\"peak-windows/1\",\"tol\":0.1,\"min_half\":3,\"max_fwhm\":0,\"max_asym\":0,\"windows\""),
        "{on}"
    );
    assert_eq!(on.matches("\"state\":\"forced\"").count(), 1, "{on}");
    assert_eq!(on.matches("\"shape_checks\":").count(), 2, "{on}");
    let w = &on[on.find("\"windows\":").unwrap() + 10..on.find(",\"log\"").unwrap()];
    let csv = table_text(
        &files,
        &format!("{{\"windows\":{w},\"columns\":[\"state\"]}}"),
        false,
    )
    .unwrap();
    let ends: Vec<&str> = csv
        .lines()
        .skip(1)
        .map(|l| l.rsplitn(3, ',').take(2).collect::<Vec<_>>()[1])
        .collect();
    assert_eq!(ends, ["detected", "forced"], "{csv}");
    assert!(csv.contains(",forced,bad_shape"), "{csv}");
    for bad in [
        "{\"min_half\":1.5}",
        "{\"max_asym\":0.5}",
        "{\"max_fwhm\":-1}",
        "{\"min_half\":\"x\"}",
    ] {
        let e = auto_text(&files, bad).unwrap_err();
        assert_eq!(e.key, "err.peak.shapeGate", "{bad}");
    }
}
