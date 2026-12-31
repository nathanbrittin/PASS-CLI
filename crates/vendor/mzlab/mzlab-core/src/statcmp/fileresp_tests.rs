//! The response of each file on an invented series: ten background ions that stay put, one file injected at 0.4 of the others.

use super::{evidence, measure, BAND};
use crate::json::Value;
use crate::statcmp::{compare, CmpIn, CmpOpts};

/// Files of the series; the fourth (`t3`) responds at 0.4.
const NAMES: [&str; 6] = ["t0", "t1", "t2", "t3", "t4", "MQ"];
const SCALE: [f64; 5] = [1.0, 1.0, 1.0, 0.4, 1.0];

fn matrix() -> Vec<Vec<f64>> {
    let mut m: Vec<Vec<f64>> = (0..10)
        .map(|i| {
            let base = 1e5 * (1.0 + i as f64);
            let mut r: Vec<f64> = SCALE.iter().map(|s| base * s).collect();
            r.push(0.0);
            r
        })
        .collect();
    // a product that grows: present in every treated file, it must not decide the factor
    m.push(vec![1e3, 2e4, 6e4, 1e5, 3e5, 0.0]);
    m
}

fn names() -> Vec<String> {
    NAMES.iter().map(|s| s.to_string()).collect()
}

#[test]
fn a_file_at_a_known_fraction_is_measured_and_named() {
    let m = matrix();
    let r = measure(&m, &[0, 1, 2, 3, 4]).expect("measured");
    assert_eq!(r.ions, 11);
    for (k, want) in SCALE.iter().enumerate() {
        assert!(
            (r.factor[k] - want).abs() < 1e-9,
            "file {k}: {} vs {want}",
            r.factor[k]
        );
    }
    let ev = evidence(&m, &names(), &[0, 1, 2, 3, 4], BAND);
    assert_eq!(ev.warnings.len(), 1);
    let w = &ev.warnings[0];
    assert_eq!(w.get("key").and_then(Value::str), Some("warn.fileResponse"));
    let p = w.get("params").unwrap();
    assert_eq!(p.get("file").and_then(Value::str), Some("t3"));
    assert_eq!(p.get("state").and_then(Value::str), Some("low"));
    // a wider band keeps the same factor and names nobody
    assert!(evidence(&m, &names(), &[0, 1, 2, 3, 4], 0.3)
        .warnings
        .is_empty());
}

#[test]
fn too_few_files_or_ions_is_not_measured() {
    let m = matrix();
    assert!(measure(&m, &[0, 1]).is_none());
    // the blank has no ion, so no row is persistent in it
    assert!(measure(&m, &[0, 1, 2, 5]).is_none());
    let ev = evidence(&m, &names(), &[0, 1], BAND);
    assert_eq!(ev.value.str(), Some("not_measured"));
    assert!(ev.warnings.is_empty());
}

#[test]
fn compare_prints_the_factor_and_leaves_the_rows_alone() {
    let m = matrix();
    let ids: Vec<String> = (0..m.len()).map(|i| format!("r{i}")).collect();
    let (mz, rt) = (vec![200.0; m.len()], vec![5.0; m.len()]);
    let n = names();
    let inp = CmpIn {
        path: "t.csv",
        sha256: "00",
        ids: &ids,
        mz: &mz,
        rt: &rt,
        matrix: &m,
        names: &n,
        meta: None,
    };
    let o = CmpOpts {
        ref_sel: "t0".into(),
        blank_sel: "MQ".into(),
        ..CmpOpts::default()
    };
    let doc = compare(&inp, &o).ok().expect("compare");
    let choice = doc
        .get("choices")
        .unwrap()
        .arr()
        .iter()
        .find(|c| c.get("key").and_then(Value::str) == Some("file_response"))
        .expect("file_response in choices");
    let files = choice.get("value").unwrap().get("files").unwrap().arr();
    // the series is the reference and the treated files, never the blank
    assert_eq!(files.len(), 5);
    assert_eq!(
        files[3].get("state").and_then(Value::str),
        Some("low"),
        "t3 is outside the band"
    );
    assert_eq!(doc.get("warnings").unwrap().arr().len(), 1);
    // the factor is evidence: a band outside (0, 1] is refused, and the rows do not depend on it
    let wide = CmpOpts {
        response_band: Some(0.1),
        ..o.clone()
    };
    let other = compare(&inp, &wide).ok().expect("compare");
    assert_eq!(doc.get("rows"), other.get("rows"));
    assert!(other.get("warnings").unwrap().arr().is_empty());
    for bad in [0.0, 1.5, f64::NAN] {
        let o = CmpOpts {
            response_band: Some(bad),
            ..o.clone()
        };
        assert!(compare(&inp, &o).is_err(), "band {bad}");
    }
}
