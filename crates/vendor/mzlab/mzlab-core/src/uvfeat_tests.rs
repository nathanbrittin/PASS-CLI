//! Tests of `uvfeat.rs` on small synthetic DAD matrices: a peak at 5 min whose spectrum is a band at 254 nm, a blank with a flat solvent baseline.
use super::*;

/// A run of 600 rows (0.01 min), 200..300 nm; `peak` adds a Gaussian in time at 5 min times a band at 254 nm; `base` is a flat baseline of every cell.
fn run(peak: f64, base: f64) -> DadData {
    let (nt, nl) = (600usize, 101usize);
    let mut m = Vec::with_capacity(nt * nl);
    for i in 0..nt {
        let t = i as f64 * 0.01;
        let g = (-((t - 5.0) / 0.1).powi(2) / 2.0).exp();
        for j in 0..nl {
            let nm = 200.0 + j as f64;
            m.push((base + peak * g * (-((nm - 254.0) / 8.0).powi(2) / 2.0).exp()) as f32);
        }
    }
    DadData {
        time_min: (0..nt).map(|i| i as f64 * 0.01).collect(),
        twc_mau: (0..nt)
            .map(|i| {
                m[i * nl..(i + 1) * nl]
                    .iter()
                    .map(|v| f64::from(*v))
                    .sum::<f64>()
                    / nl as f64
            })
            .collect(),
        wavelengths_nm: (0..nl).map(|j| 200.0 + j as f64).collect(),
        wl_start_nm: 200.0,
        wl_stop_nm: 300.0,
        wl_step_nm: 1.0,
        duration_min: 6.0,
        matrix_mau: m,
    }
}

const Q: &str =
    r#"{"id":3,"rt":5.05,"others":[[1,100.5,5.02],[2,150.0,2.0],[3,268.1,5.05],[4,290.1,5.12]]}"#;

fn get(j: &str) -> Value {
    parse(j.as_bytes()).unwrap()
}

#[test]
fn the_slot_has_the_spectrum_the_peak_the_lambda_max_and_the_coeluting_rows() {
    let j = uv_feature_json(&run(50.0, 1.0), None, Q, 0.05, "user").unwrap();
    let v = get(&j);
    assert_eq!(v.get("schema").and_then(Value::str), Some(SCHEMA));
    assert_eq!(v.get("rt_uv").and_then(Value::f64), Some(5.0));
    let d = v.get("delay").unwrap();
    assert_eq!(d.get("source").and_then(Value::str), Some("user"));
    let lam = v.get("lambda_max").unwrap();
    assert_eq!(lam.get("nm").and_then(Value::f64), Some(254.0));
    assert_eq!(lam.get("basis").and_then(Value::str), Some("peak_edges"));
    assert!(v.get("diff").unwrap().is_null());
    // rows 1 and 4 lie inside the UV peak once the delay is taken off; row 2 is far, row 3 is the row itself
    let ids: Vec<u32> = v
        .get("coeluting")
        .unwrap()
        .arr()
        .iter()
        .filter_map(|r| r.get("id").and_then(Value::f64))
        .map(|x| x as u32)
        .collect();
    assert_eq!(ids, vec![1, 4], "{j}");
}

#[test]
fn the_difference_against_a_blank_takes_the_solvent_off() {
    let (a, b) = (run(50.0, 20.0), run(0.0, 20.0));
    let j = uv_feature_json(&a, Some(&b), Q, 0.05, "auto").unwrap();
    let v = get(&j);
    let diff = v.get("diff").unwrap().get("spectrum").unwrap();
    let top = diff
        .get("mau")
        .unwrap()
        .arr()
        .iter()
        .filter_map(Value::f64)
        .fold(f64::MIN, f64::max);
    assert!((top - 50.0).abs() < 0.5, "{top}");
    assert_eq!(
        v.get("lambda_max")
            .unwrap()
            .get("basis")
            .and_then(Value::str),
        Some("difference")
    );
    assert_eq!(
        v.get("delay").unwrap().get("source").and_then(Value::str),
        Some("auto")
    );
    assert!(v.get("diff").unwrap().get("sub").is_some());
}

#[test]
fn a_time_without_a_uv_peak_is_said_not_made_up() {
    let q = r#"{"id":1,"rt":1.0,"others":[[2,1.0,5.0]]}"#;
    let j = uv_feature_json(&run(50.0, 1.0), None, q, 0.0, "user").unwrap();
    let v = get(&j);
    assert!(v.get("peak").unwrap().is_null());
    assert!(v.get("coeluting").unwrap().arr().is_empty());
    assert_eq!(
        v.get("warnings").unwrap().arr()[0].str(),
        Some("no_uv_peak")
    );
    assert_eq!(
        v.get("lambda_max")
            .unwrap()
            .get("basis")
            .and_then(Value::str),
        Some("apex")
    );
}

#[test]
fn bad_arguments_are_errors_with_their_key() {
    let d = run(50.0, 1.0);
    for (q, delay, src, key) in [
        ("{}", 0.0, "user", "err.uv.query"),
        (Q, 0.0, "guess", "err.uv.delay"),
        (Q, f64::NAN, "auto", "err.uv.delay"),
    ] {
        let e = uv_feature_json(&d, None, q, delay, src).unwrap_err();
        assert_eq!(e.key, key);
    }
}
