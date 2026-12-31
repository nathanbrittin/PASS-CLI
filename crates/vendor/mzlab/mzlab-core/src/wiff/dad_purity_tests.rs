#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    clippy::cast_precision_loss
)]
use super::*;

/// A standard normal number for each cell (Box-Muller on a hash of the cell): the same noise in every run.
fn gauss(t: f64, w: f64) -> f64 {
    let h = |k: u64| {
        // splitmix64 of the cell and the draw
        let mut x = ((t * 1000.0).round() as u64)
            .wrapping_mul(0x9E37_79B9_7F4A_7C15)
            .wrapping_add((w as u64).wrapping_mul(0xC2B2_AE3D_27D4_EB4F))
            .wrapping_add(k.wrapping_mul(0x1656_67B1_9E37_79F9));
        x = (x ^ (x >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        x = (x ^ (x >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        x ^= x >> 31;
        ((x >> 11) as f64 + 0.5) / (1u64 << 53) as f64
    };
    (-2.0 * h(1).ln()).sqrt() * (std::f64::consts::TAU * h(2)).cos()
}

/// A run of 4 minutes at 0.01 min, 200..=400 nm, a flat solvent background and a little noise, plus a peak at each of `(rt, nm, height)` (numbers invented).
fn run(peaks: &[(f64, f64, f64)]) -> DadData {
    let time_min: Vec<f64> = (0..401).map(|i| f64::from(i) * 0.01).collect();
    let wavelengths_nm: Vec<f64> = (0..101).map(|j| 200.0 + 2.0 * f64::from(j)).collect();
    let matrix_mau: Vec<f32> = time_min
        .iter()
        .flat_map(|&t| {
            wavelengths_nm.iter().map(move |&w| {
                let analytes: f64 = peaks
                    .iter()
                    .map(|&(rt, nm, h)| {
                        h * (-((t - rt) / 0.06).powi(2)).exp() * (-((w - nm) / 18.0).powi(2)).exp()
                    })
                    .sum();
                (5.0 + analytes + 0.05 * gauss(t, w)) as f32
            })
        })
        .collect();
    DadData {
        duration_min: 4.0,
        twc_mau: vec![0.0; time_min.len()],
        wl_start_nm: 200.0,
        wl_stop_nm: 400.0,
        wl_step_nm: 2.0,
        time_min,
        wavelengths_nm,
        matrix_mau,
    }
}

fn ask(set: &str) -> Ask {
    Ask {
        rt0: 1.7,
        rt1: 2.5,
        nm0: f64::NAN,
        nm1: f64::NAN,
        set: set.into(),
    }
}

fn doc(d: &DadData, set: &str) -> crate::json::Value {
    parse(purity_json(d, &ask(set)).unwrap().as_bytes()).unwrap()
}

fn sum(v: &crate::json::Value, k: &str) -> f64 {
    v.get("summary")
        .and_then(|s| s.get(k))
        .and_then(crate::json::Value::f64)
        .unwrap()
}

#[test]
fn a_pure_peak_stays_within_the_noise_threshold() {
    let v = doc(&run(&[(2.0, 254.0, 100.0)]), "");
    assert_eq!(
        sum(&v, "n_over"),
        0.0,
        "{}",
        purity_json(&run(&[(2.0, 254.0, 100.0)]), &ask("")).unwrap()
    );
    assert!(sum(&v, "n_compared") >= 10.0);
    assert!(sum(&v, "min_similarity") > 0.999);
    assert_eq!(
        v.get("threshold").and_then(crate::json::Value::str),
        Some("noise")
    );
    assert!((v.get("apex_rt").and_then(crate::json::Value::f64).unwrap() - 2.0).abs() < 0.011);
}

#[test]
fn a_hidden_shoulder_of_another_spectrum_goes_over_it() {
    let d = run(&[(2.0, 254.0, 100.0), (2.12, 300.0, 30.0)]);
    let v = doc(&d, "");
    assert!(
        sum(&v, "n_over") >= 3.0,
        "{}",
        purity_json(&d, &ask("")).unwrap()
    );
    assert!(sum(&v, "max_angle_deg") > sum(&v, "threshold_at_max_deg"));
    // a typed threshold replaces the noise one and is logged as given
    let v = doc(&d, "{\"threshold_deg\":89}");
    assert_eq!(sum(&v, "n_over"), 0.0);
    assert_eq!(
        v.get("threshold").and_then(crate::json::Value::str),
        Some("given")
    );
}

#[test]
fn bad_requests_are_refused_with_their_key() {
    let d = run(&[(2.0, 254.0, 100.0)]);
    for (set, key) in [
        ("{\"nope\":1}", "err.dad.purityParam"),
        ("{\"min_rel\":1.5}", "err.dad.purityValue"),
        ("{\"noise_factor\":0.5}", "err.dad.purityValue"),
    ] {
        assert_eq!(purity_json(&d, &ask(set)).unwrap_err().key, key);
    }
    let few = Ask {
        rt0: 2.0,
        rt1: 2.005,
        ..ask("")
    };
    assert_eq!(purity_json(&d, &few).unwrap_err().key, "err.dad.purityRows");
    let narrow = Ask {
        nm0: 250.0,
        nm1: 251.0,
        ..ask("")
    };
    assert_eq!(
        purity_json(&d, &narrow).unwrap_err().key,
        "err.dad.purityNm"
    );
}
