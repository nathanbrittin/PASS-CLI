//! The HR click: evidence per peak, the guard's reasons, force, and the golden text read by the wasm and CLI tests (tests/data/hr_click_golden.*).
//! Regenerate after a deliberate engine change: `MZLAB_BLESS=1 cargo test -p mzlab-core peakq_auto_click`.
use super::*;

/// 0.015 min sampling, a level of 500 counts, three Gaussians and deterministic noise (an LCG): nothing real.
pub(crate) fn trace() -> (Vec<f64>, Vec<f64>) {
    let mut seed = 20261206u64;
    let mut rnd = move || {
        seed = seed
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((seed >> 33) as f64 / (1u64 << 31) as f64) - 0.5
    };
    let rt: Vec<f64> = (0..400).map(|i| f64::from(i) * 0.015).collect();
    let g = |t: f64, c: f64, h: f64| h * (-((t - c) / 0.05).powi(2) / 2.0).exp();
    let y = rt
        .iter()
        .map(|&t| {
            (g(t, 1.0, 8.0e4) + g(t, 2.5, 2.0e4) + g(t, 4.5, 1.0e5) + 500.0 + 200.0 * rnd()).round()
        })
        .collect();
    (rt, y)
}

const DIR: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data");

/// The guards of the golden: the defaults, a strict one that refuses (min_points 200, min_sn 1e9) and the same forced.
pub(crate) const GUARDS: [[f64; 2]; 3] = [[5.0, 3.0], [200.0, 1e9], [200.0, 1e9]];

pub(crate) fn guard(i: usize) -> ClickGuard {
    ClickGuard {
        min_points: GUARDS[i][0] as usize,
        min_sn: GUARDS[i][1],
        reach: 0.25,
        force: i == 2,
    }
}

#[test]
fn every_peak_has_its_evidence_and_the_defaults_keep_them() {
    let (rt, y) = trace();
    let c = hr_click(
        &rt,
        &y,
        0.0,
        6.0,
        AutoParams::default(),
        &ClickGuard::default(),
    );
    assert_eq!(c.peaks.len(), 3);
    assert!(c.ok());
    for k in &c.peaks {
        assert!(k.ok() && k.refused.is_empty() && !k.forced);
        let sn = k.sn.unwrap();
        assert!(k.points >= 5 && sn > 3.0 && k.area > 0.0 && k.noise > 0.0);
        assert!((sn - k.height / k.noise).abs() < 1e-9);
        assert!(k.t0 < k.apex && k.apex < k.t1);
    }
    let apex: Vec<f64> = c
        .peaks
        .iter()
        .map(|k| (k.apex * 10.0).round() / 10.0)
        .collect();
    assert_eq!(apex, [1.0, 2.5, 4.5]);
    // the area is the engine's area in counts x s, the same windows as auto_integrate
    let raw = auto_integrate(&rt, &y, 0.0, 6.0, AutoParams::default());
    for (k, r) in c.peaks.iter().zip(&raw) {
        assert_eq!(k.area, r.area * 60.0);
        assert_eq!((k.peak.lo, k.peak.hi), (r.lo, r.hi));
    }
}

#[test]
fn a_strict_guard_refuses_with_its_reasons_and_force_keeps_them() {
    let (rt, y) = trace();
    let no = hr_click(&rt, &y, 0.0, 6.0, AutoParams::default(), &guard(1));
    assert!(!no.ok());
    assert!(no
        .peaks
        .iter()
        .all(|k| k.refused == ["points", "sn"] && !k.forced));
    let yes = hr_click(&rt, &y, 0.0, 6.0, AutoParams::default(), &guard(2));
    assert!(yes.ok());
    assert!(yes
        .peaks
        .iter()
        .all(|k| k.refused == ["points", "sn"] && k.forced));
    let j = yes.to_json();
    assert!(
        j.starts_with("{\"ok\":true,\"peaks\":[{\"ok\":true,\"t0\":"),
        "{j}"
    );
    assert!(j.contains("\"params\":{\"min_points\":200,\"min_sn\":1000000000,\"force\":true,\"hr_smooth\":5,\"hr_sn\":"), "{j}");
}

#[test]
fn a_flat_stretch_has_no_peak_and_is_not_ok() {
    let rt: Vec<f64> = (0..200).map(|i| f64::from(i) * 0.01).collect();
    let y: Vec<f64> = (0..200).map(|i| 300.0 + f64::from(i % 5)).collect();
    let c = hr_click(
        &rt,
        &y,
        0.0,
        2.0,
        AutoParams::default(),
        &ClickGuard::default(),
    );
    assert!(c.peaks.is_empty() && !c.ok());
    assert!(c
        .to_json()
        .starts_with("{\"ok\":false,\"peaks\":[],\"params\":"));
}

/// An HR XIC that is exactly zero between its peaks has no noise to measure: `sn` is null and never a reason, the other checks stay.
#[test]
fn a_trace_without_noise_has_no_sn_and_is_not_refused_for_it() {
    let rt: Vec<f64> = (0..400).map(|i| f64::from(i) * 0.015).collect();
    let y: Vec<f64> = rt
        .iter()
        .map(|&t| {
            let v = 1.0e5 * (-((t - 3.0) / 0.05).powi(2) / 2.0).exp();
            if v < 50.0 {
                0.0
            } else {
                v.round()
            }
        })
        .collect();
    let c = hr_click(
        &rt,
        &y,
        0.0,
        6.0,
        AutoParams::default(),
        &ClickGuard::default(),
    );
    assert_eq!(c.peaks.len(), 1);
    let k = &c.peaks[0];
    assert!(k.noise == 0.0 && k.sn.is_none() && k.refused.is_empty() && c.ok());
    assert!(
        c.to_json()
            .contains("\"noise\":0,\"sn\":null,\"refused\":[]"),
        "{}",
        c.to_json()
    );
}

/// The trace as CSV (what the CLI reads) and one JSON line per guard: the bytes every route must give.
#[test]
fn the_golden_is_the_engine() {
    let (rt, y) = trace();
    let mut csv = String::from("rt,y\n");
    for (a, b) in rt.iter().zip(&y) {
        csv += &format!("{a},{b}\n");
    }
    let mut golden = String::new();
    for i in 0..GUARDS.len() {
        golden += &hr_click(&rt, &y, 0.0, 6.0, AutoParams::default(), &guard(i)).to_json();
        golden += "\n";
    }
    let (pc, pg) = (
        format!("{DIR}/hr_click_golden.csv"),
        format!("{DIR}/hr_click_golden.txt"),
    );
    if std::env::var_os("MZLAB_BLESS").is_some() {
        std::fs::write(&pc, &csv).unwrap();
        std::fs::write(&pg, &golden).unwrap();
    }
    assert_eq!(
        std::fs::read_to_string(&pc).unwrap(),
        csv,
        "regenerate with MZLAB_BLESS=1"
    );
    assert_eq!(
        std::fs::read_to_string(&pg).unwrap(),
        golden,
        "regenerate with MZLAB_BLESS=1"
    );
}
