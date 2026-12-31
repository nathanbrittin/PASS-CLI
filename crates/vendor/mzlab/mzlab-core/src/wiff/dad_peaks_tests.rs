#![allow(
    clippy::cast_possible_truncation,
    clippy::unwrap_used,
    clippy::indexing_slicing
)]
use super::*;

/// A run of 10 minutes at 0.02 min, 200..=400 nm: a solvent background that peaks at 210 nm at every time, plus a peak at each of `(rt, nm, height)`.
fn run(peaks: &[(f64, f64, f64)]) -> DadData {
    let time_min: Vec<f64> = (0..501).map(|i| f64::from(i) * 0.02).collect();
    let wavelengths_nm: Vec<f64> = (0..101).map(|j| 200.0 + 2.0 * f64::from(j)).collect();
    let matrix_mau: Vec<f32> = time_min
        .iter()
        .flat_map(|&t| {
            wavelengths_nm.iter().map(move |&w| {
                let solvent = 40.0 * (-((w - 210.0) / 15.0).powi(2)).exp();
                let analytes: f64 = peaks
                    .iter()
                    .map(|&(rt, nm, h)| {
                        h * (-((t - rt) / 0.08).powi(2)).exp() * (-((w - nm) / 20.0).powi(2)).exp()
                    })
                    .sum();
                (solvent + analytes + 0.01 * ((t * 977.0 + w * 13.0).sin())) as f32
            })
        })
        .collect();
    let twc_mau = time_min
        .iter()
        .enumerate()
        .map(|(i, _)| {
            let n = wavelengths_nm.len();
            matrix_mau[i * n..(i + 1) * n]
                .iter()
                .map(|v| f64::from(*v))
                .sum::<f64>()
                / n as f64
        })
        .collect();
    DadData {
        duration_min: 10.0,
        twc_mau,
        wl_start_nm: 200.0,
        wl_stop_nm: 400.0,
        wl_step_nm: 2.0,
        time_min,
        wavelengths_nm,
        matrix_mau,
    }
}

#[test]
fn each_peak_gets_its_own_lambda_max_not_the_solvents() {
    let d = run(&[(2.0, 254.0, 120.0), (5.0, 280.0, 300.0)]);
    let p = uv_peaks(&d, &PeakOpts::default()).unwrap();
    assert_eq!(p.len(), 2, "{p:?}");
    assert!((p[0].rt_min - 2.0).abs() < 0.03 && (p[1].rt_min - 5.0).abs() < 0.03);
    // the solvent peaks at 210 nm at every time: the edge rows are taken off, so it does not win
    assert!((p[0].lambda_max_nm - 254.0).abs() <= 2.0, "{p:?}");
    assert!((p[1].lambda_max_nm - 280.0).abs() <= 2.0, "{p:?}");
    assert!(p[1].height > p[0].height && p[0].abs_max > 100.0);
}

#[test]
fn a_band_trace_and_the_peak_cap_are_honoured() {
    let d = run(&[(2.0, 254.0, 120.0), (5.0, 400.0, 300.0)]);
    // at 254 nm the second analyte is far below the first: with the cap of one, only the highest of the band comes out
    let o = PeakOpts {
        nm: Some((252.0, 256.0)),
        max: 1,
        snr_min: 3.0,
    };
    let p = uv_peaks(&d, &o).unwrap();
    assert_eq!(p.len(), 1);
    assert!((p[0].rt_min - 2.0).abs() < 0.03);
}

#[test]
fn a_flat_run_has_no_peak_and_an_empty_matrix_is_none() {
    let flat = run(&[]);
    assert_eq!(uv_peaks(&flat, &PeakOpts::default()).unwrap().len(), 0);
    let mut empty = run(&[]);
    empty.time_min.clear();
    assert!(uv_peaks(&empty, &PeakOpts::default()).is_none());
}

/// `run` with the absorbance of the eluent rising by `rise` mAU at every wavelength between 3 and 9 min, as on a gradient.
fn on_a_gradient(peaks: &[(f64, f64, f64)], rise: f64) -> DadData {
    let mut d = run(peaks);
    let n = d.wavelengths_nm.len();
    for (i, t) in d.time_min.iter().enumerate() {
        let up = rise * ((t - 3.0) / 6.0).clamp(0.0, 1.0);
        d.twc_mau[i] += up;
        d.matrix_mau[i * n..(i + 1) * n]
            .iter_mut()
            .for_each(|v| *v += up as f32);
    }
    d
}

#[test]
fn a_peak_on_the_ramp_of_a_gradient_keeps_its_edges_and_its_area() {
    let peaks = [(2.0, 254.0, 60.0), (6.0, 280.0, 20.0)];
    let o = |nm| PeakOpts {
        nm,
        ..PeakOpts::default()
    };
    for nm in [None, Some((278.0, 282.0))] {
        let flat = uv_peaks(&run(&peaks), &o(nm)).unwrap();
        let ramp = uv_peaks(&on_a_gradient(&peaks, 30.0), &o(nm)).unwrap();
        assert_eq!((flat.len(), ramp.len()), (2, 2), "{ramp:?}");
        for (a, b) in flat.iter().zip(&ramp) {
            assert!((a.rt_min - b.rt_min).abs() < 0.03, "{a:?} {b:?}");
            assert!((a.area - b.area).abs() < 0.1 * a.area, "{a:?} {b:?}");
            assert!(b.right - b.left < 1.0, "{b:?}");
            assert_eq!(a.lambda_max_nm, b.lambda_max_nm);
        }
    }
}

#[test]
fn the_ramp_of_a_gradient_alone_is_no_peak() {
    let p = uv_peaks(&on_a_gradient(&[], 200.0), &PeakOpts::default()).unwrap();
    assert_eq!(p, Vec::new());
}

#[test]
fn a_one_point_spike_does_not_hide_the_peaks_of_the_trace() {
    let mut d = run(&[(2.0, 254.0, 120.0), (5.0, 280.0, 300.0)]);
    // a detector glitch between the two peaks, far above both
    d.twc_mau[175] += 5.0e3;
    let p = uv_peaks(&d, &PeakOpts::default()).unwrap();
    assert_eq!(p.len(), 2, "{p:?}");
    assert!((p[0].rt_min - 2.0).abs() < 0.03 && (p[1].rt_min - 5.0).abs() < 0.03);
    // the skipped spike is counted, and a trace without one counts none
    assert_eq!(uv_peaks_counted(&d, &PeakOpts::default()).unwrap().1, 1);
    let clean = run(&[(2.0, 254.0, 120.0), (5.0, 280.0, 300.0)]);
    assert_eq!(uv_peaks_counted(&clean, &PeakOpts::default()).unwrap().1, 0);
}

/// A trace of `n` points over 10 min, sigma 0.05 min: a peak of 900 mAU at 4 min, one of 300 right after it, one of 60 alone at 7 min.
fn crowded(n: usize, noise: f64) -> DadData {
    let time_min: Vec<f64> = (0..n).map(|i| 10.0 * i as f64 / n as f64).collect();
    let mut seed = 7_u64;
    let twc_mau: Vec<f64> = (time_min.iter())
        .map(|t| {
            let peak = |at: f64, h: f64| h * (-0.5 * ((t - at) / 0.05).powi(2)).exp();
            seed = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
            let even = (seed >> 11) as f64 / (1_u64 << 53) as f64 - 0.5;
            peak(4.0, 900.0) + peak(4.28, 300.0) + peak(7.0, 60.0) + noise * even
        })
        .collect();
    DadData {
        duration_min: 10.0,
        matrix_mau: twc_mau.iter().map(|v| *v as f32).collect(),
        twc_mau,
        time_min,
        wavelengths_nm: vec![254.0],
        wl_start_nm: 254.0,
        wl_stop_nm: 254.0,
        wl_step_nm: 1.0,
    }
}

#[test]
fn the_number_of_points_does_not_change_the_peaks_nor_their_areas() {
    // height x sigma (s) x sqrt(2 pi)
    let truth = [900.0, 300.0, 60.0].map(|h| h * 3.0 * (2.0 * std::f64::consts::PI).sqrt());
    for (n, noise) in [(1_500, 0.5), (30_000, 0.5), (12_000, 0.5), (12_000, 6.0)] {
        let p = uv_peaks(&crowded(n, noise), &PeakOpts::default()).unwrap();
        assert_eq!(p.len(), 3, "{n} {noise} {p:?}");
        for (p, area) in p.iter().zip(truth) {
            let off = p.area / area - 1.0;
            assert!(off.abs() < 0.12, "{n} {noise} {off} {p:?}");
        }
    }
}
