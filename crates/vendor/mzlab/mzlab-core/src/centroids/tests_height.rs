//! High-resolution profile runs: a scan stronger than the scans of the estimate is not saturated, and the value of a centroid is a height at every sampling.

use super::tests::Rng;
use super::*;

/// A Gaussian peak of height `h` and 25 mDa at m/z 500.1, `ppf` points per FWHM, over an offset of 10; `clip`: the ceiling of the detector.
fn peak(h: f64, ppf: f64, clip: f64) -> (Vec<f64>, Vec<f64>) {
    let (c, fw) = (500.1, 0.025);
    (0..(8.0 * ppf) as usize)
        .map(|j| c - 4.0 * fw + (j as f64 + 0.3) * fw / ppf)
        .map(|m| {
            let g = h * (-4.0 * std::f64::consts::LN_2 * ((m - c) / fw).powi(2)).exp();
            (m, g.min(clip) + 10.0)
        })
        .unzip()
}

fn params(ppf: f64, vmax: f64) -> Params {
    Params {
        mode: Mode::Continuous,
        unit: 1.0,
        step: 0.025 / ppf,
        w: 0.025,
        k: 3.0,
        vmax,
        area: false,
        wm: None,
    }
}

#[test]
fn a_scan_stronger_than_the_sampled_ones_is_not_saturated() {
    // the scans of the estimate stop at 0.6 of this apex: the points over that are the top of the peak
    for ppf in [6.0, 10.0, 30.0] {
        let (mz, y) = peak(1e5, ppf, f64::INFINITY);
        let cs = centroids(&mz, &y, &params(ppf, 6e4), &mut Buf::default());
        let c = cs
            .iter()
            .max_by(|a, b| a.value.total_cmp(&b.value))
            .unwrap();
        assert_eq!(c.flags & SATURATED, 0, "{ppf}: {cs:?}");
        assert!(((c.mz - 500.1) / 500.1 * 1e6).abs() < 1.0, "{ppf}: {c:?}");
        // a clipped top over the sampled maximum is still one saturated centroid
        let (mz, y) = peak(3e5, ppf, 1e5);
        let cs = centroids(&mz, &y, &params(ppf, 6e4), &mut Buf::default());
        let top: Vec<_> = cs.iter().filter(|c| c.value > 1e3).collect();
        assert_eq!(top.len(), 1, "{ppf}: {cs:?}");
        assert!(top[0].flags & SATURATED != 0, "{ppf}: {cs:?}");
    }
}

/// The estimate of a run of 12 scans with 30 ions of height 1e4 and FWHM `fw`, `ppf` points per FWHM, and the centroids of its first scan.
fn measured(fw: f64, ppf: f64) -> (Estimate, Vec<Centroid>) {
    let (mut rng, step) = (Rng(4), fw / ppf);
    let mut scans = Vec::new();
    for _ in 0..12 {
        let (mut mz, mut y) = (Vec::new(), Vec::new());
        for j in 0..30 {
            let (c, shift) = (200.05 + 11.013 * f64::from(j), rng.next());
            for i in 0..(12.0 * ppf) as usize {
                let m = c + (i as f64 + shift) * step - 6.0 * fw;
                let g = 1e4 * (-4.0 * std::f64::consts::LN_2 * ((m - c) / fw).powi(2)).exp();
                mz.push(m);
                y.push(g + 5.0 + 2.0 * rng.next());
            }
        }
        scans.push((mz, y));
    }
    let refs: Vec<_> = scans
        .iter()
        .map(|(a, b)| (a.as_slice(), b.as_slice()))
        .collect();
    let e = estimate(&refs, 0.7);
    let cs = centroids(&scans[0].0, &scans[0].1, &e.params, &mut Buf::default());
    (e, cs)
}

#[test]
fn a_centroid_is_a_height_whatever_the_points_per_width() {
    for ppf in [5.0, 9.0, 20.0] {
        let (e, cs) = measured(0.01, ppf);
        assert!(e.peaks >= 8 && !e.params.area, "{ppf}: {e:?}");
        assert_eq!(cs.len(), 30, "{ppf}");
        for c in &cs {
            assert!((c.value / 1e4 - 1.0).abs() < 0.15, "{ppf}: {c:?}");
        }
    }
}

#[test]
fn unit_resolution_keeps_the_values_its_floors_are_made_for() {
    for (ppf, area) in [(3.5, true), (5.0, true), (9.0, false), (12.0, false)] {
        let (e, cs) = measured(0.7, ppf);
        assert!(e.peaks >= 8 && e.params.area == area, "{ppf}: {e:?}");
        assert_eq!(cs.len(), 30, "{ppf}");
        assert!(cs.iter().all(|c| (c.value == c.area) == area), "{ppf}");
    }
}
