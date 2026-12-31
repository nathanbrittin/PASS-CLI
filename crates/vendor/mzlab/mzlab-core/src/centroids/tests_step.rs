//! The step of the grid: two points a ten-millionth of a Da apart (Orbitrap profiles hold a few) do not change the unit or the width of a file, and every
//! other grid keeps the step it had. A width measured on a few lone peaks gives way to the one of the thousands of the file.

use super::params::step_and_grid;
use super::tests::Rng;
use super::*;

type Scans = Vec<(Vec<f64>, Vec<f64>)>;

fn refs(scans: &Scans) -> Vec<(&[f64], &[f64])> {
    scans
        .iter()
        .map(|(a, b)| (a.as_slice(), b.as_slice()))
        .collect()
}

/// An Orbitrap-like run: 12 scans of 20 peaks, about four points per width, a spacing that grows with m/z, zeros around the peaks.
fn orbitrap() -> Scans {
    let mut rng = Rng(8);
    (0..12)
        .map(|_| {
            let (mut mz, mut y) = (Vec::new(), Vec::new());
            for j in 0..20 {
                let c = 150.0 + 40.0 * f64::from(j) + rng.next();
                let fw = c / 60_000.0 * (c / 400.0).sqrt();
                let mut m = c - (4.0 + rng.next() * 0.2) * fw;
                while m < c + 4.0 * fw {
                    let g = 1e5 * (-4.0 * std::f64::consts::LN_2 * ((m - c) / fw).powi(2)).exp();
                    mz.push(m);
                    y.push(if g > 50.0 {
                        g + 100.0 * rng.next()
                    } else {
                        0.0
                    });
                    m += fw / 4.0;
                }
            }
            (mz, y)
        })
        .collect()
}

#[test]
fn two_points_a_ten_millionth_apart_leave_the_file_as_it_is() {
    let clean = orbitrap();
    let mut slipped = clean.clone();
    let k = slipped[5].1.iter().rposition(|&v| v == 0.0).unwrap();
    let twin = slipped[5].0[k] + 1e-7;
    slipped[5].0.insert(k + 1, twin);
    slipped[5].1.insert(k + 1, 0.0);
    let (a, b) = (estimate(&refs(&clean), 0.7), estimate(&refs(&slipped), 0.7));
    assert!(a.peaks >= 8 && !a.regular && !b.regular, "{a:?} {b:?}");
    assert!(
        (b.params.step / a.params.step - 1.0).abs() < 0.01,
        "{a:?} {b:?}"
    );
    assert_eq!(
        (a.params.wb(), a.params.area),
        (b.params.wb(), b.params.area)
    );
    // the centroids of a scan have the same m/z and the same unit in the two files
    let (mz, y) = &clean[2];
    let of = |e: &Estimate| centroids(mz, y, &e.params, &mut Buf::default());
    let (ca, cb) = (of(&a), of(&b));
    assert_eq!(ca.len(), cb.len());
    for (x, z) in ca.iter().zip(&cb) {
        assert!(
            (x.mz - z.mz).abs() < 1e-6 && (x.value / z.value - 1.0).abs() < 1e-3,
            "{x:?} {z:?}"
        );
    }
}

/// 12 scans of `n` crowded peaks, 0.9 Da apart and about four points wide, and one lone peak twice as wide and `lone` times as high.
fn crowded(n: u32, lone: f64) -> Scans {
    let mut rng = Rng(17);
    (0..12)
        .map(|_| {
            let (mut mz, mut y) = (Vec::new(), Vec::new());
            let step = 0.001;
            let crowd = (0..n).map(|j| (200.0 + 0.9 * f64::from(j), 0.004, 1.0));
            for (at, fw, k) in crowd.chain([(600.0, 0.008, lone)]) {
                let (c, h) = (at + 0.3 * rng.next(), k * 1e5 * (1.0 + rng.next()));
                for i in -14..=14 {
                    let m = c + f64::from(i) * step * (1.0 + 0.1 * rng.next() / 14.0);
                    let g = h * (-4.0 * std::f64::consts::LN_2 * ((m - c) / fw).powi(2)).exp();
                    mz.push(m);
                    y.push(if g > 50.0 {
                        g + 100.0 * rng.next()
                    } else {
                        0.0
                    });
                }
            }
            (mz, y)
        })
        .collect()
}

#[test]
fn a_few_lone_peaks_do_not_give_the_width_of_a_crowded_file() {
    let e = estimate(&refs(&crowded(300, 1.0)), 0.7);
    assert!(e.peaks > 1000, "{e:?}");
    assert!((e.params.w / 0.004 - 1.0).abs() < 0.3, "{e:?}");
    assert!(!e.params.area, "{e:?}");
}

#[test]
fn a_few_lone_peaks_do_not_give_the_width_of_a_sparse_file() {
    // the lone peak of each scan passes for isolated at the fallback width; the narrower search finds seven times as many
    let e = estimate(&refs(&crowded(6, 20.0)), 0.7);
    assert!(e.peaks > 48, "{e:?}");
    assert!((e.params.w / 0.004 - 1.0).abs() < 0.3, "{e:?}");
}

/// The step and the regularity as they were before a stray distance was left out.
fn before(scans: &[(&[f64], &[f64])]) -> (f64, bool) {
    let mut d: Vec<f64> = scans
        .iter()
        .flat_map(|(mz, _)| mz.windows(2).map(|w| w[1] - w[0]))
        .filter(|&x| x > 0.0)
        .collect();
    d.sort_by(f64::total_cmp);
    let min = d[0];
    let regular = d.iter().all(|&x| {
        let q = x / min;
        (q - q.round()).abs() <= 0.01 * q.round().max(1.0)
    });
    (if regular { min } else { d[(d.len() - 1) / 2] }, regular)
}

#[test]
fn every_other_grid_keeps_its_step_bit_for_bit() {
    let mut rng = Rng(21);
    let mut runs = vec![("orbitrap", orbitrap())];
    // counts on a 0.06 Da grid: every point, one in 8, one in 40 (the median distance is then far over the step)
    for (name, keep) in [("full", 1.0), ("sparse", 0.125), ("very sparse", 0.025)] {
        let scan = |rng: &mut Rng| -> (Vec<f64>, Vec<f64>) {
            (0..15_000)
                .filter(|_| rng.next() < keep)
                .map(|j| (50.0 + 0.06 * f64::from(j), 1.0))
                .unzip()
        };
        runs.push((name, (0..6).map(|_| scan(&mut rng)).collect()));
    }
    // a time of flight: the spacing grows with the square root of m/z
    let tof = (0..20_000)
        .map(|j| ((10.0 + 0.0008 * f64::from(j)).powi(2), 1.0))
        .unzip();
    runs.push(("time of flight", vec![tof]));
    for (name, scans) in &runs {
        let (now, then) = (step_and_grid(&refs(scans)), before(&refs(scans)));
        assert_eq!(
            (now.0.to_bits(), now.1),
            (then.0.to_bits(), then.1),
            "{name}"
        );
    }
}
