use super::*;

const ONE: Made = Made {
    scans: 1,
    ppm: 0.0,
    own: None,
};

/// A TOF-like axis: the spacing grows with the square root of m/z.
fn axis(from: f64, n: usize) -> Vec<f64> {
    let r = from.sqrt();
    (0..n).map(|i| (r + 2e-4 * i as f64).powi(2)).collect()
}
fn peak(mz: &[f64], at: f64, fwhm: f64, h: f64) -> Vec<f64> {
    mz.iter()
        .map(|m| h * (-4.0 * std::f64::consts::LN_2 * ((m - at) / fwhm).powi(2)).exp())
        .collect()
}

#[test]
fn a_peak_at_high_mz_has_no_zero_inside_and_one_on_each_side() {
    // shortest gap at m/z 100; at m/z 900 the points are three times further apart
    let (mut mz, mut y) = (axis(100.0, 9), vec![5.0; 9]);
    let high = axis(900.0, 9);
    y.extend(peak(&high, high[4], 0.04, 1000.0));
    mz.extend(&high);
    let step = mz[1] - mz[0];
    let (lm, ly) = hr_zeros(&mz, &y, step, ONE);
    assert_eq!(lm.len(), mz.len() + 2, "{lm:?}");
    let zeros: Vec<f64> = lm
        .iter()
        .zip(&ly)
        .filter(|(_, v)| **v == 0.0)
        .map(|(m, _)| *m)
        .collect();
    assert!(
        zeros[0] > mz[8] && zeros[0] < 100.1 && zeros[1] < high[0] && zeros[1] > 899.9,
        "{zeros:?}"
    );
    let (pm, py) = hr_peaks(&mz, &y, step, ONE, 0.01);
    assert_eq!(py, [1000.0]);
    assert!((pm[0] - high[4]).abs() < 1e-3, "{pm:?}");
}

#[test]
fn two_ions_of_one_nominal_mass_are_two_peaks_with_the_height_of_the_line() {
    let mz = axis(500.05, 40);
    let (a, b) = (
        peak(&mz, 500.10, 0.03, 800.0),
        peak(&mz, 500.25, 0.03, 300.0),
    );
    let y: Vec<f64> = a.iter().zip(&b).map(|(a, b)| a + b).collect();
    let (pm, py) = hr_peaks(&mz, &y, 0.0, ONE, 0.002);
    assert_eq!(pm.len(), 2, "{pm:?}");
    assert!(
        (pm[0] - 500.10).abs() < 2e-3 && (pm[1] - 500.25).abs() < 2e-3,
        "{pm:?}"
    );
    assert_eq!(py[0], y.iter().copied().fold(0.0, f64::max));
}

#[test]
fn single_points_far_apart_are_peaks_of_their_own_with_a_zero_on_each_side() {
    let (mz, y) = ([200.0, 200.3, 200.9, 201.4], [3.0, 1.0, 2.0, 4.0]);
    let (lm, ly) = hr_zeros(&mz, &y, 0.004, ONE);
    assert_eq!(lm.len(), 4 + 6);
    assert!(ly.windows(2).all(|w| w[0] == 0.0 || w[1] == 0.0), "{ly:?}");
    assert_eq!(hr_peaks(&mz, &y, 0.004, ONE, 0.0).1, y);
}

// the scans of an Orbitrap move by a fraction of a point: their mean has teeth, not peaks
#[test]
fn the_teeth_of_a_mean_of_scans_are_one_peak() {
    let one: Vec<f64> = (0..12).map(|i| 400.0 + 0.002 * f64::from(i)).collect();
    let (mut mz, mut y) = (vec![], vec![]);
    for (m, h) in one.iter().zip(peak(&one, one[6], 0.008, 900.0)) {
        mz.extend([*m, m + 0.0006]);
        y.extend([h, h / 9.0]);
    }
    assert!(hr_peaks(&mz, &y, 0.0005, ONE, 0.002).0.len() > 1);
    assert_eq!(
        hr_peaks(
            &mz,
            &y,
            0.0005,
            Made {
                scans: 2,
                ppm: 5.0,
                own: None
            },
            0.002
        )
        .0
        .len(),
        1
    );
}

// a TOF that counts ions: the noise of a few counts makes valleys that are not there
#[test]
fn the_noise_of_a_few_counts_does_not_split_a_peak() {
    let mz: Vec<f64> = (0..9).map(|i| 800.0 + 0.012 * f64::from(i)).collect();
    let y = [6.0, 14.0, 30.0, 14.0, 29.0, 31.0, 13.0, 12.0, 4.0];
    assert_eq!(hr_peaks(&mz, &y, 0.0, ONE, 0.002).0.len(), 1);
    // the same shape with a hundred times the counts, or in values that are no counts, is two tops
    let more: Vec<f64> = y.iter().map(|v| v * 100.0).collect();
    assert_eq!(hr_peaks(&mz, &more, 0.0, ONE, 0.002).0.len(), 2);
    let scaled: Vec<f64> = y.iter().map(|v| v * 0.137).collect();
    assert_eq!(hr_peaks(&mz, &scaled, 0.0, ONE, 0.002).0.len(), 2);
    // the mean of ten scans of those counts
    let mean: Vec<f64> = y.iter().map(|v| v / 10.0).collect();
    assert_eq!(
        hr_peaks(
            &mz,
            &mean,
            0.0,
            Made {
                scans: 10,
                ppm: 0.0,
                own: None
            },
            0.002
        )
        .0
        .len(),
        1
    );
}

/// The points of scans `shift` apart, each of `share` of the ion at 364.0737, with 4 mDa between the points of one; the step read from them.
fn moved(scans: &[(f64, f64)]) -> (Vec<f64>, Vec<f64>, Own) {
    let mut points: Vec<(f64, f64, usize)> = Vec::new();
    for (k, (shift, share)) in scans.iter().enumerate() {
        let mz: Vec<f64> = (0..12)
            .map(|i| 364.05 + shift + 0.004 * f64::from(i))
            .collect();
        let y = peak(&mz, 364.0737, 0.0165, 1e6 * share);
        points.extend(mz.iter().zip(y).map(|(m, y)| (*m, y + 0.25, k)));
    }
    points.sort_by(|a, b| a.0.total_cmp(&b.0));
    let own = Own::of(scans.len(), points.iter().map(|p| (p.2, p.0)));
    let (mz, y) = points.iter().map(|p| (p.0, p.1)).unzip();
    (mz, y, own)
}

#[test]
fn scans_whose_points_moved_make_one_peak_and_no_zero_inside() {
    for scans in [
        &[(0.0, 0.95), (0.0005, 0.05)][..],
        &[(0.0, 0.95), (0.002, 0.05)],
        &[(0.0, 0.5), (0.0012, 0.04), (0.0025, 0.06), (0.0031, 0.4)],
    ] {
        let (mz, y, own) = moved(scans);
        let made = Made {
            scans: scans.len(),
            ppm: 5.0,
            own: Some(&own),
        };
        let (pm, py) = hr_peaks(&mz, &y, 0.0016, made, 0.002);
        assert_eq!(pm.len(), 1, "{scans:?}: {pm:?} {py:?}");
        assert!((pm[0] - 364.0737).abs() < 0.002, "{scans:?}: {pm:?}");
        let line = hr_zeros(&mz, &y, 0.0016, made).1;
        assert!(line.iter().all(|v| *v > 0.0), "{scans:?}: {line:?}");
    }
}

#[test]
fn scans_on_one_grid_keep_their_valleys_and_their_gaps() {
    let made = |own| Made {
        scans: 4,
        ppm: 5.0,
        own: Some(own),
    };
    // the lowest point between two ions is a valley, also when it is alone
    let mz: Vec<f64> = (0..9).map(|i| 872.32 + 0.0092 * f64::from(i)).collect();
    let own = Own::of(4, mz.iter().flat_map(|m| (0..4).map(|k| (k, *m))));
    for y in [
        [
            900.5, 4100.5, 5300.5, 3200.5, 2200.5, 6200.5, 8700.5, 13200.5, 6000.5,
        ],
        [
            90.5, 5000.5, 9000.5, 4500.5, 500.5, 4600.5, 9100.5, 4700.5, 80.5,
        ],
    ] {
        assert_eq!(
            hr_peaks(&mz, &y, 0.0016, made(&own), 0.002).0.len(),
            2,
            "{y:?}"
        );
    }
    // three weak ions of a TOF, no point between them: 30 ppm are more than its step
    let mz = [387.2286, 387.2322, 387.2404, 387.2440, 387.2522, 387.2558];
    let own = Own::of(4, mz.iter().map(|m| (0, *m)));
    let y = [36.5, 20.5, 61.5, 30.5, 25.5, 12.5];
    assert_eq!(hr_peaks(&mz, &y, 0.0016, made(&own), 0.002).0.len(), 3);
}
