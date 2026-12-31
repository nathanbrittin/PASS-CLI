use super::*;

/// A compound peak: 12 scans of 0.04 min (a scan in every cell of 0.05 min) from `rt0` at one m/z, a Gaussian-ish profile of height `h`.
fn peak(rt0: f64, mz: f64, h: f64, out: &mut Vec<(f64, f64, f64)>) {
    for i in 0..12 {
        let w = 1.0 - ((i as f64 - 5.5) / 6.0).powi(2);
        out.push((rt0 + 0.04 * i as f64, mz, h * w));
    }
}

/// A file of steady background and a set of compounds `(rt, mz, height)`.
fn file(hr: bool, comps: &[(f64, f64, f64)], scale: f64) -> Cells {
    let mut p = Vec::new();
    // a persistent set of 300 signals, so the scale and the floor have something to read
    for i in 0..300 {
        peak(
            1.0 + (i % 20) as f64 * 0.5,
            150.0 + i as f64 * 1.37,
            1.0e5 * scale * (1.0 + (i % 7) as f64),
            &mut p,
        );
    }
    // noise: weak cells across the run
    for i in 0..4000 {
        p.push((
            0.5 + i as f64 * 0.0049,
            120.0 + (i % 331) as f64 * 1.11,
            50.0 * scale,
        ));
    }
    for &(rt, mz, h) in comps {
        peak(rt, mz, h * scale, &mut p);
    }
    Cells::from_peaks(hr, p)
}

#[test]
fn a_new_compound_is_found_and_a_replicate_has_none() {
    let a = file(true, &[], 1.0);
    let b = file(true, &[(4.0, 301.1234, 5.0e6)], 1.0);
    let c = compare(&b, &a);
    assert_eq!(c.more.len(), 1);
    assert!(c.less.is_empty());
    assert!((c.more[0].mz - 301.1234).abs() < 0.01 && (c.more[0].rt - 4.3).abs() < 0.2);
    let same = compare(&a, &file(true, &[], 1.0));
    assert!(same.more.is_empty() && same.less.is_empty());
}

#[test]
fn a_vanished_compound_is_gone_and_a_weaker_file_is_not_a_change() {
    let a = file(true, &[(6.0, 402.2222, 4.0e6)], 1.0);
    let b = file(true, &[], 0.5);
    let c = compare(&b, &a);
    assert_eq!(c.less.len(), 1);
    assert!(c.more.is_empty());
    assert!((c.scale - 2.0).abs() < 0.3 || (c.scale - 0.5).abs() < 0.3);
}

#[test]
fn a_shift_of_retention_time_is_not_a_change() {
    let a = file(true, &[(4.0, 301.1234, 5.0e6)], 1.0);
    let b = file(true, &[(4.08, 301.1234, 5.0e6)], 1.0);
    let c = compare(&b, &a);
    assert!(c.more.is_empty() && c.less.is_empty());
}

#[test]
fn unit_resolution_works_on_nominal_masses() {
    let a = file(false, &[], 1.0);
    let b = file(false, &[(4.0, 301.0, 5.0e6)], 1.0);
    let c = compare(&b, &a);
    assert_eq!(c.more.len(), 1);
    assert_eq!(c.more[0].mz, 301.0);
}
