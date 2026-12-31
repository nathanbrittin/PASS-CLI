use super::*;

/// Invented constants: 1 V a scan from 202 V at scan 0 (100 V at scan 102), `K0 = 100 / V`.
fn law() -> TimsCal {
    TimsCal {
        model: 2,
        c: [1.0, 100.0, 200.0, 100.0, 1.0, 1.0, 0.0, 100.0, 0.0, 0.0],
    }
}

#[test]
fn the_mobility_falls_along_the_ramp() {
    let k = |n| law().k0(n).unwrap();
    assert!((k(2.0) - 2.0).abs() < 1e-12);
    assert!((k(102.0) - 1.0).abs() < 1e-12);
    let mut offset = law();
    offset.c[6] = 0.5;
    assert!((offset.k0(2.0).unwrap() - 1.0).abs() < 1e-12);
}

#[test]
fn a_negative_run_has_the_mobility_of_its_absolute_voltages() {
    let mut minus = law();
    minus.c[2] = -200.0;
    minus.c[3] = -100.0;
    for n in [0.0, 2.0, 102.0] {
        assert_eq!(minus.k0(n), law().k0(n));
    }
    assert_eq!(minus.k0(300.0), None);
}

#[test]
fn unusable_constants_give_no_mobility() {
    let mut other = law();
    other.model = 1;
    let mut nan = law();
    nan.c[7] = f64::NAN;
    for c in [other, nan, TimsCal::default()] {
        assert_eq!(c.k0(5.0), None);
        assert_eq!(c.ramp(3), None);
    }
    // below 0 V, past the end of the ramp
    assert_eq!(law().k0(300.0), None);
    assert_eq!(law().ramp(400), None);
}

#[test]
fn a_cut_has_the_mobility_of_its_precursor_or_of_its_middle() {
    let at = |p| law().of_cut(&[(2, 50), (60, 102)], p).unwrap().value;
    let is = |v: String, n: f64| {
        assert!((v.parse::<f64>().unwrap() - law().k0(n).unwrap()).abs() < 1e-12);
    };
    is(at(None), 52.0);
    is(at(Some(20.5)), 20.5);
    // a place outside the ranges is not of this spectrum
    is(at(Some(102.0)), 52.0);
    assert_eq!(law().of_cut(&[], None), None);
}

#[test]
fn the_points_keep_their_scan_and_overlapping_ranges_count_once() {
    // scan 0: TOF 7; scan 1: TOF 5 and 7; scan 2: TOF 7
    let p = Peaks {
        start: vec![0, 1, 3, 4],
        tof: vec![7, 5, 7, 7],
        int: vec![1, 2, 3, 4],
    };
    let ramp = law().ramp(3).unwrap();
    let f = points(&p, &[(1, 3), (0, 2)], &ramp, f64::from);
    assert_eq!(f.mz, [5.0, 7.0, 7.0, 7.0]);
    assert_eq!(f.intensity, vec![2.0, 1.0, 3.0, 4.0].into());
    assert_eq!(f.mobility, vec![ramp[1], ramp[0], ramp[1], ramp[2]].into());
    assert_eq!(points(&p, &[(2, 9)], &ramp, f64::from).mz, [7.0]);
}

#[test]
fn many_points_sort_as_few() {
    let mut v: Vec<(u32, u32, u32)> = (0..5000u32)
        .map(|i| (i.wrapping_mul(2_654_435_761) % 4096, i, 0))
        .collect();
    let mut want = v.clone();
    want.sort_by_key(|x| x.0);
    sort_by_key(&mut v, |x| x.0);
    assert_eq!(v, want);
}
