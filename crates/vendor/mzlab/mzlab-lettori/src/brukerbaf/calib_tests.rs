use super::*;
use crate::brukerbaf::common_baf::{ft, reference as reference_block, tof10, tof3, EASY};
use crate::brukerbaf::records::{Definition, Values};

fn close(a: f64, b: f64) {
    assert!((a / b - 1.0).abs() < 1e-14, "{a} {b}");
}

/// An acquisition that says whether the temperature compensation is on.
fn acquisition(on: Option<i64>, references: Vec<Vec<u8>>) -> (Acquisition, Vec<Segment>) {
    let mut a = Acquisition {
        references,
        ..Acquisition::default()
    };
    let name = "TOF_SwitchTempCompensation".to_string();
    a.definitions.insert(
        8,
        Definition {
            name,
            ..Definition::default()
        },
    );
    let list: Values = on.map(|v| (8, v.to_le_bytes())).into_iter().collect();
    let lists = vec![([0; 4], list)];
    (a, vec![Segment { number: 1, lists }])
}

#[test]
fn the_three_kinds_give_their_masses() {
    let c = parse(&tof10(EASY, 0.0, None)).unwrap();
    close(c.mz(0.0), 100.0);
    close(c.mz(2000.0), 144.0);
    close(parse(&tof10(EASY, 0.5, None)).unwrap().mz(0.0), 99.5);
    // the polynomial is subtracted inside its range and fades outside
    let c = parse(&tof3(EASY, (110.0, 150.0), &[0.25, 0.001], (30.0, 25.0))).unwrap();
    close(c.mz(2000.0), 144.0 - 0.25 - 0.144);
    close(c.mz(0.0), 100.0 - (0.25 + 0.11) * (-100.0f64).exp());
    let c = parse(&ft(1.0, 2e8, 1000, 1e6)).unwrap();
    close(c.mz(500.0), 2e8 / 500_001.0);
    assert!(c.is_ft());
}

/// Mode 5 of an FT-ICR: `f − c2 = c3 / m + c1 / m²`.
#[test]
fn a_second_order_term_of_an_ft_icr() {
    let mut p = ft(-20.0, 2e8, 1000, 1e6);
    p[4] = 5;
    // without the term it is the law of mode 4 with the other sign of the shift
    close(parse(&p).unwrap().mz(500.0), 2e8 / 500_020.0);
    p[8..16].copy_from_slice(&(-1e5f64).to_le_bytes());
    let c = parse(&p).unwrap();
    assert!(c.is_ft());
    for i in [0.0, 250.0, 500.0, 900.0] {
        let (m, f) = (c.mz(i), 1e6 * (1.0 - i / 1000.0));
        close(2e8 / m - 1e5 / (m * m), f + 20.0);
    }
    // no real mass, and a mode no file showed
    p[8..16].copy_from_slice(&(-1e12f64).to_le_bytes());
    assert_eq!(parse(&p), None);
    p[4] = 6;
    assert_eq!(parse(&p), None);
}

#[test]
fn a_quadratic_term_solves_the_time_of_flight() {
    // t = t0 + k1·x + q·x²
    let c = parse(&tof10([0.0, 1.0, 5.0, 1e6, 2.0], 0.0, None)).unwrap();
    let x = 12.0f64;
    close(c.mz(5.0 + 1000.0 * x + 2.0 * x * x), x * x);
}

/// The first programs wrote kind 3 without a polynomial: 56 bytes, the last 12 a count and a temperature. A long record cut anywhere else is no calibration.
#[test]
fn a_short_record_is_the_law_without_a_polynomial() {
    let long = tof3(EASY, (110.0, 150.0), &[0.25, 0.001], (30.0, 25.0));
    let c = parse(&long[..56]).unwrap();
    close(c.mz(0.0), 100.0);
    close(c.mz(2000.0), 144.0);
    for n in [40, 60, 72, 90, 96, 104] {
        assert_eq!(parse(&long[..n]), None, "{n}");
    }
}

#[test]
fn an_unknown_kind_or_a_cut_record_is_no_calibration() {
    assert_eq!(parse(&[7, 0, 0, 0, 1, 0, 0, 0]), None);
    let b = tof3(EASY, (0.0, 1.0), &[1.0], (1.0, 1.0));
    assert_eq!(parse(&b[..90]), None);
    let mut zero = EASY;
    zero[3] = 0.0;
    assert_eq!(parse(&tof10(zero, 0.0, None)), None);
}

#[test]
fn the_temperature_drift_is_applied_only_when_the_file_says_so() {
    // 10 and 2 ppm per degree, 3 and 5 degrees above the reference
    let own = tof10(EASY, 0.0, Some((33.0, 25.0)));
    let r = reference_block(EASY, (30.0, 20.0), (10.0, 2.0));
    let at = |on| {
        let (a, s) = acquisition(on, vec![r.clone()]);
        let first = parse(&own);
        Masses::new(&a, &s, first.as_ref(), &[], 1)
            .of(first.unwrap(), 1)
            .mz(0.0)
    };
    // m/z grows as k: (t / k1)² = t² · k · 1e-12
    close(at(Some(1)), 100.0 * (1.0 - 40e-6));
    close(at(Some(0)), 100.0);
    close(at(None), 100.0);
}

#[test]
fn the_recalibration_replaces_the_constants_and_keeps_the_drift() {
    let first = parse(&tof10(EASY, 0.0, None));
    let mut again = EASY;
    again[3] *= 1.0 + 20e-6;
    let mut ami = b"some text before it".to_vec();
    ami.extend(tof10(again, 0.0, None));
    ami.extend([0; 300]);
    let (a, s) = acquisition(Some(0), Vec::new());
    let m = Masses::new(&a, &s, first.as_ref(), &ami, 1);
    assert!(m.recalibrated());
    close(
        m.of(first.clone().unwrap(), 1).mz(0.0),
        100.0 * (1.0 + 20e-6),
    );
    // a calibration of another digitizer step is not of this run
    again[1] = 0.5;
    let m = Masses::new(&a, &s, first.as_ref(), &tof10(again, 0.0, None), 1);
    assert!(!m.recalibrated());
    close(m.of(first.unwrap(), 1).mz(0.0), 100.0);
}

#[test]
fn a_repeated_reference_is_not_a_recalibration() {
    let first = parse(&tof10(EASY, 0.0, Some((33.0, 25.0))));
    let block = reference_block(EASY, (30.0, 20.0), (10.0, 2.0));
    let (a, s) = acquisition(Some(0), vec![block.clone()]);
    let with = |b: &[u8]| {
        let mut ami = b"some text before it".to_vec();
        ami.extend(b);
        Masses::new(&a, &s, first.as_ref(), &ami, 1)
    };
    let m = with(&block);
    assert!(m.unchanged() && !m.recalibrated());
    close(m.of(first.clone().unwrap(), 1).mz(0.0), 100.0);
    // other constants are a recalibration this program does not apply: it has to say so
    let mut other = EASY;
    other[3] *= 1.0 + 20e-6;
    assert!(!with(&reference_block(other, (30.0, 20.0), (10.0, 2.0))).unchanged());
    assert!(!with(&[]).unchanged());
}

#[test]
fn a_lock_mass_gives_each_spectrum_its_own_constants() {
    let first = parse(&tof10(EASY, 0.0, None));
    let one = |ppm: f64| {
        let mut c = EASY;
        c[3] *= 1.0 + 1e-6 * ppm;
        tof10(c, 0.0, None)
    };
    // the calibration of the run far before, then one for each of the four spectra
    let mut ami = one(50.0);
    ami.extend([0; 77]);
    for ppm in [1.0, 2.0, 3.0, 4.0] {
        ami.extend(one(ppm));
    }
    let (a, s) = acquisition(Some(0), Vec::new());
    let m = Masses::new(&a, &s, first.as_ref(), &ami, 4);
    close(
        m.of(first.clone().unwrap(), 1).mz(0.0),
        100.0 * (1.0 + 1e-6),
    );
    close(
        m.of(first.clone().unwrap(), 4).mz(0.0),
        100.0 * (1.0 + 4e-6),
    );
    // a list of another length is not one for each: the first calibration serves them all
    let m = Masses::new(&a, &s, first.as_ref(), &ami, 9);
    assert!(m.each.is_empty());
    close(m.of(first.unwrap(), 4).mz(0.0), 100.0 * (1.0 + 50e-6));
}
