use super::*;
use crate::brukerflex::common_flex::{fine, Shot};

fn of(s: &Shot) -> Result<Calibration> {
    Calibration::new(&Params::new(s.parameters().as_bytes()))
}

fn close(a: f64, b: f64) {
    assert!((a / b - 1.0).abs() < 1e-12, "{a} {b}");
}

#[test]
fn the_time_of_flight_with_and_without_its_quadratic_term() {
    let mut s = Shot::ms("0_B1/1/1SRef", 1);
    let c = of(&s).unwrap();
    // 20 000 + 2 * 50 - 100 = 500 * 40
    close(c.mz(50).unwrap(), 1600.0);
    assert_eq!((c.name(), c.is_lift()), ("TOF", false));
    // 500 x - 0.05 x^2 + 100 = t: x = 40 at 20 020 ns
    s.ml[2] = -0.05;
    close(of(&s).unwrap().mz(10).unwrap(), 1600.0);
    // no ion before time zero
    s.delay = 90.0;
    let c = of(&s).unwrap();
    assert_eq!((c.mz(0), c.mz(5)), (None, None));
    assert!(c.mz(6).is_some());
}

#[test]
fn the_time_of_flight_with_a_cubic_term_and_a_shift() {
    let mut s = Shot::ms("0_B1/1/1SRef", 1);
    // t = 100 + 500 y - 0.05 y^2 + 0.002 y^3 and y = sqrt(m/z + 4): 20 148 ns at y = 40
    s.delay = 20_000.0;
    s.calibrator = "V3.0CCalibrator 12 1 0 0 -1 1 V1.0CTOF2CalibrationConstants 20000 2 100 4000000 -0.05 0.002 4 2 V1.0CTOF2CalibrationConstants 0 0 0 0 0 0 0 -1".into();
    let c = of(&s).unwrap();
    close(c.mz(74).unwrap(), 1596.0);
    assert_eq!(
        (c.name(), c.unknown_kind.as_deref()),
        ("TOF with a cubic term", None)
    );
    // constants cut short: those of the file, with the warning
    s.calibrator = "V3.0CCalibrator 12 1 0 0 -1 1 V1.0CTOF2CalibrationConstants 20000 2 100".into();
    assert_eq!(of(&s).unwrap().unknown_kind.as_deref(), Some("12"));
}

#[test]
fn the_start_and_the_step_are_the_exact_ones_of_the_constants() {
    // `DELAY` is a whole number: at 20 000.4 ns and 2 ns steps the time of sample 74 is 20 148.4
    let mut s = Shot::ms("0_B1/1/1SRef", 1);
    s.calibrator =
        "V3.0CCalibrator 12 1 0 0 -1 1 V1.0CTOF2CalibrationConstants 20000.4 2 100 4000000 0 0 0 2"
            .into();
    close(
        of(&s).unwrap().mz(74).unwrap(),
        (20_048.4f64 / 500.0).powi(2),
    );
    // a start that is another one is not of this spectrum
    s.calibrator = s.calibrator.replace("20000.4", "20003");
    close(
        of(&s).unwrap().mz(74).unwrap(),
        (20_048.0f64 / 500.0).powi(2),
    );
    // `DW` has eight digits
    s.calibrator = s.calibrator.replace("20003", "20000.4");
    s = s.with("DW", "2.0000001");
    close(
        of(&s).unwrap().mz(74).unwrap(),
        (20_048.4f64 / 500.0).powi(2),
    );
}

#[test]
fn the_high_precision_correction_fades_outside_its_range() {
    let mut s = Shot::ms("0_B1/1/1SRef", 1);
    s.calibrator = fine();
    let c = of(&s).unwrap();
    close(c.mz(50).unwrap(), 1600.0 - 0.34);
    // m/z 1700.64 is past the end of the range
    let i = 0.5 * (1700.64f64.sqrt() * 500.0 - 19_900.0);
    let k = i.round() as usize;
    let m = ((19_900.0 + 2.0 * k as f64) / 500.0).powi(2);
    let d = m - 1700.0;
    assert!(d > 0.3);
    close(c.mz(k).unwrap(), m - (0.5 - 0.0001 * m) * (-d * d).exp());
    // far outside, and when the file says not to use it
    close(c.mz(1400).unwrap(), (22_700.0f64 / 500.0).powi(2));
    close(
        of(&s.with("HPClUse", "no")).unwrap().mz(50).unwrap(),
        1600.0,
    );
}

#[test]
fn a_lift_spectrum_uses_the_polynomial_of_its_own_precursor() {
    let c = of(&Shot::lift("0_B1/1/650.5.LIFT/1SRef", 1, 650.5)).unwrap();
    assert!(c.is_lift());
    assert_eq!(c.name(), "LIFT");
    // from the calibrated time (5000), not the one of the method (4984)
    // t - 5000 = 10 + 500 * 20 + 0.5 * 400
    let i = 5000 + 10 + 10_000 + 200 - 9000;
    close(c.mz(i).unwrap(), 400.0);
    // before x = 10 the tangent there: 5060 ns and 510 ns for each unit
    let t = 5000.0 + 5060.0 - 510.0;
    close(c.mz((t - 9000.0) as usize).unwrap(), 81.0);
    // after x = 30 the tangent there: 15 460 ns and 530
    let t = 5000.0 + 15_460.0 + 530.0;
    close(c.mz((t - 9000.0) as usize).unwrap(), 961.0);
}

#[test]
fn an_unknown_or_missing_calibration() {
    let mut s = Shot::ms("0_B1/1/1SRef", 1);
    s.calibrator = "V9.0CCalibrator 77 1".into();
    let c = of(&s).unwrap();
    assert_eq!(c.unknown_kind.as_deref(), Some("77"));
    close(c.mz(50).unwrap(), 1600.0);
    s.ml[0] = 0.0;
    assert_eq!(of(&s).err().unwrap().key, "err.file.brukerDamaged");
    // a polynomial that falls gives no m/z, and there is nothing else
    let mut l = Shot::lift("0_B1/1/650.5.LIFT/1SRef", 1, 650.5);
    l.calibrator = l.calibrator.replace("10 500 0.5", "10 -500 0.5");
    assert!(of(&l).is_err());
    let no_step = Shot::ms("0_B1/1/1SRef", 1).with("DW", "0");
    assert!(of(&no_step).is_err());
}
