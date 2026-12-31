//! `mob_cal.csv` with invented numbers: 300 (t + t0)^0.5, so the standards are easy to check by hand.
use super::*;

const WHOLE: &str = "* This file contains selected reference data\n* The calibration curve is given as Adjusted CCS (OmegaC) = Coefficient(tc + t0)^Exponent\n* Coefficient: 300\n* Exponent: 0.5\n* RMS % CCS: 0.25\n* RSqd: 0.999\n* t0: -1\n* tc,OmegaC,m/z\n5,600,500.5\n10,900.5,900.25\n2,299,200.125\n* Peak width parameters\n[W0 = 1.5]\n";

#[test]
fn the_curve_and_its_error_are_read() {
    let c = read(WHOLE).unwrap();
    assert_eq!(c.curve.adjusted(5.0), Some(600.0));
    assert_eq!(
        c.to_string(),
        "coefficient 300, exponent 0.5, t0 -1 ms, RMS 0.25 %"
    );
    // without the error of the fit the curve is still whole
    let c = read(&WHOLE.replace("* RMS % CCS: 0.25\n", "")).unwrap();
    assert_eq!(c.to_string(), "coefficient 300, exponent 0.5, t0 -1 ms");
}

#[test]
fn a_file_saved_by_a_spreadsheet_is_the_same() {
    let commas = |l: &str| match l.starts_with('*') && !l.contains("tc,OmegaC") {
        true => format!("{l},,\n"),
        false => format!("{l}\n"),
    };
    let again: String = WHOLE.lines().map(commas).collect();
    assert_ne!(again, WHOLE);
    assert_eq!(read(&again), read(WHOLE));
}

#[test]
fn a_file_cut_anywhere_gives_its_curve_or_a_reason() {
    let whole = read(WHOLE).unwrap();
    let title = WHOLE.find("tc,OmegaC,m/z").unwrap() + "tc,OmegaC,m/z".len();
    for n in 0..WHOLE.len() {
        match read(&WHOLE[..n]) {
            Ok(c) => assert!(n >= title && c == whole, "{n}"),
            Err(why) => assert!(why.contains(FILE), "{n}: {why}"),
        }
    }
}

#[test]
fn a_curve_without_sense_is_refused() {
    for (a, b, why) in [
        ("Coefficient: 300", "Coefficient: -300", "standards"),
        ("Coefficient: 300", "Coefficient: 3", "standards"),
        ("Exponent: 0.5", "Exponent: 5", "standards"),
        ("Exponent: 0.5", "Exponent: NaN", "without Exponent"),
        ("t0: -1", "t0: -100", "standards"),
        ("t0: -1", "t0: one", "without t0"),
        ("* t0: -1\n", "", "without t0"),
    ] {
        let e = read(&WHOLE.replacen(a, b, 1)).unwrap_err();
        assert!(e.contains(why), "{b}: {e}");
    }
}
