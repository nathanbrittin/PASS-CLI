//! The number formats and the SIRIUS blocks of `specwrite`.

use super::*;

#[test]
fn fixed_rounds_like_to_fixed() {
    assert_eq!(fixed(2.5, 0), "3");
    assert_eq!(fixed(0.125, 2), "0.13");
    assert_eq!(fixed(12.25, 1), "12.3");
    assert_eq!(fixed(-0.125, 2), "-0.13");
    assert_eq!(fixed(285.1234, 5), "285.12340");
    assert_eq!(fixed(9.999996, 5), "10.00000");
    assert_eq!(fixed(1.005, 2), "1.00");
    assert_eq!(fixed(0.0, 4), "0.0000");
    assert_eq!(fixed(f64::NAN, 2), "");
}

#[test]
fn weak_or_scaled_intensities_get_the_decimals_they_need() {
    let d = |v: &[f64]| intensity_decimals(v.iter().copied());
    assert_eq!(d(&[12000.04, 31.26]), 1);
    assert_eq!(d(&[100.0, 12.5, 0.1]), 1);
    assert_eq!(d(&[100.0, 0.04]), 2);
    assert_eq!(d(&[1.0, 0.1234]), 4);
    assert_eq!(d(&[3e6, 1e-9]), 1);
    assert_eq!(d(&[]), 1);
    assert_eq!(d(&[0.0, f64::NAN]), 1);
}

#[test]
fn the_assumed_ion_follows_the_charge() {
    assert_eq!(proton_ion(false, 0), "[M+H]+");
    assert_eq!(proton_ion(true, 1), "[M-H]-");
    assert_eq!(proton_ion(false, 2), "[M+2H]2+");
    assert_eq!(proton_ion(true, 3), "[M-3H]3-");
}

#[test]
fn trimmed_drops_the_zeros() {
    assert_eq!(trimmed(138.0662, 5), "138.0662");
    assert_eq!(trimmed(100000.0, 1), "100000");
    assert_eq!(trimmed(0.0, 1), "0");
}

#[test]
fn a_compound_block() {
    let ms2 = [Ms2Block {
        collision: Some("35"),
        peaks: &[(110.0713, 12000.0)],
    }];
    let mut o = String::new();
    sirius_compound(
        &mut o,
        &SiriusCompound {
            name: "a",
            mass: 195.0877,
            ion: "[M+H]+",
            formula: None,
            rt_min: Some(5.2),
            ms1: &[],
            ms2: &ms2,
        },
    );
    assert_eq!(o, "\n>compound a\n>parentmass 195.0877\n>ionization [M+H]+\n>rt 312s\n>collision 35\n110.0713 12000\n");
}

#[test]
fn a_feature_block() {
    let mut o = String::new();
    sirius_feature(
        &mut o,
        &SiriusFeature {
            name: "feature_7",
            mass: 184.13320,
            ion: "[M-H]-",
            rt_min: Some(5.2),
            ms1: &[(184.1332, 1000.0)],
            ms2: &[(110.07130, 12000.04)],
        },
    );
    assert_eq!(o, "\n>compound feature_7\n>parentmass 184.1332\n>ionization [M-H]-\n>rt 312s\n>ms1\n184.1332 1000\n>ms2\n110.0713 12000\n");
    assert_eq!(rounded(12.0, 1), "12");
}

#[test]
fn a_multiply_charged_ion_is_a_comment_and_the_next_compound_keeps_its_name() {
    let mut o = String::new();
    for (name, ion) in [("feature_1", "[M+2H]2+"), ("feature_2", "[M+H]+")] {
        sirius_feature(
            &mut o,
            &SiriusFeature {
                name,
                mass: 300.5,
                ion,
                rt_min: None,
                ms1: &[],
                ms2: &[(100.5, 10.0)],
            },
        );
    }
    let (first, second) = o.split_at(o.find("\n>compound feature_2").unwrap());
    assert!(
        first.trim().lines().all(|l| l.starts_with('#')) && first.contains("# 100.5 10\n"),
        "{o}"
    );
    assert_eq!(
        second,
        "\n>compound feature_2\n>parentmass 300.5\n>ionization [M+H]+\n>ms2\n100.5 10\n"
    );
    assert!(is_multiply_charged("[M-3H]3-") && !is_multiply_charged("[2M+H]+"));
}
