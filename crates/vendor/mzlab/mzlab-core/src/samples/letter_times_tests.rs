//! Tests of the times written as `C` and a number.

use crate::samples::{propose, propose_with_roles};

fn read(names: &[&str]) -> Vec<(String, Option<f64>)> {
    let files: Vec<_> = names
        .iter()
        .map(|n| (n.to_string(), String::new(), String::new()))
        .collect();
    let of = |s: crate::samples::Sample| (s.kind.clone(), s.time_min);
    propose(&files).into_iter().map(of).collect()
}

fn untouched(names: &[&str]) {
    for (kind, time) in read(names) {
        assert_eq!((kind.as_str(), time), ("sample", None), "{names:?}");
    }
}

#[test]
fn a_series_with_a_zero_gives_the_times() {
    let got = read(&["C0_Lamp.raw", "C2_Lamp.raw", "C5_Lamp.raw", "C120_Lamp.raw"]);
    let want = [
        ("t0", 0.0),
        ("sample", 2.0),
        ("sample", 5.0),
        ("sample", 120.0),
    ];
    assert_eq!(got, want.map(|(k, t)| (k.to_string(), Some(t))));
    let got = read(&[
        "Lamp_c0.mzML",
        "blank_1.mzML",
        "Lamp_c10.mzML",
        "Lamp_c30.mzML",
    ]);
    assert_eq!(got[0], ("t0".into(), Some(0.0)));
    assert_eq!(got[1], ("blank".into(), None));
    assert_eq!(got[3], ("sample".into(), Some(30.0)));
}

#[test]
fn other_uses_of_the_letter_stay_as_they_are() {
    untouched(&["C5_Lamp.raw"]);
    untouched(&["C0_Lamp.raw", "C5_Lamp.raw"]);
    untouched(&["C2_Lamp.raw", "C5_Lamp.raw", "C10_Lamp.raw"]);
    untouched(&["C0_Lamp.raw", "C1_Lamp.raw", "C2_Lamp.raw", "C3_Lamp.raw"]);
    untouched(&["C18_a.raw", "C18_b.raw", "C8_a.raw", "C0_c.raw"]);
    untouched(&["C0x_Lamp.raw", "C2x_Lamp.raw", "C5x_Lamp.raw"]);
}

#[test]
fn two_series_have_their_names_and_a_written_time_wins() {
    let names = [
        "C0_Lamp", "C5_Lamp", "C9_Lamp", "C0_Sun", "C5_Sun", "C9_Sun",
    ];
    let files = names.map(|n| (n.to_string(), String::new(), String::new()));
    let got = propose(&files);
    assert_ne!(got[0].series, got[3].series);
    assert_eq!(got[0].series, got[2].series);
    let got = read(&["C0_30min.raw", "C2_30min.raw", "C5_30min.raw"]);
    assert!(got.iter().all(|x| x.1 == Some(30.0)), "{got:?}");
}

#[test]
fn the_role_of_the_user_wins() {
    let files =
        ["C0_Lamp", "C2_Lamp", "C5_Lamp"].map(|n| (n.to_string(), String::new(), String::new()));
    let got = propose_with_roles(&files, &["sample", "", "blank"]);
    assert_eq!(
        (got[0].sample.role(), got[0].sample.time_min),
        ("sample", None)
    );
    assert_eq!(got[1].sample.time_min, Some(2.0));
    assert_eq!(got[2].sample.role(), "blank");
}

#[test]
fn what_is_written_after_the_number_does_not_matter() {
    for mark in [" (2)", " 2", "_2", " copy", " - Copia (2)", "_bis", " new"] {
        let names = [
            "C0_Lamp".to_string(),
            format!("C2_Lamp{mark}"),
            "C5_Lamp".to_string(),
            "C7_Lamp".to_string(),
            format!("C10_Lamp{mark}"),
        ];
        let names: Vec<&str> = names.iter().map(String::as_str).collect();
        let times: Vec<_> = read(&names).into_iter().map(|x| x.1).collect();
        assert_eq!(times, [0.0, 2.0, 5.0, 7.0, 10.0].map(Some), "{mark}");
    }
}

#[test]
fn a_repeat_at_one_time_is_a_replicate_of_it() {
    let names = ["C0_Lamp", "C5_Lamp", "C9_Lamp", "C5_Lamp (2)"];
    let files = names.map(|n| (n.to_string(), String::new(), String::new()));
    let got = propose(&files);
    assert_eq!((got[3].time_min, got[3].replicate), (Some(5.0), 2));
    assert_eq!(got[3].series, got[1].series);
}

#[test]
fn the_number_may_stand_anywhere() {
    for names in [
        ["Lamp_0", "Lamp_5", "Lamp_30"],
        ["0_Lamp", "5_Lamp", "30_Lamp"],
        ["01_C0_Lamp", "02_C5_Lamp", "03_C30_Lamp"],
        ["Lamp-S0-pos", "Lamp-S5-pos", "Lamp-S30-pos"],
    ] {
        let times: Vec<_> = read(&names).into_iter().map(|x| x.1).collect();
        assert_eq!(times, [0.0, 5.0, 30.0].map(Some), "{names:?}");
    }
}

#[test]
fn counts_and_amounts_are_not_times() {
    untouched(&["Lamp_run0", "Lamp_run5", "Lamp_run30"]);
    untouched(&["Lamp_0 mg", "Lamp_5 mg", "Lamp_30 mg"]);
    untouched(&["Lamp_0.5", "Lamp_1.5", "Lamp_2.5"]);
}
