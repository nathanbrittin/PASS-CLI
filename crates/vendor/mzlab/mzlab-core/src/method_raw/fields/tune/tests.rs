use super::*;
use std::sync::Arc;

fn record(values: Vec<(&str, GenericValue)>) -> GenericRecord {
    GenericRecord {
        values: values.into_iter().map(|(l, v)| (Arc::from(l), v)).collect(),
        index: None,
    }
}

fn shown_fields(records: &[GenericRecord]) -> Vec<String> {
    fields(records)
        .iter()
        .map(|f| {
            let unit = f.unita.as_deref().unwrap_or("-");
            format!("{} {}={} {unit}", f.origine, f.key, f.valore)
        })
        .collect()
}

use GenericValue::{Float32 as F, Gap, String as S};

#[test]
fn the_key_carries_the_group_the_polarity_and_the_mode() {
    let got = shown_fields(&[record(vec![
        ("Tune File Name", S("a tune".into())),
        ("", Gap),
        ("Positive Polarity", Gap),
        ("", Gap),
        ("\"Q1 MS\"", Gap),
        ("Tube Lens (V):", F(40.0)),
        ("\"MS/MS\"", Gap),
        ("Tube Lens (V):", F(41.0)),
        ("Negative Polarity", Gap),
        ("Tube Lens (V):", F(-40.0)),
        ("=== Calibration Data: ===:", Gap),
        ("Slope", F(0.5)),
        ("Empty", S(" ".into())),
    ])]);
    let want = [
        "Tune File Name=a tune -",
        "Positive Polarity/Q1 MS/Tube Lens=40 V",
        "Positive Polarity/MS/MS/Tube Lens=41 V",
        "Negative Polarity/Tube Lens=-40 V",
        "Calibration Data/Slope=0.5 -",
    ]
    .map(|t| format!("thermo-raw:TuneData {t}"));
    assert_eq!(got, want);
}

#[test]
fn only_a_unit_in_brackets_leaves_the_name() {
    let label = |l: &str| name_unit(l);
    let pair = |n: &str, u: &str| (n.to_string(), u.to_string());
    assert_eq!(label("Spray Voltage (+):"), pair("Spray Voltage (+)", ""));
    assert_eq!(
        label("Sheath Gas (+ or +-):"),
        pair("Sheath Gas (+ or +-)", "")
    );
    assert_eq!(label("Aux Gas Flow ():"), pair("Aux Gas Flow", ""));
    assert_eq!(label("Lens High (neg):"), pair("Lens High (neg)", ""));
    assert_eq!(label("Energy (Low):"), pair("Energy (Low)", ""));
    assert_eq!(label("Parameter (12):"), pair("Parameter (12)", ""));
    assert_eq!(
        label("Width (0 = Automatic)"),
        pair("Width (0 = Automatic)", "")
    );
    assert_eq!(label("Lens 0 (V):"), pair("Lens 0", "V"));
}

#[test]
fn a_second_tune_file_is_numbered_and_a_repeated_one_left_out() {
    let r = |v: f32| record(vec![("Lens 0 (V):", F(v))]);
    assert_eq!(
        shown_fields(&[r(1.0), r(1.0), r(2.0)]),
        [
            "thermo-raw:TuneData Lens 0=1 V",
            "thermo-raw:TuneData#3 Lens 0=2 V"
        ]
    );
    assert!(fields(&[]).is_empty());
}

#[test]
fn the_cells_of_a_table_are_one_field() {
    let got = shown_fields(&[record(vec![
        ("Phase[0][1]", F(1.0)),
        ("Phase[0][2]", F(2.0)),
        ("Phase[0][5]", F(5.0)),
        ("Phase[1][1]", F(7.0)),
        ("Phase[1][2]", F(8.0)),
    ])]);
    let want = ["Phase[0]=1=1; 2=2; 5=5", "Phase[1][1]=7", "Phase[1][2]=8"]
        .map(|t| format!("thermo-raw:TuneData {t} -"));
    assert_eq!(got, want);
}

#[test]
fn the_identification_of_the_instrument_is_marked() {
    let f = fields(&[record(vec![
        ("=== Identification: ===:", Gap),
        ("Hardware Id", S("X1".into())),
        ("=== Tune Data: ===:", Gap),
        ("Lens 0 (V):", F(1.0)),
    ])]);
    let marks: Vec<bool> = f.iter().map(|f| f.identita).collect();
    assert_eq!(marks, [true, false]);
}
