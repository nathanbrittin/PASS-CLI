//! What a file holds, on invented scans and traces.
#![allow(clippy::unwrap_used)]
use super::*;

fn scan(level: u8, filter: &str) -> ScanEntry {
    ScanEntry {
        id: "scan=1".into(),
        rt: 1.0,
        livello: level,
        polarita: 1,
        tic: 0.0,
        base_peak: None,
        filtro: filter.into(),
        precursore: None,
        position: None,
    }
}

fn trace(id: &str, tipo: ChromKind) -> ChromatogramEntry {
    ChromatogramEntry {
        id: id.into(),
        tipo,
        unita: String::new(),
        terms: Default::default(),
    }
}

/// The accessions after the numbers they share, MS1 first when the header writes it.
fn terms(
    given: &[&str],
    scans: &[ScanEntry],
    profile: Option<bool>,
    traces: &[ChromatogramEntry],
) -> Vec<String> {
    let mut h = Header {
        content: given.iter().map(|a| (a.to_string(), "x".into())).collect(),
        ..Header::default()
    };
    file_content(&mut h, scans, profile, false, traces);
    let ms1 = (!h.no_ms1).then(|| MS1.to_string());
    ms1.into_iter()
        .chain(h.content.into_iter().map(|c| c.0))
        .collect()
}

#[test]
fn a_run_of_transitions_alone_claims_no_spectrum() {
    let list = [
        trace("TIC", ChromKind::Tic),
        trace("SRM SIC Q1=301.5 Q3=120.5", ChromKind::Srm),
        trace("Oven temperature", ChromKind::Analog),
        trace("% A", ChromKind::Analog),
    ];
    let got = terms(&[CENTROID.0, "MS:1000235"], &[], None, &list);
    assert_eq!(got, ["MS:1000235", "MS:1001473"]);
    // nothing to name: the parent term, no false claim
    assert_eq!(terms(&[], &[], None, &list[2..]), ["MS:1000524"]);
    assert_eq!(terms(&[], &[scan(0, "")], None, &[]), ["MS:1000294"]);
}

#[test]
fn the_levels_written_are_the_ones_named() {
    let (one, two) = (scan(1, "FTMS + p ESI Full ms"), scan(2, ""));
    let both = [one.clone(), two.clone()];
    assert_eq!(terms(&[], &both, None, &[]), [MS1, "MS:1000580"]);
    assert_eq!(terms(&[], &[one], None, &[]), [MS1]);
    // a precursor-ion run names its own type, never MS1 or MSn
    let own = terms(&["MS:1000341", MS1], &[two], None, &[]);
    assert_eq!(own, ["MS:1000341"]);
    let sim = [scan(1, "+ c ESI SIM ms [300.5-301.5]")];
    assert_eq!(terms(&[], &sim, None, &[]), ["MS:1000582"]);
}

#[test]
fn the_representation_is_the_one_the_conversion_writes() {
    let s = [scan(1, "")];
    assert_eq!(terms(&[PROFILE.0], &s, Some(false), &[]), [MS1, CENTROID.0]);
    assert_eq!(terms(&[PROFILE.0], &s, None, &[]), [MS1, PROFILE.0]);
}

#[test]
fn a_device_trace_has_the_term_its_name_or_unit_says() {
    let acc = |id: &str, unit: &str| kind(ChromKind::Analog, id, unit).0;
    assert_eq!(acc("Column Temperature", ""), "MS:1002715");
    assert_eq!(acc("Oven", "kelvin"), "MS:1002715");
    assert_eq!(acc("Pump A Flowrate", "mL/min"), "MS:1003020");
    assert_eq!(acc("BinPump1 B: Flow", "mL/min"), "MS:1003020");
    assert_eq!(acc("Flow cell", "V"), "MS:1000626");
    assert_eq!(acc("% B", "percent"), "MS:1000626");
}
