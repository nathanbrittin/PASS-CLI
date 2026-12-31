//! The maker's names read from invented filter texts and scan-type tags of every reader.

use super::{from_filter, names, of_scan};
use crate::idxread::{Scan, KINDS};

fn scan(filter: &str, tag: Option<&str>) -> Scan {
    let kind = tag
        .and_then(|t| KINDS.iter().position(|k| *k == t))
        .map_or(0, |i| i as u8 + 1);
    Scan {
        filter: filter.into(),
        kind,
        level: 1,
        ..Default::default()
    }
}

#[test]
fn thermo_filters_keep_the_scan_type_and_its_stage() {
    assert_eq!(
        from_filter("FTMS + p ESI Full ms [100.0000-1000.0000]").as_deref(),
        Some("Full ms")
    );
    assert_eq!(
        from_filter("FTMS + c ESI d Full ms2 317.1642@hcd38.33 [50.0000-340.0000]").as_deref(),
        Some("Full ms2")
    );
    assert_eq!(
        from_filter("+ c ESI SRM ms2 250.100 [120.000-120.200]").as_deref(),
        Some("SRM ms2")
    );
    assert_eq!(
        from_filter("ITMS + c ESI Z ms [400.00-410.00]").as_deref(),
        Some("Z ms")
    );
    assert_eq!(
        from_filter("+ p ESI Q1MS [100.000-400.000]").as_deref(),
        Some("Q1MS")
    );
    assert_eq!(
        from_filter("FTMS + p ESI Full msx ms2 200.10@hcd30.00 [50-300]").as_deref(),
        Some("Full msx ms2")
    );
}

#[test]
fn other_makers_are_named_as_their_software_does() {
    assert_eq!(from_filter("Scan").as_deref(), Some("Scan"));
    assert_eq!(from_filter("EI SIM 123.1,140.2").as_deref(), Some("SIM"));
    assert_eq!(from_filter("Product ion").as_deref(), Some("Product Ion"));
    assert_eq!(from_filter("TOF MS").as_deref(), Some("TOF MS"));
    assert_eq!(
        from_filter("TOF PASEF MS2 412.2@25").as_deref(),
        Some("PASEF")
    );
    assert_eq!(from_filter("Q1 event 2 scan").as_deref(), Some("Q1 Scan"));
    assert_eq!(from_filter("Q1 event 1 SIM").as_deref(), Some("Q1 SIM"));
    assert_eq!(from_filter("EI scan").as_deref(), Some("Scan"));
}

#[test]
fn waters_functions_are_named_as_masslynx_does() {
    for (f, n) in [
        ("function 1 MS", "MS"),
        ("function 2 MSe", "MSe"),
        ("function 3 MS/MS", "MS/MS"),
    ] {
        assert_eq!(from_filter(f).as_deref(), Some(n), "{f}");
    }
    assert_eq!(from_filter("function 4 lock mass"), None);
}

#[test]
fn a_text_no_maker_writes_names_nothing() {
    for f in [
        "",
        "function 2",
        "function 3 lock mass",
        "type 4096",
        "scan=12",
    ] {
        assert_eq!(from_filter(f), None, "{f}");
    }
}

#[test]
fn the_sciex_tag_wins_over_the_filter() {
    assert_eq!(of_scan(&scan("", Some("EMS"))).as_deref(), Some("EMS"));
    assert_eq!(of_scan(&scan("", Some("Q1"))).as_deref(), Some("Q1 MS"));
    assert_eq!(
        of_scan(&scan("+ p ESI Q1MS [1-2]", Some("EPI"))).as_deref(),
        Some("EPI")
    );
    assert_eq!(
        of_scan(&scan("", Some("NL"))).as_deref(),
        Some("Neutral Loss")
    );
    assert_eq!(of_scan(&scan("", None)), None);
}

#[test]
fn names_are_distinct_in_order_of_first_scan() {
    let v = [
        scan("", Some("Q1")),
        scan("", Some("Q1")),
        scan("", Some("EMS")),
        scan("function 1", None),
        scan("", Some("Q1")),
    ];
    assert_eq!(names(&v), ["Q1 MS", "EMS"]);
    assert!(names(&[] as &[Scan]).is_empty());
}

#[test]
fn several_waters_ms1_functions_are_said_with_their_numbers() {
    let v = [
        scan("function 1 MS", None),
        scan("function 3 MS", None),
        scan("function 1 MS", None),
        scan("function 6 MS", Some(crate::idxread::LOCK)),
    ];
    assert_eq!(names(&v), ["MS (functions 1, 3)", "Lock mass"]);
    assert_eq!(names(&v[..1]), ["MS"]);
}
