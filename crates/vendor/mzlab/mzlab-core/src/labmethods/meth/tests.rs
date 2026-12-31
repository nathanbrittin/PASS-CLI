#![allow(clippy::unwrap_used, clippy::indexing_slicing)]
use super::*;
use crate::json;
use crate::labmethods::Lab;
use crate::methodcheck::check_against;

fn data(kind: &str, ce: f64) -> Value {
    let t = r#"{"kind":"KIND","scan_window":[100,500],"rt_max":4.0,"ce":[CE],"precursors":[200.1],"transitions":[{"q1":200.1,"q3":90.2,"ce":CE}]}"#;
    json::parse(
        t.replace("KIND", kind)
            .replace("CE", &ce.to_string())
            .as_bytes(),
    )
    .unwrap()
}

#[test]
fn a_tsq_meth_loads_as_an_mrm_method_with_its_transition() {
    let lab = Lab::read("run.meth", crate::method_raw::meth::synthetic_for_tests());
    let m = lab.res.as_ref().unwrap();
    assert_eq!(m.name, "run.meth");
    let Kind::Mrm(t) = &m.experiments[0].kind else {
        panic!("not MRM")
    };
    assert_eq!((t[0].q1, t[0].q3, t[0].ce), (200.1, 90.2, Some(12.5)));
}

#[test]
fn the_check_compares_a_meth_like_a_dam_and_a_scan_run_differs() {
    let m = Lab::read("a.METH", crate::method_raw::meth::synthetic_for_tests())
        .res
        .unwrap();
    assert!(check_against(&data("mrm", 12.5), &m)
        .iter()
        .all(|r| r.status != "diff"));
    assert!(check_against(&data("full", 12.5), &m)
        .iter()
        .any(|r| r.status == "diff"));
}

#[test]
fn a_document_gives_scan_ranges_energies_and_run_time_and_a_bad_file_says_why() {
    let doc = r#"{"ms":{"periods":[{"experiments":[{"mz":[150,900],"ce_eV":[20,35],"precursor_mz":300.5},{"mz":[1]}]}]},"lc":{"duration_min":12.5}}"#;
    let m = from_doc("x.meth", &json::parse(doc.as_bytes()).unwrap()).unwrap();
    let Kind::Scan {
        range,
        ce,
        precursor,
        ..
    } = &m.experiments[0].kind
    else {
        panic!()
    };
    assert_eq!(
        (*range, ce.clone(), *precursor),
        (Some([150.0, 900.0]), vec![20.0, 35.0], Some(300.5))
    );
    let Kind::Scan { range, .. } = &m.experiments[1].kind else {
        panic!()
    };
    assert_eq!(*range, None); // one number is no range
    assert_eq!(m.lc.unwrap().run_time, Some(12.5));
    assert!(Lab::read("bad.meth", b"nope".to_vec()).res.is_err());
}

#[test]
fn a_document_handed_over_by_the_site_loads_like_the_bytes() {
    let doc = r#"{"ms":{"periods":[{"experiments":[{"mz":[150,900]}]}]}}"#;
    let m = Lab::read_doc("s.meth", doc.as_bytes()).res.unwrap();
    assert_eq!(m.name, "s.meth");
    assert_eq!(m.experiments.len(), 1);
    assert!(Lab::read_doc("s.meth", b"{").res.is_err());
}

#[test]
fn a_meth_keeps_the_polarities_its_experiments_and_transitions_declare() {
    let doc = r#"{"ms":{"periods":[{"experiments":[{"polarity":"Positive","mz":[100,300]},{"transitions":[{"q1":200.1,"q3":90.2,"polarity":"negative"}]},{"polarity":"other"}]}]}}"#;
    let m = from_doc("x.meth", &json::parse(doc.as_bytes()).unwrap()).unwrap();
    assert_eq!(m.polarity, vec!["negative", "positive"]);
    let none = from_doc(
        "y.meth",
        &json::parse(br#"{"ms":{"periods":[{"experiments":[{"mz":[1,2]}]}]}}"#).unwrap(),
    )
    .unwrap();
    assert!(none.polarity.is_empty());
}
