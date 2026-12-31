//! The instrument configuration of the header against the PSI schema: the terms of a param group come before the userParams, and the component list
//! holds a source, an analyzer and a detector, in that order, whatever the maker's reader gave. The structure is asserted without `xmllint`, the
//! schema run (`tests_xsd::validate`) needs `xmllint` and the schemas (`MZLAB_XSD_OFFLINE=1` skips it on purpose).
use super::tests_index::indexed_header;
use super::tests_xsd::validate;
use crate::mzmlwrite::Header;

fn header(model: (&str, &str), serial: bool, kinds: &[(&str, &str, &str)]) -> Header {
    Header {
        run: "x".into(),
        instrument: Some((model.0.into(), model.1.into())),
        serial: serial.then(|| "S1".to_string()),
        components: kinds
            .iter()
            .map(|(k, a, n)| ((*k).into(), (*a).into(), (*n).into()))
            .collect(),
        ..Default::default()
    }
}

/// The `<instrumentConfiguration>` of the indexed file written for `h`.
fn configuration(h: Header) -> String {
    let idx = indexed_header(h).1;
    let text = String::from_utf8(idx.clone()).unwrap();
    validate(&idx);
    let a = text.find("<instrumentConfiguration ").unwrap();
    let b = text.find("</instrumentConfiguration>").unwrap();
    text[a..b].to_string()
}

/// The kinds of the components in file order.
fn kinds(ic: &str) -> Vec<&str> {
    ic.split("<componentList").nth(1).map_or(Vec::new(), |c| {
        c.match_indices("order=\"")
            .map(|(i, _)| c[..i].rsplit('<').next().unwrap().trim())
            .collect()
    })
}

const Q: (&str, &str, &str) = ("analyzer", "MS:1000081", "quadrupole");
const TOF: (&str, &str, &str) = ("analyzer", "MS:1000084", "time-of-flight");
const EI: (&str, &str, &str) = ("source", "MS:1000389", "electron ionization");
const EM: (&str, &str, &str) = ("detector", "MS:1000253", "electron multiplier");

#[test]
fn a_model_text_and_a_serial_keep_the_cv_terms_first() {
    // a vendor model text (a generic term) is a userParam; the serial number is a cvParam and cannot follow it
    let ic = configuration(header(
        (
            "MS:1000490",
            "Agilent instrument model: 5977 SingleQuadrupole",
        ),
        true,
        &[EI, Q, EM],
    ));
    let own = ic.split("<componentList").next().unwrap();
    assert!(own.rfind("<cvParam") < own.find("<userParam"), "{ic}");
    assert!(
        ic.contains("instrument serial number") && ic.contains("5977 SingleQuadrupole"),
        "{ic}"
    );
}

#[test]
fn a_component_list_has_a_source_an_analyzer_and_a_detector_in_order() {
    for (what, have, want) in [
        (
            "no source (Bruker)",
            vec![Q, TOF, EM],
            vec!["source", "analyzer", "analyzer", "detector"],
        ),
        (
            "no detector (Shimadzu)",
            vec![EI, Q],
            vec!["source", "analyzer", "detector"],
        ),
        (
            "out of order",
            vec![TOF, EM, EI],
            vec!["source", "analyzer", "detector"],
        ),
        (
            "analyzer only",
            vec![Q],
            vec!["source", "analyzer", "detector"],
        ),
    ] {
        let ic = configuration(header(("MS:1000031", "instrument model"), true, &have));
        assert_eq!(kinds(&ic), want, "{what}: {ic}");
    }
    // a complete list is written as it was, so a file that was valid keeps its bytes
    let whole = [EI, Q, Q, EM];
    let ic = configuration(header(
        ("MS:1000483", "Thermo Fisher Scientific instrument model"),
        false,
        &whole,
    ));
    assert_eq!(
        kinds(&ic),
        ["source", "analyzer", "analyzer", "detector"],
        "{ic}"
    );
    assert!(
        !ic.contains("ionization type") && !ic.contains("detector type"),
        "{ic}"
    );
}

#[test]
fn a_kind_the_reader_did_not_give_is_its_generic_parent_term() {
    let ic = configuration(header(("MS:1000031", "instrument model"), false, &[EI, Q]));
    // nothing is invented: the detector is the parent term "detector type", which says that its kind is not known
    assert!(
        ic.contains("accession=\"MS:1000026\" name=\"detector type\""),
        "{ic}"
    );
}
