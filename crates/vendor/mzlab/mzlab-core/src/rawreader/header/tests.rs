//! The components and the content terms of the header of a `.raw`.
use super::{components, spectrum_kinds};

#[test]
fn file_content_lists_the_levels_the_run_has() {
    let rows = |levels: &[u8]| -> Vec<crate::readers::ScanEntry> {
        levels
            .iter()
            .map(|&l| crate::readers::ScanEntry {
                livello: l,
                id: String::new(),
                rt: 0.0,
                polarita: 1,
                tic: 0.0,
                base_peak: None,
                filtro: String::new(),
                precursore: None,
                position: None,
            })
            .collect()
    };
    let msn = vec![("MS:1000580".to_string(), "MSn spectrum".to_string())];
    assert_eq!(spectrum_kinds(&rows(&[1, 1])), (false, Vec::new()));
    assert_eq!(spectrum_kinds(&rows(&[1, 2, 3])), (false, msn.clone()));
    assert_eq!(spectrum_kinds(&rows(&[2, 2])), (true, msn));
    // levels the file does not say: the writer's default stays
    assert_eq!(spectrum_kinds(&rows(&[0, 0])), (false, Vec::new()));
}

fn kinds(c: &[(String, String, String)]) -> Vec<(&str, &str)> {
    c.iter().map(|c| (c.0.as_str(), c.2.as_str())).collect()
}

#[test]
fn a_hybrid_names_its_source_and_one_detector_per_analyzer() {
    let c = components(
        Some("NSI"),
        &[("MS:1000484", "orbitrap"), ("MS:1000264", "ion trap")],
        1,
    );
    assert_eq!(
        kinds(&c),
        [
            ("source", "nanoelectrospray"),
            ("analyzer", "orbitrap"),
            ("analyzer", "ion trap"),
            ("detector", "inductive detector"),
            ("detector", "electron multiplier"),
        ]
    );
}

#[test]
fn what_the_file_does_not_say_is_left_to_the_generic_term() {
    // No filter word for the source, an analyzer with no known detector: nothing is made up.
    let c = components(None, &[("MS:1000084", "time-of-flight")], 1);
    assert_eq!(kinds(&c), [("analyzer", "time-of-flight")]);
    let c = components(
        Some("XYZ"),
        &[("MS:1000081", "quadrupole"), ("MS:1000081", "quadrupole")],
        1,
    );
    assert_eq!(
        kinds(&c),
        [
            ("analyzer", "quadrupole"),
            ("detector", "electron multiplier")
        ]
    );
}

#[test]
fn a_triple_quadrupole_names_its_three_quadrupoles_and_one_detector() {
    let c = components(Some("ESI"), &[("MS:1000081", "quadrupole")], 3);
    assert_eq!(
        kinds(&c),
        [
            ("source", "electrospray ionization"),
            ("analyzer", "quadrupole"),
            ("analyzer", "quadrupole"),
            ("analyzer", "quadrupole"),
            ("detector", "electron multiplier"),
        ]
    );
}
