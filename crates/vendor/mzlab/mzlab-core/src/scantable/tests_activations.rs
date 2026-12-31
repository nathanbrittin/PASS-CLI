//! The dissociation methods the writer can write are the ones the scan table reads back.

use crate::activations::ACTIVATIONS;

/// The dissociation method of the first precursor of a spectrum header.
fn act(xml: &str) -> Option<&'static str> {
    crate::spechead::parse(xml, &Default::default())?
        .precursors
        .first()?
        .method()
}

fn wrapped(activation: &str) -> String {
    format!("<spectrum id=\"s\"><precursorList><precursor>{activation}</precursor></precursorList>")
}

#[cfg(feature = "precursori")]
#[test]
fn every_activation_the_writer_writes_is_named_back_by_the_reader() {
    use crate::mzml::Spectrum;
    use crate::mzmlwrite::{activation_from_name, spectrum_head, Precursore, SpectrumExtra};
    for (name, acc, term) in ACTIVATIONS {
        let p = Precursore {
            selected_mz: Some(300.25),
            activation: vec![(acc.into(), term.into())],
            ..Default::default()
        };
        assert_eq!(activation_from_name(name), Some((acc, term)));
        assert_eq!(
            activation_from_name(&name.to_lowercase()),
            Some((acc, term))
        );
        let sp = Spectrum {
            level: 2,
            mz: vec![100.0],
            intensity: vec![1.0],
            ..Default::default()
        };
        let xml = spectrum_head(
            0,
            &sp,
            &SpectrumExtra {
                precursors: vec![p],
                ..Default::default()
            },
        );
        assert_eq!(act(&xml), Some(name), "{name}");
    }
}

#[test]
fn an_accession_that_only_starts_like_a_term_is_not_that_term() {
    let e = "<activation><cvParam cvRef=\"MS\" accession=\"MS:10001360\" name=\"x\" value=\"\"/><cvParam cvRef=\"MS\" accession=\"MS:1000598\" name=\"electron transfer dissociation\" value=\"\"/></activation>";
    assert_eq!(act(&wrapped(e)), Some("ETD"));
    assert_eq!(
        act(&wrapped(
            "<activation><cvParam accession=\"MS:1000136\" value=\"\"/></activation>"
        )),
        Some("SID")
    );
    assert_eq!(act(&wrapped("<activation></activation>")), None);
}

/// OpenMS writes the collision energy of a precursor as a userParam; the term of the CV wins over it.
#[test]
fn a_collision_energy_in_a_user_param_is_read() {
    let user = "<userParam name=\"collision energy\" type=\"xsd:string\" value=\"31\"/>";
    let term = "<cvParam accession=\"MS:1000045\" name=\"collision energy\" value=\"27\"/>";
    let energy = |inner: &str| {
        let xml = wrapped(&format!("<activation>{inner}</activation>"));
        crate::spechead::parse(&xml, &Default::default())
            .unwrap_or_default()
            .precursors
            .first()
            .and_then(crate::spechead::Stage::energy)
    };
    assert_eq!(energy(user), Some(31.0));
    assert_eq!(energy(&format!("{user}{term}")), Some(27.0));
    assert_eq!(energy(&user.replace("31", "high")), None);
}

/// An electron transfer with a collision added to it, as msconvert and mzLab write it: one method, and the energy of the collision.
#[test]
fn an_added_collision_names_the_method_and_gives_its_energy() {
    let cv = |a: &str, v: &str| format!("<cvParam accession=\"{a}\" value=\"{v}\"/>");
    let of = |terms: &[(&str, &str)]| {
        let all: String = terms.iter().map(|(a, v)| cv(a, v)).collect();
        let xml = wrapped(&format!("<activation>{all}</activation>"));
        let head = crate::spechead::parse(&xml, &Default::default()).unwrap_or_default();
        let p = head.precursors.first().expect("one precursor");
        (p.method(), p.energy())
    };
    let beam = [
        ("MS:1000598", ""),
        ("MS:1000422", ""),
        ("MS:1002678", ""),
        ("MS:1000045", "20"),
        ("MS:1002680", "15"),
    ];
    assert_eq!(of(&beam), (Some("EThcD"), Some(15.0)));
    let trap = [("MS:1000598", ""), ("MS:1002679", "")];
    assert_eq!(of(&trap), (Some("ETciD"), None));
    let path = crate::scantable::filter_path;
    let two = "FTMS + p NSI sa Full ms2 400.0000@etd20.00 400.0000@hcd15.00 [50.0000-500.0000]";
    assert_eq!(path(two), Some(vec![(400.0, "ETHCD".into(), 15.0)]));
    // without the mark they are two precursors
    assert_eq!(path(&two.replace(" sa ", " ")).map(|p| p.len()), Some(2));
}
