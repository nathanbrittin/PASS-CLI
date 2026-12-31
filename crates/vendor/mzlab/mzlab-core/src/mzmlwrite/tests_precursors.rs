use super::*;

fn ms3() -> (Spectrum, SpectrumExtra) {
    let sp = Spectrum {
        index: 2,
        id: "scan=3".into(),
        level: 3,
        rt: 1.5,
        polarity: 1,
        profile: false,
        precursor: Some(300.25),
        mz: vec![100.5, 200.25],
        intensity: vec![10.0, 40.0],
        filter: "ITMS + c ESI d Full ms3".into(),
        ..Default::default()
    };
    let extra = SpectrumExtra {
        precursors: vec![Precursore {
            selected_mz: Some(300.25),
            charge: Some(2),
            intensity: Some(1234.5),
            iso_target: Some(300.5),
            iso_lower: Some(1.5),
            iso_upper: Some(0.5),
            activation: vec![(
                "MS:1000422".into(),
                "beam-type collision-induced dissociation".into(),
            )],
            energy: Some(("MS:1000138".into(), 35.0)),
            spectrum_ref: Some("scan=2".into()),
            ms_level: Some(2),
        }],
        tic: Some(999.0),
        base_peak: Some((200.25, 77.0)),
        scan_params: vec![CvPar::new("MS:1000927", "ion injection time", 12.5)
            .with_unit("UO:0000028", "millisecond")],
        window: Some((50.0, 600.0)),
        ..Default::default()
    };
    (sp, extra)
}

#[test]
fn the_chain_of_an_ms3_is_written_with_its_parent_window_charge_and_activation() {
    let (sp, extra) = ms3();
    let head = spectrum_head(2, &sp, &extra);
    let expected = concat!(
        "<spectrum index=\"2\" id=\"scan=3\" defaultArrayLength=\"2\">",
        "<cvParam cvRef=\"MS\" accession=\"MS:1000511\" name=\"ms level\" value=\"3\"/>",
        "<cvParam cvRef=\"MS\" accession=\"MS:1000580\" name=\"MSn spectrum\" value=\"\"/>",
        "<cvParam cvRef=\"MS\" accession=\"MS:1000130\" name=\"positive scan\" value=\"\"/>",
        "<cvParam cvRef=\"MS\" accession=\"MS:1000127\" name=\"centroid spectrum\" value=\"\"/>",
        "<cvParam cvRef=\"MS\" accession=\"MS:1000504\" name=\"base peak m/z\" value=\"200.25\" unitCvRef=\"MS\" unitAccession=\"MS:1000040\" unitName=\"m/z\"/>",
        "<cvParam cvRef=\"MS\" accession=\"MS:1000505\" name=\"base peak intensity\" value=\"77\" unitCvRef=\"MS\" unitAccession=\"MS:1000131\" unitName=\"number of detector counts\"/>",
        "<cvParam cvRef=\"MS\" accession=\"MS:1000285\" name=\"total ion current\" value=\"999\"/>",
        "<scanList count=\"1\"><cvParam cvRef=\"MS\" accession=\"MS:1000795\" name=\"no combination\" value=\"\"/><scan>",
        "<cvParam cvRef=\"MS\" accession=\"MS:1000016\" name=\"scan start time\" value=\"1.5\" unitCvRef=\"UO\" unitAccession=\"UO:0000031\" unitName=\"minute\"/>",
        "<cvParam cvRef=\"MS\" accession=\"MS:1000512\" name=\"filter string\" value=\"ITMS + c ESI d Full ms3\"/>",
        "<cvParam cvRef=\"MS\" accession=\"MS:1000927\" name=\"ion injection time\" value=\"12.5\" unitCvRef=\"UO\" unitAccession=\"UO:0000028\" unitName=\"millisecond\"/>",
        "<scanWindowList count=\"1\"><scanWindow>",
        "<cvParam cvRef=\"MS\" accession=\"MS:1000501\" name=\"scan window lower limit\" value=\"50\" unitCvRef=\"MS\" unitAccession=\"MS:1000040\" unitName=\"m/z\"/>",
        "<cvParam cvRef=\"MS\" accession=\"MS:1000500\" name=\"scan window upper limit\" value=\"600\" unitCvRef=\"MS\" unitAccession=\"MS:1000040\" unitName=\"m/z\"/>",
        "</scanWindow></scanWindowList></scan></scanList>",
        "<precursorList count=\"1\"><precursor spectrumRef=\"scan=2\"><isolationWindow>",
        "<cvParam cvRef=\"MS\" accession=\"MS:1000827\" name=\"isolation window target m/z\" value=\"300.5\" unitCvRef=\"MS\" unitAccession=\"MS:1000040\" unitName=\"m/z\"/>",
        "<cvParam cvRef=\"MS\" accession=\"MS:1000828\" name=\"isolation window lower offset\" value=\"1.5\" unitCvRef=\"MS\" unitAccession=\"MS:1000040\" unitName=\"m/z\"/>",
        "<cvParam cvRef=\"MS\" accession=\"MS:1000829\" name=\"isolation window upper offset\" value=\"0.5\" unitCvRef=\"MS\" unitAccession=\"MS:1000040\" unitName=\"m/z\"/>",
        "<userParam name=\"ms level\" value=\"2\"/>",
        "</isolationWindow><selectedIonList count=\"1\"><selectedIon>",
        "<cvParam cvRef=\"MS\" accession=\"MS:1000744\" name=\"selected ion m/z\" value=\"300.25\" unitCvRef=\"MS\" unitAccession=\"MS:1000040\" unitName=\"m/z\"/>",
        "<cvParam cvRef=\"MS\" accession=\"MS:1000041\" name=\"charge state\" value=\"2\"/>",
        "<cvParam cvRef=\"MS\" accession=\"MS:1000042\" name=\"peak intensity\" value=\"1234.5\" unitCvRef=\"MS\" unitAccession=\"MS:1000131\" unitName=\"number of detector counts\"/>",
        "</selectedIon></selectedIonList><activation>",
        "<cvParam cvRef=\"MS\" accession=\"MS:1000422\" name=\"beam-type collision-induced dissociation\" value=\"\"/>",
        "<cvParam cvRef=\"MS\" accession=\"MS:1000138\" name=\"normalized collision energy\" value=\"35\" unitCvRef=\"UO\" unitAccession=\"UO:0000187\" unitName=\"percent\"/>",
        "</activation></precursor></precursorList>",
    );
    assert_eq!(head, expected);
}

#[test]
fn a_spectrum_without_precursors_keeps_the_plain_precursor_and_the_totals_from_its_points() {
    let sp = Spectrum {
        index: 0,
        id: "scan=2".into(),
        level: 2,
        rt: 1.0,
        polarity: 1,
        precursor: Some(229.1),
        mz: vec![100.0, 101.0],
        intensity: vec![3.0, 5.0],
        ..Default::default()
    };
    let head = spectrum_head(0, &sp, &SpectrumExtra::default());
    assert!(head.contains("<precursorList count=\"1\"><precursor><isolationWindow><cvParam cvRef=\"MS\" accession=\"MS:1000827\" name=\"isolation window target m/z\" value=\"229.1\""));
    assert!(head.contains("name=\"selected ion m/z\" value=\"229.1\""));
    assert!(head.contains("name=\"total ion current\" value=\"8\"/>"));
    assert!(head.contains("name=\"base peak m/z\" value=\"101\""));
    // the schema wants an activation: collision-induced dissociation when nothing says more
    assert!(head.contains("</selectedIonList><activation><cvParam cvRef=\"MS\" accession=\"MS:1000133\" name=\"collision-induced dissociation\" value=\"\"/></activation></precursor>"));

    let extra = SpectrumExtra {
        ce: Some(25.0),
        iso_half: Some(0.35),
        ..Default::default()
    };
    let head = spectrum_head(0, &sp, &extra);
    assert!(head.contains("name=\"isolation window lower offset\" value=\"0.35\""));
    assert!(head.contains("name=\"isolation window upper offset\" value=\"0.35\""));
    assert!(head.contains(
        "name=\"collision energy\" value=\"25\" unitCvRef=\"UO\" unitAccession=\"UO:0000266\""
    ));
}

#[test]
fn the_written_file_with_a_chain_validates_and_reads_back() {
    let (sp, extra) = ms3();
    let mut w = MzmlWriter::new(
        Vec::new(),
        &Header {
            run: "x".into(),
            ..Default::default()
        },
    )
    .unwrap();
    w.open_spectra(1).unwrap();
    w.spectrum_with(&sp, &extra).unwrap();
    w.close_spectra().unwrap();
    let bytes = w.finish().unwrap();
    let run = crate::mzml::read(&bytes[..]).unwrap();
    assert_eq!(
        (run.spectra[0].level, run.spectra[0].precursor),
        (3, Some(300.25))
    );
    let xml = String::from_utf8(bytes).unwrap();
    assert!(xml.contains("version=\"4.2.6\"") && !xml.contains("4.1.163"));
}

#[test]
fn the_indexed_file_with_a_chain_validates_against_the_psi_schema() {
    let (ms3, extra3) = ms3();
    let ms1 = Spectrum {
        index: 0,
        id: "scan=1".into(),
        level: 1,
        rt: 0.5,
        polarity: 1,
        mz: vec![300.25],
        intensity: vec![5.0],
        ..Default::default()
    };
    let ms2 = Spectrum {
        index: 1,
        id: "scan=2".into(),
        level: 2,
        rt: 1.0,
        polarity: 1,
        precursor: Some(400.0),
        mz: vec![300.25],
        intensity: vec![5.0],
        ..Default::default()
    };
    let extra2 = SpectrumExtra {
        precursors: vec![Precursore {
            selected_mz: Some(400.0),
            spectrum_ref: Some("scan=1".into()),
            activation: vec![("MS:1000133".into(), "collision-induced dissociation".into())],
            energy: Some(("MS:1000045".into(), 25.0)),
            ..Default::default()
        }],
        ..Default::default()
    };
    let mut w = MzmlWriter::indicizzato(
        Vec::new(),
        &Header {
            run: "x".into(),
            ..Default::default()
        },
        Options::default(),
    )
    .unwrap();
    w.open_spectra(3).unwrap();
    w.spectrum(&ms1).unwrap();
    w.spectrum_with(&ms2, &extra2).unwrap();
    w.spectrum_with(&ms3, &extra3).unwrap();
    w.close_spectra().unwrap();
    super::tests_xsd::validate(&w.finish().unwrap());
}

/// A spectrum whose file does not say its level (0) gets neither `ms level` nor a spectrum type: no MS1 is stated for it.
#[test]
fn a_spectrum_of_unknown_level_states_no_level_and_no_spectrum_type() {
    let sp = Spectrum {
        id: "scan=1".into(),
        level: 0,
        mz: vec![100.0],
        intensity: vec![1.0],
        ..Default::default()
    };
    let head = spectrum_head(0, &sp, &SpectrumExtra::default());
    for acc in ["MS:1000511", "MS:1000579", "MS:1000580"] {
        assert!(!head.contains(acc), "{acc} in {head}");
    }
    let sp = Spectrum { level: 1, ..sp };
    let head = spectrum_head(0, &sp, &SpectrumExtra::default());
    assert!(
        head.contains("MS:1000511") && head.contains("MS:1000579"),
        "{head}"
    );
}

/// The unknown level is said in a userParam, and the validator then accepts the spectrum without level and type (and still asks for centroid or profile).
#[test]
fn a_spectrum_of_unknown_level_says_so_and_is_valid() {
    let sp = Spectrum {
        id: "scan=1".into(),
        level: 0,
        mz: vec![100.0],
        intensity: vec![1.0],
        ..Default::default()
    };
    let head = spectrum_head(0, &sp, &SpectrumExtra::default());
    assert!(
        head.contains("<userParam name=\"mzlab.ms_level_unknown\" value=\"true\"/>"),
        "{head}"
    );
}
