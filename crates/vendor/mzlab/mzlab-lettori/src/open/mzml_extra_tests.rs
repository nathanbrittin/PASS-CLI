//! What a spectrum read from an mzML keeps in the one we write: precursors, terms and free parameters in the element they come from. Invented values.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]
use super::super::mzml_terms;
use super::*;
use mzlab_core::mzml::Spectrum;
use mzlab_core::mzmlwrite::{Header, MzmlWriter};

fn cv(acc: &str, name: &str, value: &str, unit: &str) -> String {
    let u = match unit {
        "" => String::new(),
        u => format!(
            r#" unitCvRef="{}" unitAccession="{u}" unitName="u""#,
            &u[..2]
        ),
    };
    format!(r#"<cvParam cvRef="MS" accession="{acc}" name="{name}" value="{value}"{u}/>"#)
}

/// An MS2 with everything a precursor can say.
fn ms2() -> String {
    let scan = cv("MS:1000016", "scan start time", "2.5", "UO:0000031")
        + &cv("MS:1000927", "ion injection time", "12.5", "UO:0000028")
        + &cv("MS:1000616", "preset scan configuration", "3", "")
        + &cv("MS:9999999", "a term of tomorrow", "7", "")
        + r#"<userParam name="[Trailer]Mono m/z:" value="401.25"/><scanWindowList count="2"><scanWindow>"#
        + &cv("MS:1000501", "scan window lower limit", "100", "MS:1000040")
        + &cv("MS:1000500", "scan window upper limit", "300", "MS:1000040")
        + "</scanWindow><scanWindow>"
        + &cv("MS:1000501", "scan window lower limit", "500", "MS:1000040")
        + &cv("MS:1000500", "scan window upper limit", "900", "MS:1000040")
        + "</scanWindow></scanWindowList>";
    let window = cv(
        "MS:1000827",
        "isolation window target m/z",
        "401.5",
        "MS:1000040",
    ) + &cv(
        "MS:1000828",
        "isolation window lower offset",
        "0.75",
        "MS:1000040",
    ) + &cv(
        "MS:1000829",
        "isolation window upper offset",
        "1.25",
        "MS:1000040",
    );
    let ion = |mz: &str| {
        cv("MS:1000744", "selected ion m/z", mz, "MS:1000040")
            + &cv("MS:1000041", "charge state", "3", "")
            + &cv("MS:1000042", "peak intensity", "8000", "MS:1000131")
    };
    let activation = cv("MS:1000422", "an old name of HCD", "", "")
        + &cv("MS:1002678", "supplemental beam-type CID", "", "")
        + &cv("MS:1000045", "collision energy", "35", "UO:0000266")
        + &cv(
            "MS:1002680",
            "supplemental collision energy",
            "15",
            "UO:0000266",
        );
    format!(
        r#"<spectrum index="1" id="scan=2" defaultArrayLength="2">{}{}{}<scanList count="1">{}<scan instrumentConfigurationRef="IC1">{scan}</scan></scanList><precursorList count="1"><precursor spectrumRef="scan=1"><isolationWindow>{window}</isolationWindow><selectedIonList count="2"><selectedIon>{}</selectedIon><selectedIon>{}</selectedIon></selectedIonList><activation>{activation}</activation></precursor></precursorList><binaryDataArrayList count="0"/></spectrum>"#,
        cv("MS:1000511", "ms level", "2", ""),
        cv("MS:1000285", "total ion current", "12345", ""),
        cv("MS:1000796", "spectrum title", "a &lt;title&gt;", ""),
        cv("MS:1000795", "no combination", "", ""),
        ion("401.25"),
        ion("402.25"),
    )
}

#[test]
fn the_precursor_keeps_its_ion_window_and_activation() {
    let e = extra_di(ms2().as_bytes());
    let p = &e.precursors[0];
    assert_eq!(e.precursors.len(), 1);
    assert_eq!(p.spectrum_ref.as_deref(), Some("scan=1"));
    assert_eq!((p.selected_mz, p.charge), (Some(401.25), Some(3)));
    assert_eq!(p.intensity, Some(8000.0));
    let window = (p.iso_target, p.iso_lower, p.iso_upper);
    assert_eq!(window, (Some(401.5), Some(0.75), Some(1.25)));
    let methods: Vec<&str> = p.activation.iter().map(|(a, _)| a.as_str()).collect();
    assert_eq!(methods, ["MS:1000422", "MS:1002678"]);
    assert_eq!(
        p.activation[0].1,
        "beam-type collision-induced dissociation"
    );
    assert_eq!(p.energy, Some(("MS:1000045".into(), 35.0)));
    assert_eq!((e.tic, e.window), (Some(12345.0), Some((100.0, 900.0))));
}

#[test]
fn terms_stay_in_their_element_and_the_unknown_ones_are_free_parameters() {
    let e = extra_di(ms2().as_bytes());
    let scan: Vec<&str> = e.scan_params.iter().map(|p| p.accession.as_str()).collect();
    assert_eq!(scan, ["MS:1000927", "MS:1000616"]);
    let ms = Some(("UO:0000028".to_string(), "millisecond".to_string()));
    assert_eq!(e.scan_params[0].unit, ms);
    assert_eq!(e.cv_params[0].value, "a <title>");
    let free = |n: &str| e.params.iter().find(|p| p.0 == n).map(|p| p.1.as_str());
    assert_eq!(free("MS:9999999 a term of tomorrow"), Some("7"));
    assert_eq!(free("[Trailer]Mono m/z:"), Some("401.25"));
    assert_eq!(free("MS:1002680 supplemental collision energy"), Some("15"));
    // the writer holds one ion for each precursor: a second one is not lost
    assert_eq!(free("MS:1000744 selected ion m/z"), Some("402.25"));
}

#[test]
fn a_unit_the_term_does_not_take_makes_a_free_parameter() {
    let time = cv("MS:1000927", "ion injection time", "3", "UO:0000010");
    let e = extra_di(
        format!("<spectrum><scanList><scan>{time}</scan></scanList></spectrum>").as_bytes(),
    );
    assert!(e.scan_params.is_empty());
    assert_eq!(e.params[0].1, "3");
}

#[test]
fn every_term_passes_the_check_of_a_conversion_and_reads_back() {
    let e = extra_di(ms2().as_bytes());
    let mut w = MzmlWriter::new(Vec::new(), &Header::default()).unwrap();
    let spectrum = |id: &str, level| Spectrum {
        id: id.into(),
        level,
        rt: 2.5,
        mz: vec![100.5, 200.5],
        intensity: vec![1.0, 2.0],
        ..Spectrum::default()
    };
    w.open_spectra(3).unwrap();
    w.spectrum(&spectrum("scan=1", 1)).unwrap();
    w.spectrum_with(&spectrum("scan=2", 2), &e).unwrap();
    let mut all = SpectrumExtra::default();
    let mut methods = Precursore {
        selected_mz: Some(300.5),
        ..Precursore::default()
    };
    for line in mzml_terms::TERMS.lines() {
        let acc = format!("MS:{}", &line[..7]);
        let unit = match line.as_bytes()[7] {
            b's' | b't' => "UO:0000010",
            b'm' => "UO:0000028",
            b'v' => "UO:0000218",
            b'z' => "MS:1000040",
            b'r' => "MS:1000807",
            b'k' => "MS:1002814",
            b'a' => {
                methods.activation.push((acc, line[8..].to_string()));
                continue;
            }
            _ => "",
        };
        let g = tag_di(&cv(&acc, "x", "1", unit)).remove(0);
        // the types of a spectrum exclude each other
        let own = ["MS:10003", "MS:10005", "MS:100078"]
            .iter()
            .any(|t| acc.starts_with(t));
        if !own || acc == "MS:1000502" {
            all.scan_params.push(Walk::term(&g).unwrap().0);
        }
    }
    all.precursors.push(methods);
    w.spectrum_with(&spectrum("scan=3", 2), &all).unwrap();
    w.close_spectra().unwrap();
    let file = w.finish().unwrap();
    mzlab_core::mzml_validate::check_written(&file[..]).unwrap();
    let text = String::from_utf8(file).unwrap();
    let at = text.find("<spectrum index=\"1\"").unwrap();
    let mut again = extra_di(&text.as_bytes()[at..]);
    again.params.retain(|p| !p.0.contains("no combination"));
    assert_eq!(again.precursors, e.precursors);
    assert_eq!(
        (again.scan_params, again.cv_params),
        (e.scan_params, e.cv_params)
    );
    assert_eq!((again.params, again.tic), (e.params, e.tic));
}

#[test]
fn the_energy_in_electronvolt_is_the_one_kept() {
    let text = format!(
        "<spectrum><precursorList><precursor><isolationWindow>{}</isolationWindow><activation>{}{}</activation></precursor></precursorList></spectrum>",
        cv("MS:1000828", "isolation window lower offset", "-0.5", "MS:1000040"),
        cv("MS:1000138", "normalized collision energy", "30", "UO:0000187"),
        cv("MS:1000045", "collision energy", "24.5", "UO:0000266"),
    );
    let e = extra_di(text.as_bytes());
    assert_eq!(e.precursors[0].energy, Some(("MS:1000045".into(), 24.5)));
    assert_eq!(e.precursors[0].iso_lower, Some(0.5));
    let other = ("MS:1000138 normalized collision energy".into(), "30".into());
    assert_eq!(e.params, [other]);
}

#[test]
fn a_parent_scan_the_file_lacks_is_not_named() {
    let index: Vec<ScanEntry> = ["scan=5", "scan=10", "scan=1"]
        .map(|id| ScanEntry {
            id: id.into(),
            rt: 1.0,
            livello: 1,
            polarita: 1,
            tic: 0.0,
            base_peak: None,
            filtro: String::new(),
            precursore: None,
            position: None,
        })
        .into();
    let mut list = extra_di(ms2().as_bytes()).precursors;
    known_parents(&mut list, &index, &by_id(&index));
    assert_eq!(list[0].spectrum_ref.as_deref(), Some("scan=1"));
    known_parents(&mut list, &index[..2], &by_id(&index[..2]));
    assert_eq!(list[0].spectrum_ref, None);
}

#[test]
fn a_spectrum_of_its_own_type_has_that_type_only() {
    let text = format!(
        "<spectrum>{}</spectrum>",
        cv("MS:1000341", "precursor ion spectrum", "", "")
    );
    let e = extra_di(text.as_bytes());
    let mut w = MzmlWriter::new(Vec::new(), &Header::default()).unwrap();
    let s = Spectrum {
        id: "scan=1".into(),
        level: 2,
        ..Spectrum::default()
    };
    w.open_spectra(1).unwrap();
    w.spectrum_with(&s, &e).unwrap();
    let text = String::from_utf8(w.finish().unwrap()).unwrap();
    assert!(text.contains("MS:1000341") && !text.contains("MS:1000580"));
}

#[test]
fn the_product_window_is_its_own_field_not_a_user_param() {
    let spectrum = br#"<spectrum id="scan=1"><cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="2"/><precursorList count="1"><precursor><isolationWindow><cvParam cvRef="MS" accession="MS:1000827" name="isolation window target m/z" value="301.25"/></isolationWindow></precursor></precursorList><productList count="1"><product><isolationWindow><cvParam cvRef="MS" accession="MS:1000827" name="isolation window target m/z" value="123.5"/><cvParam cvRef="MS" accession="MS:1000828" name="isolation window lower offset" value="0.4"/></isolationWindow></product></productList><binaryDataArrayList count="0"/></spectrum>"#;
    let e = extra_di(spectrum);
    assert_eq!(e.product, Some(123.5));
    assert!(e.params.iter().all(|(_, v)| v != "123.5"));
    // the other terms of the product window are kept as userParams
    assert!(e.params.iter().any(|(_, v)| v == "0.4"));
    assert_eq!(extra_di(b"<spectrum/>").product, None);
}

#[test]
fn a_padded_product_target_is_still_read() {
    let spectrum = br#"<spectrum><productList count="1"><product><isolationWindow><cvParam cvRef="MS" accession="MS:1000827" name="isolation window target m/z" value=" 147.25 "/></isolationWindow></product></productList></spectrum>"#;
    assert_eq!(extra_di(spectrum).product, Some(147.25));
}

#[test]
fn a_product_target_that_is_not_finite_is_not_kept() {
    let spectrum = br#"<spectrum><productList count="1"><product><isolationWindow><cvParam cvRef="MS" accession="MS:1000827" name="isolation window target m/z" value="1e999"/></isolationWindow></product></productList></spectrum>"#;
    assert_eq!(extra_di(spectrum).product, None);
}

#[test]
fn a_summed_spectrum_keeps_its_combination_and_its_time_range() {
    let spectrum = br#"<spectrum id="scan=1"><cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="1"/><scanList count="2"><cvParam cvRef="MS" accession="MS:1000571" name="sum of spectra"/><scan><cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="60" unitName="second"/></scan><scan><cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="1.5" unitName="minute"/></scan></scanList><binaryDataArrayList count="0"/></spectrum>"#;
    let e = extra_di(spectrum);
    assert_eq!((e.combination, e.rt_end), (Some(571), Some(1.5)));
    assert!(e.params.is_empty(), "{:?}", e.params);
    // one scan, or no combination term: nothing to keep
    let one = br#"<spectrum><scanList count="1"><cvParam cvRef="MS" accession="MS:1000795" name="no combination"/><scan><cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="1" unitName="minute"/></scan></scanList></spectrum>"#;
    let e = extra_di(one);
    assert_eq!((e.combination, e.rt_end), (None, None));
}

#[test]
fn the_end_of_a_combined_spectrum_is_the_last_scans_own_time() {
    let scan = |t: &str| {
        format!(
            r#"<scan><cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="{t}" unitCvRef="UO" unitAccession="UO:0000010" unitName=""/></scan>"#
        )
    };
    let wrap = |body: String| {
        format!(
            r#"<spectrum id="s"><scanList count="9"><cvParam cvRef="MS" accession="MS:1000575" name="mean of spectra"/>{body}</scanList></spectrum>"#
        )
    };
    // the unit by its accession alone: seconds
    let e = extra_di(wrap(scan("60") + &scan("120")).as_bytes());
    assert_eq!((e.combination, e.rt_end), (Some(575), Some(2.0)));
    // more scans than the parameter list keeps: still the last one
    let many: String = (1..=80).map(|k| scan(&(k * 60).to_string())).collect();
    assert_eq!(extra_di(wrap(many).as_bytes()).rt_end, Some(80.0));
    // a last scan without a time gives no end, never an earlier scan's time
    let open = r#"<scan><cvParam cvRef="MS" accession="MS:1000512" name="filter string" value="x"/></scan>"#;
    let e = extra_di(wrap(scan("60") + &scan("120") + open).as_bytes());
    assert_eq!(e.rt_end, None);
}
