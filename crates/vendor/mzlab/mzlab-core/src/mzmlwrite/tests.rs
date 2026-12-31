use super::*;
use crate::mzml;
use crate::numpress;

#[test]
fn what_is_written_is_read_back() {
    let sp = Spectrum { index: 0, id: "sample=1 period=1 cycle=1 experiment=2".into(), level: 2, rt: 1.25, polarity: 1, profile: true, precursor: Some(229.1), mz: vec![100.02, 100.08], intensity: vec![1.5, 2.5], wide: Some(vec![1.5, 2.25]), ..Default::default() };
    let ch = Chromatogram { index: 0, id: "SRM SIC Q1=300.5 Q3=100.25 sample=1".into(), kind: ChromKind::Srm, q1: Some(300.5), q3: Some(100.25), unit: "number of detector counts".into(), time: vec![0.5, 0.75], intensity: vec![3.0, 4.0] };
    let mut w = MzmlWriter::new(Vec::new(), &Header { run: "x".into(), ..Default::default() }).unwrap();
    w.open_spectra(1).unwrap();
    w.spectrum(&sp).unwrap();
    w.close_spectra().unwrap();
    w.open_chromatograms(1).unwrap();
    w.chromatogram(&ch).unwrap();
    w.close_chromatograms().unwrap();
    let bytes = w.finish().unwrap();
    let run = mzml::read(&bytes[..]).unwrap();
    let g = &run.spectra[0];
    assert_eq!((g.id.as_str(), g.level, g.polarity, g.profile, g.precursor), (sp.id.as_str(), 2, 1, true, Some(229.1)));
    assert!(g.rt == 1.25 && g.mz == sp.mz && g.wide == sp.wide);
    let c = &run.chromatograms[0];
    assert_eq!((c.kind, c.q1, c.q3, c.time.clone(), c.intensity.clone()), (ChromKind::Srm, Some(300.5), Some(100.25), ch.time.clone(), ch.intensity.clone()));
}

#[test]
fn filter_string_sits_in_the_scan_and_uv_is_an_absorption_chromatogram() {
    let sp = Spectrum { index: 0, id: "scan=1".into(), level: 1, rt: 1.0, polarity: 1, mz: vec![100.5], intensity: vec![1.0], filter: "+ c ESI Full ms [100-200]".into(), ..Default::default() };
    let uv = Chromatogram { index: 0, id: "UV 254".into(), kind: ChromKind::Pda, q1: None, q3: None, unit: "number of detector counts".into(), time: vec![0.5], intensity: vec![2.0] };
    let mut w = MzmlWriter::new(Vec::new(), &Header { run: "x".into(), ..Default::default() }).unwrap();
    w.open_spectra(1).unwrap();
    w.spectrum(&sp).unwrap();
    w.close_spectra().unwrap();
    w.open_chromatograms(1).unwrap();
    w.chromatogram(&uv).unwrap();
    w.close_chromatograms().unwrap();
    let xml = String::from_utf8(w.finish().unwrap()).unwrap();
    let spectrum = &xml[xml.find("<spectrum ").unwrap()..xml.find("</spectrum>").unwrap()];
    let (scan, rest) = (spectrum.find("<scan>").unwrap(), spectrum.find("MS:1000512").unwrap());
    assert!(scan < rest && rest < spectrum.find("</scan>").unwrap(), "filter string must be inside <scan>");
    assert_eq!(spectrum.matches("MS:1000512").count(), 1);
    assert!(xml.contains("accession=\"MS:1000812\" name=\"absorption chromatogram\""));
    assert!(!xml.contains("MS:1000813"));
    assert_eq!(mzml::read(xml.as_bytes()).unwrap().chromatograms[0].kind, ChromKind::Pda);
}

fn write_one(sp: &Spectrum, opz: Options) -> Vec<u8> {
    let mut w = MzmlWriter::with_options(Vec::new(), &Header { run: "x".into(), ..Default::default() }, opz).unwrap();
    w.open_spectra(1).unwrap();
    w.spectrum(sp).unwrap();
    w.close_spectra().unwrap();
    w.finish().unwrap()
}

#[test]
fn numpress_is_lossy_but_close_and_off_by_default() {
    let mz: Vec<f64> = (0..400).map(|i| 100.0 + i as f64 * 0.37 + (i % 7) as f64 * 1e-3).collect();
    let intensity: Vec<f32> = (0..400).map(|i| 10.0 + ((i * 37) % 1000) as f32).collect();
    let sp = Spectrum { index: 0, id: "scan=1".into(), level: 1, rt: 1.0, polarity: 1, profile: false, mz: mz.clone(), intensity: intensity.clone(), ..Default::default() };
    let plain = write_one(&sp, Options::default());
    let np = write_one(&sp, Options { numpress: true, ..Default::default() });
    assert!(!String::from_utf8_lossy(&plain).contains("MS:1002312"));
    let t = String::from_utf8_lossy(&np);
    assert!(t.contains("MS:1002312") || t.contains("MS:1002746"));
    assert!(np.len() < plain.len());
    // the core reader refuses numpress (the readers of the «aperti» module decode it): read the arrays back with the codec itself
    let text = String::from_utf8(np).unwrap();
    let mut back = Vec::new();
    for part in text.split("<binaryDataArray ").skip(1) {
        let (codec, zlib) = part.split("accession=\"").skip(1).find_map(|a| numpress::of_accession(&a[..a.find('"').unwrap()])).expect("numpress codec");
        let b = part.split("<binary>").nth(1).unwrap().split("</binary>").next().unwrap();
        back.push(numpress::decode_text(codec, zlib, b, 400).unwrap());
    }
    assert_eq!(back.len(), 2);
    for (a, b) in back[0].iter().zip(&mz) { assert!((a - b).abs() < 1e-4, "{a} {b}"); }
    for (a, b) in back[1].iter().zip(&intensity) { assert!(((a - *b as f64) / *b as f64).abs() < 1e-3, "{a} {b}"); }
    let p = &mzml::read(&plain[..]).unwrap().spectra[0];
    assert!(p.mz == mz && p.intensity == intensity);
}

#[test]
fn esc_gives_what_the_four_replacements_gave() {
    let before = |s: &str| {
        s.replace('&', "&amp;")
            .replace('<', "&lt;")
            .replace('>', "&gt;")
            .replace('"', "&quot;")
    };
    for s in [
        "",
        "plain text",
        "FTMS + p NSI Full ms [350.0000-1500.0000]",
        "a & b",
        "<a href=\"x\">&lt;&amp;&gt;</a>",
        "\"&\"<>",
        "&&&&",
        "ÅÅ & é > 日本語 \" <",
        "scan=1 & scan=2",
    ] {
        assert_eq!(esc(s), before(s), "{s:?}");
    }
}

#[test]
fn the_base_peak_of_equal_intensities_is_the_last_and_a_short_wide_array_counts_as_zeros() {
    let sp = Spectrum {
        index: 0,
        id: "scan=1".into(),
        level: 1,
        rt: 1.0,
        polarity: 1,
        mz: vec![100.0, 200.0, 300.0, 400.0],
        intensity: vec![5.0, 9.0, 9.0, 1.0],
        ..Default::default()
    };
    let head = spectrum_head(0, &sp, &SpectrumExtra::default());
    assert!(
        head.contains("name=\"base peak m/z\" value=\"300\""),
        "{head}"
    );
    assert!(head.contains("name=\"total ion current\" value=\"24\""));
    // a scan whose source states no time is written without one, never with a 0
    let untimed = SpectrumExtra { untimed: true, ..SpectrumExtra::default() };
    assert!(head.contains("MS:1000016") && !spectrum_head(0, &sp, &untimed).contains("MS:1000016"));
    let short = Spectrum {
        wide: Some(vec![5.0, 9.0]),
        ..sp
    };
    let head = spectrum_head(0, &short, &SpectrumExtra::default());
    assert!(
        head.contains("name=\"base peak m/z\" value=\"200\"")
            && head.contains("name=\"total ion current\" value=\"14\""),
        "{head}"
    );
}

#[cfg(feature = "cv-extra")]
#[test]
fn a_cv_parameter_of_the_file_is_escaped_in_the_header() {
    let sp = Spectrum {
        index: 0,
        id: "a&b".into(),
        level: 1,
        mz: vec![100.0],
        intensity: vec![1.0],
        ..Default::default()
    };
    let extra = SpectrumExtra {
        params: vec![
            ("cv:MS:1000999".into(), "q \"x\" <y>".into()),
            ("k<".into(), "v&".into()),
        ],
        ..Default::default()
    };
    let head = spectrum_head(0, &sp, &extra);
    assert!(head.contains("id=\"a&amp;b\""));
    assert!(
        head.contains("accession=\"MS:1000999\" name=\"q &quot;x&quot; &lt;y&gt;\" value=\"\"/>"),
        "{head}"
    );
    assert!(head.contains("<userParam name=\"k&lt;\" value=\"v&amp;\"/>"));
}

/// The collision energy and the dwell (ms) an SRM id spells are written (the dwell in seconds, as msconvert writes it) whatever readers the build carries: the `thermo` and `waters` readers modules of the
/// site build mzlab-core without `sciex`, `mzlab-cli file convert` with every feature, and both must write the same mzML.
#[test]
fn an_srm_id_with_energy_and_dwell_writes_them_in_every_build() {
    let ch = Chromatogram { index: 0, id: "SRM SIC Q1=364.5 Q3=159 ce=25 dwell=50".into(), kind: ChromKind::Srm, q1: Some(364.5), q3: Some(159.0), unit: "number of detector counts".into(), time: vec![0.5], intensity: vec![3.0] };
    let mut w = MzmlWriter::new(Vec::new(), &Header { run: "x".into(), ..Default::default() }).unwrap();
    w.open_spectra(0).unwrap();
    w.close_spectra().unwrap();
    w.open_chromatograms(1).unwrap();
    w.chromatogram(&ch).unwrap();
    w.close_chromatograms().unwrap();
    let xml = String::from_utf8(w.finish().unwrap()).unwrap();
    assert!(xml.contains("<userParam name=\"MS_dwell_time\" value=\"0.05\"/>"), "{xml}");
    assert!(xml.contains("name=\"collision energy\" value=\"25\""), "{xml}");
}

/// msconvert says a negative transition only with the sign before its id (and the term of the source file): the written file keeps the polarity term.
#[test]
fn a_negative_msconvert_transition_keeps_its_polarity() {
    let ch = Chromatogram { index: 0, id: "- SRM SIC Q1=364.5 Q3=159".into(), kind: ChromKind::Srm, q1: Some(364.5), q3: Some(159.0), unit: String::new(), time: vec![0.5], intensity: vec![3.0] };
    let mut w = MzmlWriter::new(Vec::new(), &Header::default()).unwrap();
    w.chromatogram(&ch).unwrap();
    let xml = String::from_utf8(w.finish().unwrap()).unwrap();
    assert!(xml.contains("name=\"negative scan\"") && !xml.contains("name=\"positive scan\""), "{xml}");
}

/// The collision energy and the isolation half-width a reader gives a product-ion scan are written whatever features the build has: the engine reads
/// the `.wiff` without `sciex` or `precursori`, and the row of its index is read back from this text, as from `mzlab-cli`'s.
#[test]
fn a_plain_precursor_keeps_its_energy_and_window_in_every_build() {
    let sp = Spectrum { index: 0, id: "s".into(), level: 2, precursor: Some(229.1), mz: vec![100.0], intensity: vec![1.0], ..Default::default() };
    let extra = SpectrumExtra { ce: Some(10.0), iso_half: Some(0.35), ..Default::default() };
    let head = spectrum_head(0, &sp, &extra);
    assert!(head.contains("accession=\"MS:1000045\" name=\"collision energy\" value=\"10\""), "{head}");
    assert!(head.contains("accession=\"MS:1000828\" name=\"isolation window lower offset\" value=\"0.35\""), "{head}");
    assert!(head.contains("accession=\"MS:1000829\" name=\"isolation window upper offset\" value=\"0.35\""), "{head}");
}

#[test]
fn file_content_names_the_kinds_of_spectra_the_reader_gives() {
    let content = |h: &Header| {
        let t = head_text(h, false, false);
        t[t.find("<fileContent>").unwrap()..t.find("</fileContent>").unwrap()].to_string()
    };
    let msn = vec![("MS:1000580".to_string(), "MSn spectrum".to_string())];
    // a reader that says nothing keeps the MS1 term; MSn only adds; a run of MSn alone has no MS1 term
    assert!(content(&Header::default()).contains("MS:1000579"));
    let both = content(&Header { content: msn.clone(), ..Default::default() });
    assert!(both.contains("MS:1000579") && both.contains("MS:1000580"));
    let only = content(&Header { content: msn, no_ms1: true, ..Default::default() });
    assert!(!only.contains("MS:1000579") && only.contains("MS:1000580"));
}

#[test]
fn the_privacy_rule_drops_folder_computer_and_user_from_the_run() {
    let doc = r#"{"schema":"method/1","origin":{"source_path":"D:\\Lab\\Study_A\\sample_01.raw"},"operator":{"user":"someone","computer":"PC-EXAMPLE"}}"#;
    let h = Header {
        run_params: vec![
            ("opentfraw.computer_name".into(), "PC-EXAMPLE".into()),
            ("opentfraw.original_file_path".into(), "D:\\Lab\\Study_A".into()),
            ("opentfraw.sample_id".into(), "s1".into()),
            (crate::method::USERPARAM.into(), doc.into()),
        ],
        ..Default::default()
    };
    let kept = head_text(&h, false, false);
    assert!(kept.contains("PC-EXAMPLE") && kept.contains("Study_A"), "{kept}");
    let t = head_text(&h, false, true);
    for gone in ["PC-EXAMPLE", "Study_A", "someone", "opentfraw.computer_name", "original_file_path"] {
        assert!(!t.contains(gone), "{gone} in {t}");
    }
    assert!(t.contains("opentfraw.sample_id") && t.contains("sample_01.raw"), "{t}");
    // the download (`compression_options`) scrubs, an internal read does not
    assert!(compression_options("standard").unwrap().scrub_origin && !Options::default().scrub_origin);
}

#[test]
fn a_spectrum_has_one_type_and_an_unknown_level_says_so_after_its_terms() {
    let text = |level, sim| {
        let sp = Spectrum { id: "scan=1".into(), level, ..Spectrum::default() };
        spectrum_head(0, &sp, &SpectrumExtra { sim, ..SpectrumExtra::default() })
    };
    let sim = text(1, true);
    assert!(sim.contains("MS:1000582") && !sim.contains("MS:1000579"), "{sim}");
    assert!(text(1, false).contains("MS:1000579"));
    let unknown = text(0, false);
    assert!(unknown.contains("MS:1000294") && !unknown.contains("MS:1000511"), "{unknown}");
    // the schema wants every cvParam of an element before its first userParam
    let (user, scans) = (unknown.find("<userParam").unwrap(), unknown.find("<scanList").unwrap());
    assert!(!unknown[user..scans].contains("<cvParam"), "{unknown}");
}

#[test]
fn a_run_with_no_model_has_the_parent_term() {
    let t = head_text(&Header::default(), false, false);
    assert!(t.contains("<instrumentConfiguration id=\"IC1\"><cvParam cvRef=\"MS\" accession=\"MS:1000031\" name=\"instrument model\""), "{t}");
}

#[test]
fn large_array_keeps_the_prefix_and_reuses_the_output_buffer() {
    let mut enc = Encoding::new(Options::default());
    let values: Vec<_> = (0..8192).map(|i| 100.0 + i as f64 * 0.37).collect();
    let mut text = String::from("<binaryDataArrayList>");
    let start = text.len();
    enc.array(&mut text, "mz", "mz", Data::F64(&values)).unwrap();
    assert!(text.starts_with("<binaryDataArrayList>"));
    let first = text[start..].to_owned();
    assert!(first.len() > 8192);
    let capacity = text.capacity();
    text.truncate(start);
    enc.array(&mut text, "mz", "mz", Data::F64(&values)).unwrap();
    assert_eq!(&text[start..], first);
    assert_eq!(text.capacity(), capacity);
}
