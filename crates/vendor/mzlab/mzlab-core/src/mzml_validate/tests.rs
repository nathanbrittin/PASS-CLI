//! The validator on the files the writer and `tools/mzml_msconvert_synthetic.py` produce: valid, and the checks that must not be silent.
use super::*;
use crate::mzml::{ChromKind, Chromatogram, Spectrum};
use crate::mzmlwrite::{Header, MzmlWriter, Options};

pub(super) fn spectrum(i: usize, level: u8, mz: Vec<f64>) -> Spectrum {
    let n = mz.len();
    Spectrum {
        index: i,
        id: format!("scan={}", i + 1),
        level,
        rt: 0.5 + i as f64,
        polarity: 1,
        profile: false,
        mz,
        intensity: (0..n).map(|k| 10.0 + k as f32).collect(),
        filter: "+ c ESI Full ms [100.00-900.00]".into(),
        precursor: (level > 1).then_some(445.12),
        ..Default::default()
    }
}

/// Three spectra (the second one MS2) and two chromatograms, written by `MzmlWriter`; `sorted: false` writes the m/z of the first spectrum backwards.
pub(super) fn written(indexed: bool, opz: Options, sorted: bool) -> Vec<u8> {
    let h = Header {
        run: "x".into(),
        sources: vec!["x.raw".into()],
        components: [
            ("source", "MS:1000073", "electrospray ionization"),
            ("analyzer", "MS:1000081", "quadrupole"),
            ("detector", "MS:1000253", "electron multiplier"),
        ]
        .map(|(k, a, n)| (k.into(), a.into(), n.into()))
        .to_vec(),
        ..Default::default()
    };
    let mut w = if indexed {
        MzmlWriter::indicizzato(Vec::new(), &h, opz)
    } else {
        MzmlWriter::with_options(Vec::new(), &h, opz)
    }
    .unwrap();
    w.open_spectra(3).unwrap();
    let first = if sorted {
        vec![100.5, 200.25, 300.125]
    } else {
        vec![300.125, 200.25, 100.5]
    };
    w.spectrum(&spectrum(0, 1, first)).unwrap();
    w.spectrum(&spectrum(1, 2, vec![110.5, 120.25, 130.0, 140.5]))
        .unwrap();
    w.spectrum(&spectrum(2, 1, vec![105.0, 205.0])).unwrap();
    w.close_spectra().unwrap();
    w.open_chromatograms(2).unwrap();
    let ch = |index: usize, id: &str, kind| Chromatogram {
        index,
        id: id.into(),
        kind,
        q1: None,
        q3: None,
        unit: "number of detector counts".into(),
        time: vec![0.5, 1.5],
        intensity: vec![30.0, 31.0],
    };
    w.chromatogram(&ch(0, "TIC", ChromKind::Tic)).unwrap();
    w.chromatogram(&Chromatogram {
        q1: Some(445.1),
        q3: Some(150.2),
        ..ch(1, "SRM", ChromKind::Srm)
    })
    .unwrap();
    w.close_chromatograms().unwrap();
    w.finish().unwrap()
}

pub(super) fn report(b: &[u8]) -> Report {
    validate(b).unwrap()
}

pub(super) fn errors(r: &Report) -> Vec<&'static str> {
    r.problems
        .iter()
        .filter(|p| p.severity == Severity::Error)
        .map(|p| p.code)
        .collect()
}

pub(super) fn show_all(r: &Report) -> String {
    r.problems
        .iter()
        .map(|p| {
            format!(
                "{} {} {} {}",
                p.severity.as_str(),
                p.path,
                p.code,
                p.message
            )
        })
        .collect::<Vec<_>>()
        .join("\n")
}

#[test]
fn the_vocabulary_table_is_loaded() {
    assert!(terms() > 5000);
}

#[test]
fn the_indexed_file_of_the_writer_is_valid() {
    let r = report(&written(true, Options::default(), true));
    assert!(
        r.is_valid() && r.indexed && (r.spectra, r.chromatograms) == (3, 2),
        "{}",
        show_all(&r)
    );
    assert!(r.problems.is_empty(), "{}", show_all(&r));
}

#[test]
fn the_plain_file_and_the_numpress_file_are_valid() {
    for opz in [
        Options::default(),
        Options {
            numpress: true,
            ..Options::default()
        },
    ] {
        let r = report(&written(false, opz, true));
        assert!(r.is_valid() && !r.indexed, "{}", show_all(&r));
        let r = report(&written(true, opz, true));
        assert!(r.is_valid(), "{}", show_all(&r));
    }
}

#[test]
fn the_pass_hands_over_what_the_file_holds() {
    let mut got = Vec::new();
    let r = analyze(&written(true, Options::default(), true)[..], &mut |i| {
        got.push(i)
    })
    .unwrap();
    assert!(r.is_valid());
    let specs: Vec<&SpecInfo> = got
        .iter()
        .filter_map(|i| {
            if let Item::Spectrum(s) = i {
                Some(s)
            } else {
                None
            }
        })
        .collect();
    assert_eq!(specs.len(), 3);
    assert_eq!(
        (specs[1].level, specs[1].polarity, specs[1].rt),
        (2, 1, Some(1.5))
    );
    assert_eq!(specs[1].precursors, vec![(Some(445.12), None)]);
    assert_eq!(specs[1].mz, vec![110.5, 120.25, 130.0, 140.5]);
    assert_eq!(specs[1].intensity, vec![10.0, 11.0, 12.0, 13.0]);
    let srm = got
        .iter()
        .find_map(|i| {
            if let Item::Chromatogram(c) = i {
                Some(c)
            } else {
                None
            }
            .filter(|c| c.id == "SRM")
        })
        .unwrap();
    assert_eq!(
        (srm.kind.as_str(), srm.q1, srm.q3),
        ("MS:1001473", Some(445.1), Some(150.2))
    );
}

#[test]
fn a_file_that_is_not_xml_or_not_mzml_says_so() {
    // text with no element is not XML: the strict pass says so before the structure
    assert_eq!(errors(&report(b"just text")), ["xml"]);
    assert_eq!(errors(&report(b"<html><body/></html>")), ["root"]);
    assert_eq!(errors(&report(b"")), ["required"]);
}

/// The file `tools/mzml_msconvert_synthetic.py` writes (`variant`), or `None` when this machine has no `python3` with numpy.
fn synthetic(variant: &str) -> Option<Vec<u8>> {
    let script = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tools/mzml_msconvert_synthetic.py");
    let out = std::env::temp_dir().join(format!(
        "mzlab-valida-{}-{variant}.mzML",
        std::process::id()
    ));
    let ok = std::process::Command::new("python3")
        .arg(script)
        .arg(&out)
        .args(["--scans", "6", "--variant", variant])
        .status()
        .ok()?
        .success();
    let bytes = if ok { std::fs::read(&out).ok() } else { None };
    std::fs::remove_file(&out).ok();
    if bytes.is_none() {
        eprintln!("skipped: no python3 with numpy");
    }
    bytes
}

#[test]
fn the_msconvert_style_synthetic_file_is_valid() {
    let Some(b) = synthetic("base") else { return };
    let r = report(&b);
    assert!(
        r.is_valid() && r.indexed && r.spectra == 6,
        "{}",
        show_all(&r)
    );
}

#[test]
fn the_synthetic_variants_that_are_broken_are_caught() {
    for (variant, code) in [
        ("indice_falso", "index.offset"),
        ("accessione_ignota", "accession"),
    ] {
        let Some(b) = synthetic(variant) else { return };
        assert!(
            errors(&report(&b)).contains(&code),
            "{variant}: {}",
            show_all(&report(&b))
        );
    }
}

#[test]
fn scan_start_time_in_seconds_by_unit_name_or_accession() {
    let minute = "unitAccession=\"UO:0000031\" unitName=\"minute\"";
    let rts = |unit: &str| -> Vec<Option<f64>> {
        let b = String::from_utf8(written(false, Options::default(), true))
            .unwrap()
            .replace(minute, unit);
        let mut got = Vec::new();
        analyze(b.as_bytes(), &mut |i| {
            if let Item::Spectrum(s) = i {
                got.push(s.rt)
            }
        })
        .unwrap();
        got
    };
    let minutes = rts(minute);
    assert_eq!(minutes[1], Some(1.5));
    let in_min = |v: &[Option<f64>]| v.iter().map(|r| r.map(|x| x * 60.0)).collect::<Vec<_>>();
    for unit in [
        "unitAccession=\"UO:0000010\"",
        "unitName=\"second\"",
        "unitAccession=\"UO:0000010\" unitName=\"second\"",
    ] {
        assert_eq!(in_min(&rts(unit)), minutes, "{unit}");
    }
    // milliseconds and hours as the parser reads them, not as minutes
    let ms = rts("unitAccession=\"UO:0000028\" unitName=\"millisecond\"");
    assert_eq!(ms[1], Some(1.5 / 60_000.0));
    assert_eq!(rts("unitName=\"hour\"")[1], Some(90.0));
}

/// A numpress m/z array whose last point sits exactly where the line through the two before it puts it ends with a zero residual: only the declared
/// length tells it from the padding, so the validator must hand that length to the decoder.
#[test]
fn a_numpress_array_ending_on_its_prediction_has_all_its_values() {
    let h = Header::default();
    let opz = Options {
        numpress: true,
        ..Options::default()
    };
    let mut w = MzmlWriter::with_options(Vec::new(), &h, opz).unwrap();
    w.open_spectra(8).unwrap();
    for t in 0..8 {
        let mz: Vec<f64> = (0..40)
            .map(|i| 100.0 + i as f64 * 3.17 + t as f64 * 0.013)
            .collect();
        w.spectrum(&spectrum(t, 1, mz)).unwrap();
    }
    w.close_spectra().unwrap();
    let r = report(&w.finish().unwrap());
    assert!(r.is_valid(), "{}", show_all(&r));
}

#[test]
fn an_optical_spectrum_is_profile_and_needs_no_ms_level() {
    let h = Header {
        run: "x".into(),
        sources: vec!["x.wiff".into()],
        ..Default::default()
    };
    let mut w = MzmlWriter::indicizzato(Vec::new(), &h, Options::default()).unwrap();
    w.open_spectra(1).unwrap();
    w.uv_spectrum(0, 0.25, &[200.0, 202.0, 204.0], &[1.5, 2.5, 3.5])
        .unwrap();
    w.close_spectra().unwrap();
    let b = w.finish().unwrap();
    let r = report(&b);
    assert!(errors(&r).is_empty(), "{}", show_all(&r));
}

#[test]
fn text_event_limit_excludes_the_next_tag_even_across_reads() {
    struct Chunks<'a>(&'a [u8], usize);
    impl Read for Chunks<'_> {
        fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
            let n = self.1.min(buf.len());
            self.0.read(&mut buf[..n])
        }
    }

    const LIMIT: usize = 1024;
    let xml = String::from_utf8(written(false, Options::default(), true)).unwrap();
    let (before, after) = xml.rsplit_once("</mzML>").unwrap();
    for size in [LIMIT - 1, LIMIT, LIMIT + 1] {
        let doc = format!("{}{}</mzML>{after}", before.trim_end(), " ".repeat(size));
        for chunk in [usize::MAX, 17, 1] {
            let result = validate_with_event_limit(Chunks(doc.as_bytes(), chunk), LIMIT);
            if size <= LIMIT {
                let report = result.unwrap();
                assert!(errors(&report).is_empty(), "{}", show_all(&report));
            } else {
                let err = result.unwrap_err();
                assert_eq!(err.key, "err.file.mzmlInvalid");
                assert_eq!(
                    err.params[0].1,
                    format!("XML event or text exceeds {LIMIT} bytes")
                );
            }
        }
    }
}

#[test]
fn delimiter_lookahead_is_only_for_text_and_cannot_extend_the_event() {
    use std::io::BufRead;
    for prefix in ["<tag", "<!--", "&amp", "text"] {
        for delimiter in ["<", "&"] {
            let input = format!("{prefix}{delimiter}more");
            let mut tee = index::Tee::new(input.as_bytes());
            tee.begin_event(prefix.len());
            tee.read_exact(&mut [0; 4]).unwrap();
            if prefix == "text" {
                assert_eq!(tee.fill_buf().unwrap(), delimiter.as_bytes());
                assert!(!tee.exceeded);
                tee.consume(1);
            }
            assert!(tee.fill_buf().is_err());
            assert!(tee.exceeded);
        }
    }
}

#[test]
fn captured_fragments_share_one_decoded_byte_limit_in_plain_and_gzip_xml() {
    use flate2::read::{GzEncoder, MultiGzDecoder};

    const LIMIT: usize = 1024;
    let xml = String::from_utf8(written(false, Options::default(), true)).unwrap();
    let (before, rest) = xml.split_once("<binary>").unwrap();
    let (data, after) = rest.split_once("</binary>").unwrap();
    let check = |field: &str, gzip: bool| {
        let doc = format!("{before}<binary>{field}</binary>{after}");
        if gzip {
            let compressed = GzEncoder::new(doc.as_bytes(), flate2::Compression::fast());
            validate_with_event_limit(MultiGzDecoder::new(compressed), LIMIT)
        } else {
            validate_with_event_limit(doc.as_bytes(), LIMIT)
        }
    };
    for gzip in [false, true] {
        let bytes = data.as_bytes();
        let mixed = format!(
            "{}&#{};&#x{:X};<![CDATA[{}]]>",
            &data[..1],
            bytes[1],
            bytes[2],
            &data[3..]
        );
        let report = check(&mixed, gzip).unwrap();
        assert!(errors(&report).is_empty(), "{}", show_all(&report));

        for (last, len) in [
            ("z", 1),
            ("&#122;", 1),
            ("&#xE9;", 2),
            ("&amp;", 1),
            ("<![CDATA[zz]]>", 2),
        ] {
            let prefix = format!("{}<![CDATA[y]]>&#120;", "x".repeat(LIMIT - len - 2));
            check(&format!("{prefix}{last}"), gzip).unwrap();
            let err = check(&format!("x{prefix}{last}"), gzip).unwrap_err();
            assert_eq!(
                err.params[0].1,
                format!("XML event or text exceeds {LIMIT} bytes")
            );
        }
        for bad in ["&#0;", "&#xD800;", "&#xZZ;", "&external;"] {
            let report = check(bad, gzip).unwrap();
            assert!(errors(&report).contains(&"xml"), "{}", show_all(&report));
        }
    }
}

#[test]
fn numeric_references_require_unsigned_digits_in_text_and_attributes() {
    use flate2::read::{GzEncoder, MultiGzDecoder};

    let xml = String::from_utf8(written(false, Options::default(), true)).unwrap();
    for (reference, valid) in [
        ("&#65;", true),
        ("&#x41;", true),
        ("&#x4a;", true),
        ("&#+65;", false),
        ("&#x+41;", false),
    ] {
        for element in [
            format!("<userParam name=\"test\">{reference}</userParam>"),
            format!("<userParam name=\"{reference}\"/>"),
        ] {
            let doc = xml.replacen("</run>", &format!("{element}</run>"), 1);
            assert_ne!(doc, xml);
            let compressed = GzEncoder::new(doc.as_bytes(), flate2::Compression::fast());
            for r in [
                report(doc.as_bytes()),
                validate(MultiGzDecoder::new(compressed)).unwrap(),
            ] {
                if valid {
                    assert!(errors(&r).is_empty(), "{element} {}", show_all(&r));
                } else {
                    assert!(
                        r.problems.iter().any(|p| p.severity == Severity::Error
                            && p.code == "xml"
                            && p.message.contains(reference)),
                        "{element} {}",
                        show_all(&r)
                    );
                }
            }
        }
    }
}
