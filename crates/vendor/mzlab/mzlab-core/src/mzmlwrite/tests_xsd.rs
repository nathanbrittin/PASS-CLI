//! The indexed file against the PSI schemas (`xmllint`): the current `mzML1.1.3_idx.xsd` (with `mzML1.1.1.xsd`) and the older `mzML1.1.2_idx.xsd`
//! (with `mzML1.1.0.xsd`, stricter on the run id), which tools that predate 1.1.1 still use. The schemas come from a pinned commit of HUPO-PSI/mzML into
//! a cache folder. A missing `xmllint`, `curl` or network fails the test: only `MZLAB_XSD_OFFLINE=1` skips it, on purpose, for an offline run.
use super::tests_index::{indexed_header, indexed_sample};
use crate::mzml::Spectrum;
use crate::mzmlwrite::{Header, MzmlWriter, Options, ProcStep, SpectrumExtra};
use std::path::PathBuf;
use std::process::Command;

const BASE: &str =
    "https://raw.githubusercontent.com/HUPO-PSI/mzML/47c499dad822c63e86c0c2d030ccfffa9f6c28f5/schema/schema_1.1/";
/// The index schemas checked, newest first; each includes its main schema.
const INDEXED: [&str; 2] = ["mzML1.1.3_idx.xsd", "mzML1.1.2_idx.xsd"];

/// The folder with the schemas of `INDEXED` and the main schemas they include.
fn schemas() -> Result<PathBuf, String> {
    let dir = std::env::var_os("MZLAB_XSD_DIR")
        .map(PathBuf::from)
        .unwrap_or_else(|| std::env::temp_dir().join("mzlab-psi-xsd-47c499d"));
    std::fs::create_dir_all(&dir).map_err(|e| e.to_string())?;
    for n in INDEXED
        .into_iter()
        .chain(["mzML1.1.1.xsd", "mzML1.1.0.xsd"])
    {
        let f = dir.join(n);
        let missing = || std::fs::metadata(&f).map_or(true, |m| m.len() < 1000);
        if missing() {
            // Tests run in parallel: each fetch writes its own file and renames it, so no test reads a half-written schema.
            let tid = format!("{:?}", std::thread::current().id());
            let part = dir.join(format!(
                "{n}.{}.{}.part",
                std::process::id(),
                tid.trim_start_matches("ThreadId")
            ));
            // --retry: one 503 or 429 of GitHub is asked again (after 1, 2, 4, 8, 16 and 32 s), a 404 is not
            let ok = Command::new("curl")
                .args(["-fsS", "-m", "30", "--retry", "6", "-o"])
                .arg(&part)
                .arg(format!("{BASE}{n}"))
                .status()
                .map_err(|e| format!("curl: {e}"))?
                .success();
            if !ok {
                let _ = std::fs::remove_file(&part);
                // another test of this run may have fetched it meanwhile
                if missing() {
                    return Err(format!("cannot fetch {n}"));
                }
                continue;
            }
            std::fs::rename(&part, &f).map_err(|e| e.to_string())?;
        }
    }
    Ok(dir)
}

#[test]
fn the_indexed_file_validates_against_the_psi_schema() {
    let step = ProcStep {
        accession: "MS:1000035".into(),
        name: "peak picking".into(),
        software: "features.detect@1".into(),
        version: "1".into(),
        params: vec![("min_height".into(), "1000".into())],
    };
    // a header with no source file and no component, which must leave out both lists
    let bare = indexed_header(Header {
        run: "x".into(),
        ..Default::default()
    })
    .1;
    let full = [Vec::new(), vec![step]].map(|steps| indexed_sample(steps).1);
    for idx in std::iter::once(bare).chain(full) {
        validate(&idx);
    }
}

/// A product-ion spectrum with its plain precursor, and a precursor-ion one: the m/z Q3 stays on as the window of its `<productList>`, as ProteoWizard writes it.
#[test]
fn a_product_ion_spectrum_with_a_plain_precursor_validates() {
    let h = Header {
        run: "x".into(),
        ..Default::default()
    };
    let mut w = MzmlWriter::indicizzato(Vec::new(), &h, Options::default()).unwrap();
    w.open_spectra(3).unwrap();
    for (i, extra) in [
        SpectrumExtra::default(),
        SpectrumExtra {
            ce: Some(25.5),
            iso_half: Some(0.35),
            ..Default::default()
        },
        SpectrumExtra {
            product: Some(184.0),
            product_half: Some(0.35),
            // as the reader of a `.wiff` gives them: a userParam before a term (the schema wants the terms first)
            params: vec![
                ("analyst scan type".into(), "Prec".into()),
                ("cv:MS:1000341".into(), "precursor ion spectrum".into()),
            ],
            ..Default::default()
        },
    ]
    .iter()
    .enumerate()
    {
        let sp = Spectrum {
            index: i,
            id: format!("scan={}", i + 1),
            level: 2,
            rt: 0.5,
            polarity: 1,
            precursor: (i < 2).then_some(229.1),
            mz: vec![100.5, 200.25],
            intensity: vec![10.0, 20.0],
            ..Default::default()
        };
        w.spectrum_with(&sp, extra).unwrap();
    }
    w.close_spectra().unwrap();
    let out = w.finish().unwrap();
    let text = String::from_utf8_lossy(&out);
    let pis = &text[text.find("id=\"scan=3\"").unwrap()..];
    let pis = &pis[..pis.find("</spectrum>").unwrap()];
    assert!(
        pis.contains("<productList count=\"1\">")
            && pis.contains("value=\"184\"")
            && pis.contains("value=\"0.35\"")
            && !pis.contains("<precursorList")
            && pis.contains("MSn spectrum") != cfg!(feature = "cv-extra"),
        "{pis}"
    );
    validate(&out);
}

#[test]
fn an_srm_chromatogram_validates() {
    use crate::mzml::{ChromKind, Chromatogram};
    let h = Header {
        run: "x".into(),
        ..Default::default()
    };
    let mut w = MzmlWriter::indicizzato(Vec::new(), &h, Options::default()).unwrap();
    w.open_spectra(0).unwrap();
    w.close_spectra().unwrap();
    w.open_chromatograms(2).unwrap();
    for (i, id) in ["SRM SIC Q1=364.5 Q3=176 sample=1 period=1 experiment=1 transition=0", "SRM SIC Q1=364.5 Q3=159 sample=1 period=1 experiment=1 transition=1 ce=25 dwell=50 name=tpB"].iter().enumerate() {
        let c = Chromatogram {
            index: i,
            id: (*id).into(),
            kind: ChromKind::Srm,
            q1: Some(364.5),
            q3: Some(176.0 - 17.0 * i as f64),
            unit: "number of detector counts".into(),
            time: vec![0.5, 1.5],
            intensity: vec![30.0, 31.0],
        };
        w.chromatogram(&c).unwrap();
    }
    w.close_chromatograms().unwrap();
    validate(&w.finish().unwrap());
}

/// A negative SRM and a positive SIM chromatogram of the `.wiff` reader: the scan polarity term from the id, the SIM ion as its precursor's isolation
/// window target with its dwell and no activation term.
#[test]
fn polarity_and_a_sim_precursor_validate() {
    use crate::mzml::{ChromKind, Chromatogram};
    let h = Header {
        run: "x".into(),
        ..Default::default()
    };
    let mut w = MzmlWriter::indicizzato(Vec::new(), &h, Options::default()).unwrap();
    w.open_spectra(0).unwrap();
    w.close_spectra().unwrap();
    w.open_chromatograms(2).unwrap();
    let srm = "SRM SIC Q1=364.5 Q3=176 sample=1 period=1 experiment=1 transition=0 dwell=50 polarity=negative name=a b";
    let sim =
        "SIM SIC Q1=237.125 sample=1 period=1 experiment=2 transition=0 dwell=20 polarity=positive";
    for (i, (id, kind, q3)) in [
        (srm, ChromKind::Srm, Some(176.0)),
        (sim, ChromKind::Sic, None),
    ]
    .into_iter()
    .enumerate()
    {
        let c = Chromatogram {
            index: i,
            id: id.into(),
            kind,
            q1: Some(if q3.is_some() { 364.5 } else { 237.125 }),
            q3,
            unit: "number of detector counts".into(),
            time: vec![0.5, 1.5],
            intensity: vec![30.0, 0.0],
        };
        w.chromatogram(&c).unwrap();
    }
    w.close_chromatograms().unwrap();
    let out = w.finish().unwrap();
    let text = String::from_utf8_lossy(&out);
    let (a, b) = text.split_once("SIM SIC").unwrap();
    assert!(
        a.contains("name=\"negative scan\"") && !a.contains("positive scan"),
        "{a}"
    );
    assert!(
        b.contains("name=\"positive scan\"")
            && b.contains("<userParam name=\"MS_dwell_time\" value=\"0.02\"/>"),
        "{b}"
    );
    assert!(
        b.contains("name=\"isolation window target m/z\" value=\"237.125\"")
            && b.contains("<activation/>")
            && !b.contains("<product>"),
        "{b}"
    );
    validate(&out);
}

#[test]
fn the_tic_of_a_full_scan_validates() {
    use crate::mzml::{ChromKind, Chromatogram};
    let h = Header {
        run: "x".into(),
        ..Default::default()
    };
    let mut w = MzmlWriter::indicizzato(Vec::new(), &h, Options::default()).unwrap();
    w.open_spectra(0).unwrap();
    w.close_spectra().unwrap();
    w.open_chromatograms(1).unwrap();
    let tic = Chromatogram {
        index: 0,
        id: "TIC".into(),
        kind: ChromKind::Tic,
        q1: None,
        q3: None,
        unit: "number of detector counts".into(),
        time: vec![0.5, 1.5],
        intensity: vec![1.5e6, 3.0],
    };
    w.chromatogram(&tic).unwrap();
    w.close_chromatograms().unwrap();
    validate(&w.finish().unwrap());
}

/// `idx` against every schema of `INDEXED`. Without `xmllint`, `curl` or network the test fails, unless `MZLAB_XSD_OFFLINE=1` says the run is offline.
pub(super) fn validate(idx: &[u8]) {
    let offline = std::env::var("MZLAB_XSD_OFFLINE").is_ok_and(|v| v == "1");
    let dir = match schemas() {
        Ok(d) => d,
        Err(e) if offline => return eprintln!("skipped (MZLAB_XSD_OFFLINE=1): {e}"),
        Err(e) => panic!(
            "{e}: install curl and reach GitHub, or set MZLAB_XSD_OFFLINE=1 to skip on purpose"
        ),
    };
    let file = dir.join(format!(
        "sample-{}-{:?}.mzML",
        std::process::id(),
        std::thread::current().id()
    ));
    std::fs::write(&file, idx).unwrap();
    for xsd in INDEXED {
        let out = Command::new("xmllint")
            .args(["--noout", "--huge", "--schema"])
            .arg(dir.join(xsd))
            .arg(&file)
            .output();
        match out {
            Err(e) if offline => eprintln!("skipped (MZLAB_XSD_OFFLINE=1): xmllint: {e}"),
            Err(e) => {
                std::fs::remove_file(&file).ok();
                panic!("xmllint: {e}: install libxml2-utils, or set MZLAB_XSD_OFFLINE=1 to skip on purpose")
            }
            Ok(o) => assert!(
                o.status.success(),
                "{xsd}: {}",
                String::from_utf8_lossy(&o.stderr)
            ),
        }
    }
    std::fs::remove_file(&file).ok();
}

/// The run and sample ids are `xs:ID` in the schema: a file name with a space or a leading digit, or a sample with no name, still gives a valid file.
#[test]
fn a_run_named_like_a_file_validates() {
    for run in ["2024-05-01 sample 1", "", "a:b", "età×2"] {
        let h = Header {
            run: run.into(),
            sample: Some((format!("{run} 1"), run.into())),
            ..Default::default()
        };
        validate(&indexed_header(h).1);
    }
}

/// An SRM transition kept by a spectrum: its Q3 window is written as a `<productList>` after the `<precursorList>` and the file validates.
#[test]
fn a_spectrum_keeps_its_product_window_and_validates() {
    let h = Header {
        run: "x".into(),
        ..Default::default()
    };
    let mut w = MzmlWriter::indicizzato(Vec::new(), &h, Options::default()).unwrap();
    w.open_spectra(1).unwrap();
    let sp = Spectrum {
        id: "scan=1".into(),
        level: 2,
        rt: 0.5,
        polarity: 1,
        precursor: Some(301.25),
        mz: vec![100.5],
        intensity: vec![10.0],
        ..Default::default()
    };
    let extra = SpectrumExtra {
        product: Some(123.5),
        ..Default::default()
    };
    w.spectrum_with(&sp, &extra).unwrap();
    w.close_spectra().unwrap();
    let out = w.finish().unwrap();
    let text = String::from_utf8_lossy(&out);
    let a = text
        .find("</precursorList><productList count=\"1\">")
        .expect("productList after precursorList");
    assert!(text[a..].contains("value=\"123.5\""));
    validate(&out);
}
