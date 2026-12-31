//! The centroid copy says of every scan what the source says: the row of the scan table of each is the same but for the profile flag. Invented values.

use super::mzml_to_centroids;
use super::tests::{scan, Rng};
use super::tests_index::index_of;
use crate::json::{self, Value};
use crate::mzml::Spectrum;
use crate::mzmlwrite::{CvPar, Header, MzmlWriter, Precursore, SpectrumExtra};

const HCD: (&str, &str) = ("MS:1000422", "beam-type collision-induced dissociation");
const CID: (&str, &str) = ("MS:1000133", "collision-induced dissociation");
const ETD: (&str, &str) = ("MS:1000598", "electron transfer dissociation");

fn precursor(mz: f64, half: f64, how: &[(&str, &str)], energy: f64) -> Precursore {
    Precursore {
        selected_mz: Some(mz),
        iso_target: Some(mz),
        iso_lower: Some(half),
        iso_upper: Some(half),
        activation: how
            .iter()
            .map(|(a, n)| ((*a).into(), (*n).into()))
            .collect(),
        energy: Some(("MS:1000045".into(), energy)),
        spectrum_ref: Some("scan=1".into()),
        ..Default::default()
    }
}

/// A cycle of a hybrid instrument: survey, DDA, DIA window, MS3, two precursors at once, one scan of the trap.
fn scans() -> Vec<(u8, SpectrumExtra)> {
    let of = |precursors: Vec<Precursore>, ic: u8| SpectrumExtra {
        precursors,
        ic,
        window: Some((100.0, 900.0)),
        tic: Some(12_345.0),
        base_peak: Some((300.0, 2_250.0)),
        observed: true,
        scan_params: vec![
            CvPar::new("MS:1000800", "mass resolving power", 17_500),
            CvPar::new("MS:1000927", "ion injection time", 12.5)
                .with_unit("UO:0000028", "millisecond"),
            CvPar::new("MS:1001581", "FAIMS compensation voltage", -45)
                .with_unit("UO:0000218", "volt"),
        ],
        params: vec![("note".into(), "a < b & \"c\"".into())],
        ..Default::default()
    };
    let dda = Precursore {
        charge: Some(2),
        intensity: Some(5_000.0),
        ..precursor(500.25, 1.0, &[HCD], 25.0)
    };
    let step = |mz, level, how| Precursore {
        ms_level: Some(level),
        ..precursor(mz, 1.5, &[how], 35.0)
    };
    vec![
        (1, of(vec![], 1)),
        (2, of(vec![dda], 1)),
        (2, of(vec![precursor(612.5, 12.5, &[HCD], 30.0)], 1)),
        (3, of(vec![step(410.0, 2, CID), step(500.25, 1, CID)], 2)),
        (
            2,
            of(
                vec![
                    precursor(450.0, 0.8, &[HCD], 27.0),
                    precursor(480.0, 0.8, &[HCD], 27.0),
                ],
                1,
            ),
        ),
        (2, of(vec![precursor(700.0, 1.0, &[ETD, HCD], 20.0)], 2)),
    ]
}

fn source() -> Vec<u8> {
    let part = |kind: &str, acc: &str, name: &str| (kind.into(), acc.into(), name.into());
    let analyzer = |acc, name| {
        vec![
            part("source", "MS:1000073", "electrospray ionization"),
            part("analyzer", acc, name),
            part("detector", "MS:1000624", "inductive detector"),
        ]
    };
    let h = Header {
        run: "made up".into(),
        sources: vec!["made_up.raw".into()],
        source_sha1: vec!["0123456789abcdef0123456789abcdef01234567".into()],
        source_cv: vec![("MS:1000768".into(), "Thermo nativeID format".into())],
        instrument: Some(("MS:1001742".into(), "LTQ Orbitrap Velos".into())),
        serial: Some("SN 1".into()),
        configs: vec![
            analyzer("MS:1000484", "orbitrap"),
            analyzer("MS:1000083", "radial ejection linear ion trap"),
        ],
        acquired: Some("2026-01-02T03:04:05Z".into()),
        extra_software: vec![("MS:1000532".into(), "Xcalibur".into(), "2.2".into())],
        run_params: vec![("run note".into(), "kept".into())],
        software: ("mzLab".into(), "0".into()),
        ..Default::default()
    };
    let (mut rng, all) = (Rng(5), scans());
    let mut w = MzmlWriter::new(Vec::new(), &h).unwrap();
    w.open_spectra(4 * all.len()).unwrap();
    for (t, (level, extra)) in all.iter().cycle().take(4 * all.len()).enumerate() {
        let peaks = [(300.0, 900.0, 0.7), (304.0, 700.0, 0.7)];
        let (mz, y) = scan(&mut rng, 297.0, 200, &peaks, 0.3, 2.5);
        let s = Spectrum {
            index: t,
            id: format!("scan={}", t + 1),
            level: *level,
            rt: t as f64 * 0.01,
            polarity: 1,
            profile: true,
            filter: format!("FTMS + p NSI Full ms{level}"),
            precursor: extra.precursors.first().and_then(|p| p.selected_mz),
            intensity: y.iter().map(|&v| v as f32).collect(),
            mz,
            wide: None,
        };
        w.spectrum_with(&s, extra).unwrap();
    }
    w.close_spectra().unwrap();
    w.finish().unwrap()
}

fn centroid_copy(src: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    assert!(mzml_to_centroids(|| Ok(src), &mut out, "made_up.mzML", &mut |_, _| {}).unwrap());
    out
}

/// The rows of the scan table without the offsets (0, 1) and the profile flag (9), and what the index says of the run.
fn rows(mzml: &[u8]) -> Vec<Vec<Value>> {
    let mut ix = index_of(mzml);
    let mut out = Vec::new();
    json::each_element(&ix.rows_bytes().unwrap(), |row| {
        let Value::Arr(cols) = row else {
            panic!("a row")
        };
        let mut cols = cols.clone();
        for i in [0, 1, 9] {
            cols[i] = Value::Null;
        }
        out.push(cols);
        Ok(())
    })
    .unwrap();
    out
}

#[test]
fn the_rows_of_the_copy_are_those_of_the_source() {
    let src = source();
    let copy = centroid_copy(&src);
    let (a, b) = (rows(&src), rows(&copy));
    assert_eq!((a.len(), b.len()), (24, 24));
    for (x, y) in a.iter().zip(&b) {
        assert_eq!(x, y);
    }
    // the rows do say what the test is about
    let dda = &b[1];
    assert_eq!(dda[7], Value::Num(25.0));
    assert_eq!(dda[12], Value::Str("HCD".into()));
    assert_eq!(dda[18], Value::Num(2.0));
}

#[test]
fn the_copy_keeps_the_header_and_is_valid() {
    let src = source();
    let copy = centroid_copy(&src);
    let t = String::from_utf8(copy.clone()).unwrap();
    for want in [
        "made_up.raw",
        "MS:1000768",
        "0123456789abcdef0123456789abcdef01234567",
        "LTQ Orbitrap Velos",
        "SN 1",
        "startTimeStamp=\"2026-01-02T03:04:05Z\"",
        "name=\"Xcalibur\"",
        "name=\"run note\" value=\"kept\"",
        "instrumentConfigurationRef=\"IC2\"",
        "radial ejection linear ion trap",
        "a &lt; b &amp; &quot;c&quot;",
        "mzlab-centroids",
    ] {
        assert!(t.contains(want), "{want}");
    }
    assert!(!t.contains("MS:1000128"), "no profile term is left");
    let r = crate::mzml_validate::validate(&copy[..]).unwrap();
    assert!(r.is_valid(), "{:?}", r.problems);
}

/// The layout of msconvert: the instrument in a param group, another unit, the energy of a second step; and a file of an unknown layout still copies.
#[test]
fn param_groups_and_other_units_are_read_as_the_file_says() {
    let t = String::from_utf8(source()).unwrap();
    let group = "<referenceableParamGroupList count=\"1\"><referenceableParamGroup id=\"common\">\
        <cvParam cvRef=\"MS\" accession=\"MS:1001910\" name=\"LTQ Orbitrap Elite\" value=\"\"/></referenceableParamGroup></referenceableParamGroupList><softwareList";
    let own =
        "<cvParam cvRef=\"MS\" accession=\"MS:1001742\" name=\"LTQ Orbitrap Velos\" value=\"\"/>";
    assert!(t.contains(own));
    let t = t
        .replacen("<softwareList", group, 1)
        .replace(own, "<referenceableParamGroupRef ref=\"common\"/>")
        .replace(
            "value=\"12.5\" unitCvRef=\"UO\" unitAccession=\"UO:0000028\" unitName=\"millisecond\"",
            "value=\"0.0125\" unitCvRef=\"UO\" unitAccession=\"UO:0000010\" unitName=\"second\"",
        );
    let copy = String::from_utf8(centroid_copy(t.as_bytes())).unwrap();
    assert!(copy.contains("name=\"LTQ Orbitrap Elite\""));
    // a time in seconds is not written as milliseconds
    assert!(!copy.contains("name=\"ion injection time\""));
    assert!(copy.contains("name=\"MS:1000927 ion injection time\" value=\"0.0125\""));
}
