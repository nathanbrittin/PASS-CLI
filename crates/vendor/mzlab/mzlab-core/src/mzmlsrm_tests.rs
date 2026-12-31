//! The terms of a chromatogram kept by the writer, by the centroid copy and by the text a readers module of the site gives (CONV-SRM-CE-KEPT).
use super::*;
use crate::mzml::{ChromKind, Chromatogram};
use crate::mzmlhead::Mzml;
use crate::mzmlwrite::{Header, MzmlWriter, Options};

const ID: &str = "SRM SIC Q1=300 Q3=200";

fn terms() -> ChromTerms {
    ChromTerms {
        polarity: -1,
        ce: Some(25.0),
        dwell: Some(0.02),
        q1: [Some(0.35), Some(0.3)],
        q3: [Some(0.5), None],
    }
}

fn trace(id: &str) -> Chromatogram {
    Chromatogram {
        index: 0,
        id: id.into(),
        kind: ChromKind::Srm,
        q1: Some(300.0),
        q3: Some(200.0),
        unit: String::new(),
        time: vec![0.1, 0.2],
        intensity: vec![5.0, 6.0],
    }
}

fn written(id: &str, t: Option<&ChromTerms>) -> Vec<u8> {
    let mut w = MzmlWriter::new(Vec::new(), &Header::default()).unwrap();
    w.open_chromatograms(1).unwrap();
    match t {
        Some(t) => w.chromatogram_with(&trace(id), t).unwrap(),
        None => w.chromatogram(&trace(id)).unwrap(),
    }
    w.close_chromatograms().unwrap();
    w.finish().unwrap()
}

/// The terms of every chromatogram, found from the list of the file and from the list its index keeps, which must agree.
fn all(doc: Vec<u8>) -> Vec<ChromTerms> {
    let n = doc.len() as u64;
    let mut m = Mzml::new(doc, n);
    let list = m.chromatograms(0).unwrap();
    let run = format!("{{\"n\":0{}}}", crate::chromlist::run_part(Some(&list)));
    let kept = crate::chromlist::of_run(&crate::json::parse(run.as_bytes()).unwrap()).unwrap();
    let mut says = |l: &[crate::mzmlhead::Chrom]| -> Vec<ChromTerms> {
        l.iter()
            .map(|c| m.chromatogram_says(c).unwrap().1)
            .collect()
    };
    let found = says(&list);
    assert_eq!(says(&kept), found);
    found
}

fn read(doc: Vec<u8>) -> ChromTerms {
    all(doc)[0]
}

#[test]
fn the_terms_given_are_the_terms_read_back() {
    assert_eq!(read(written(ID, Some(&terms()))), terms());
}

#[test]
fn no_terms_write_what_the_id_spells_and_nothing_else() {
    let spelled = "SRM SIC Q1=300 Q3=200 ce=30 dwell=10 polarity=positive";
    for id in [ID, spelled] {
        assert_eq!(written(id, None), written(id, Some(&ChromTerms::default())));
    }
    assert_eq!(read(written(ID, None)), ChromTerms::default());
    let t = read(written(spelled, None));
    assert_eq!((t.polarity, t.ce, t.dwell), (1, Some(30.0), Some(0.01)));
    // the terms of the file win over its id
    assert_eq!(read(written(spelled, Some(&terms()))), terms());
}

#[test]
fn the_json_of_the_module_gives_the_same_terms() {
    for t in [terms(), ChromTerms::default()] {
        let mut o = Out::default();
        t.json(&mut o);
        let v = crate::json::parse(o.0.as_bytes()).unwrap();
        assert_eq!(ChromTerms::from_json(Some(&v)), t);
    }
    assert!(ChromTerms::from_json(None).is_empty());
}

#[test]
fn the_centroid_copy_keeps_them() {
    let mut w =
        MzmlWriter::indicizzato(Vec::new(), &Header::default(), Options::default()).unwrap();
    w.open_spectra(1).unwrap();
    let mz: Vec<f64> = (0..200).map(|i| 100.0 + f64::from(i) * 0.01).collect();
    let y: Vec<f32> = mz
        .iter()
        .map(|m| (-((m - 101.0) / 0.03).powi(2)).exp() as f32 * 1e4)
        .collect();
    w.spectrum(&crate::mzml::Spectrum {
        id: "scan=1".into(),
        level: 1,
        profile: true,
        mz,
        intensity: y,
        ..Default::default()
    })
    .unwrap();
    w.close_spectra().unwrap();
    w.open_chromatograms(2).unwrap();
    w.chromatogram_with(&trace(ID), &terms()).unwrap();
    w.chromatogram(&trace("SRM SIC Q1=300 Q3=200 b")).unwrap();
    w.close_chromatograms().unwrap();
    let doc = w.finish().unwrap();
    let mut out = Vec::new();
    let open = || Ok(std::io::Cursor::new(doc.clone()));
    assert!(crate::centroids::mzml_to_centroids(open, &mut out, "a.mzML", &mut |_, _| ()).unwrap());
    assert_eq!(all(out), [terms(), ChromTerms::default()]);
}
