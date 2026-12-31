//! Invented transitions: an mzML with its MRM run as spectra gives them, one that has the chromatograms too stays with the engine.
use super::super::{open_data, recognize};
use crate::srm::SrmFromScans;
use mzlab_core::readers::{Fiducia, FileSet, Limits, Member, Reader};

/// Three cycles of two transitions, one point each, as msconvert writes the scans of a maker without filters.
fn run(after: &str) -> String {
    let array = |term: &str, v: f64| {
        let v = base64::Engine::encode(&base64::engine::general_purpose::STANDARD, v.to_le_bytes());
        format!("<binaryDataArray encodedLength=\"12\"><cvParam accession=\"MS:1000523\"/><cvParam accession=\"MS:1000576\"/><cvParam accession=\"{term}\"/><binary>{v}</binary></binaryDataArray>")
    };
    let mut s = String::new();
    for k in 0..6 {
        let (q1, q3) = [(300.1, 150.2), (410.3, 90.4)][k % 2];
        s += &format!("<spectrum index=\"{k}\" id=\"scan={}\" defaultArrayLength=\"1\"><cvParam accession=\"MS:1000511\" name=\"ms level\" value=\"2\"/><cvParam accession=\"MS:1000583\" name=\"SRM spectrum\"/><cvParam accession=\"MS:1000127\"/><scanList count=\"1\"><scan><cvParam accession=\"MS:1000016\" value=\"{}\" unitAccession=\"UO:0000010\"/></scan></scanList><precursorList count=\"1\"><precursor><selectedIonList count=\"1\"><selectedIon><cvParam accession=\"MS:1000744\" value=\"{q1}\"/></selectedIon></selectedIonList></precursor></precursorList><binaryDataArrayList count=\"2\">{}{}</binaryDataArrayList></spectrum>", k + 1, k + 1, array("MS:1000514", q3), array("MS:1000515", 10.0 + k as f64));
    }
    format!("<mzML><fileDescription><fileContent><cvParam cvRef=\"MS\" accession=\"MS:1001473\"/></fileContent></fileDescription><run id=\"r\"><spectrumList count=\"6\">{s}</spectrumList>{after}</run></mzML>")
}

fn takes(text: String) -> Fiducia {
    recognize(&mut FileSet {
        members: vec![Member {
            name: "a.mzML".into(),
            dim: text.len() as u64,
            sha1: None,
            data: Box::new(text.into_bytes()),
        }],
    })
}

#[test]
fn transitions_stored_as_spectra_become_traces() {
    let text = run("");
    let n = text.len() as u64;
    let r = open_data(
        "a.mzML".into(),
        Box::new(text.into_bytes()),
        n,
        &Limits::default(),
        None,
    );
    let mut r = SrmFromScans::new(r.unwrap());
    let ids = r.chromatograms(0).unwrap();
    let srm: Vec<_> = ids.iter().filter(|c| c.id.starts_with("SRM")).collect();
    assert_eq!(srm.len(), 2);
    let t = r.chromatogram(0, &srm[0].id.clone()).unwrap();
    assert_eq!((t.q1, t.q3), (Some(300.1), Some(150.2)));
    assert_eq!(t.intensity, vec![10.0, 12.0, 14.0]);
}

#[test]
fn only_a_file_without_srm_chromatograms_is_taken() {
    assert_eq!(takes(run("")), Fiducia::Si);
    let both = "<chromatogramList count=\"1\"><chromatogram index=\"0\" id=\"SRM SIC Q1=300.1 Q3=150.2\"/></chromatogramList>";
    assert_eq!(takes(run(both)), Fiducia::No);
    assert_eq!(
        takes(run("").replace("MS:1000583", "MS:1000580")),
        Fiducia::No
    );
    // a draft before mzML 1.0
    let draft = run("").replace("<scanList ", "<spectrumDescription/><scanList ");
    assert_eq!(takes(draft), Fiducia::No);
}

#[test]
fn a_scan_with_damaged_arrays_is_left_out_of_its_trace() {
    // the arrays of the first scan are no base64
    let text = run("").replacen("<binary>", "<binary>##", 2);
    let r = open_data(
        "a.mzML".into(),
        Box::new(text.clone().into_bytes()),
        text.len() as u64,
        &Limits::default(),
        None,
    );
    let mut r = SrmFromScans::new(r.unwrap());
    let ids = r.chromatograms(0).unwrap();
    let id = ids.iter().find(|c| c.id.contains("Q1=300.1")).unwrap();
    let t = r.chromatogram(0, &id.id).unwrap();
    assert_eq!(t.intensity, vec![12.0, 14.0]);
}

/// The site opens a file with `open_bare`, the app and the CLI with `open`: the transitions are the same.
#[test]
fn the_site_gives_the_same_traces() {
    let set = || FileSet {
        members: vec![Member {
            name: "a.mzML".into(),
            dim: run("").len() as u64,
            sha1: None,
            data: Box::new(run("").into_bytes()),
        }],
    };
    let ids = |r: mzlab_core::error::Result<Box<dyn Reader>>| -> Vec<String> {
        let traces = r.unwrap().chromatograms(0).unwrap();
        traces.into_iter().map(|c| c.id).collect()
    };
    let l = Limits::default();
    let site = ids(crate::open_bare(set(), &l));
    assert_eq!(site.iter().filter(|i| i.starts_with("SRM")).count(), 2);
    assert_eq!(site, ids(crate::open(set(), &l)));
}
