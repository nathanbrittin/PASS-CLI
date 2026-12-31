//! The closing tag at the end of an mzML tells a whole file from one cut short (whose TIC is rebuilt from the index).
use super::*;

#[test]
fn a_file_is_whole_when_its_root_closes() {
    let check = |s: &str| {
        let mut b = s.as_bytes().to_vec();
        let n = b.len() as u64;
        !cut_mzml(&mut b, n).unwrap()
    };
    assert!(check("<indexedmzML><mzML></mzML></indexedmzML>"));
    assert!(check(&format!("<mzML>{}</mzML>", " ".repeat(200))));
    // a hand-written example of the PSI ends with a comment
    assert!(check("<mzML></mzML>\n<!-- changes: 1 > 0 -->\n"));
    assert!(!check("<indexedmzML><mzML><run>"));
    assert!(!check("<indexedmzML><mzML></mzML><indexList>"));
    assert!(!check("<mzML></mzM"));
}

/// msconvert states the energy of most makers in the terms alone: the channels and the mzML written from this reader take it from the id.
#[test]
fn a_transition_keeps_the_energy_its_terms_state() {
    let array = |term: &str| {
        format!("<binaryDataArray encodedLength=\"12\"><cvParam accession=\"MS:1000523\"/><cvParam accession=\"MS:1000576\"/><cvParam accession=\"{term}\"/><binary>AAAAAAAA8D8=</binary></binaryDataArray>")
    };
    let text = format!(
        "<mzML><run id=\"r\"><chromatogramList count=\"1\"><chromatogram index=\"0\" id=\"SRM SIC 300.1,150.2\" defaultArrayLength=\"1\"><cvParam accession=\"MS:1001473\"/><precursor><activation><cvParam accession=\"MS:1000045\" name=\"collision energy\" value=\"25\"/></activation></precursor><binaryDataArrayList count=\"2\">{}{}</binaryDataArrayList></chromatogram></chromatogramList></run></mzML>",
        array("MS:1000595"),
        array("MS:1000515")
    );
    let n = text.len() as u64;
    let data = Box::new(text.into_bytes());
    let mut r = open_data("r.mzML".into(), data, n, &Limits::default(), None).unwrap();
    let id = r.chromatograms(0).unwrap()[0].id.clone();
    assert_eq!(mzlab_core::mzmlhead::srm_id(&id).2, Some(25.0));
    let t = r.chromatogram(0, &id).unwrap();
    assert_eq!(
        (t.q1, t.q3, t.intensity),
        (Some(300.1), Some(150.2), vec![1.0])
    );
}
