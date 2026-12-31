//! Files as other programs write them: ProteoWizard hashes the prefix without the `>` of `<fileChecksum>`, points
//! `indexListOffset` at the start of the line before `<indexList`, and gives the intensity array of a chromatogram
//! that is not of ions its own unit. None of the three makes a file invalid; a wrong checksum or offset still does.
use super::elements::{cv_param, required_terms, Attrs};
use super::tests::{errors, report, show_all, written};
use crate::mzml::{ChromKind, Chromatogram};
use crate::mzmlwrite::{Header, MzmlWriter, Options};
use quick_xml::events::BytesStart;
use sha1::{Digest as _, Sha1};
use std::collections::HashSet;

fn indexed() -> Vec<u8> {
    written(true, Options::default(), true)
}

fn at(b: &[u8], tag: &str) -> usize {
    b.windows(tag.len())
        .position(|w| w == tag.as_bytes())
        .unwrap_or_else(|| panic!("{tag} is not in the file"))
}

/// The hash of the prefix that ends just before `>`, as ProteoWizard writes it.
fn hash_without_the_bracket(mut b: Vec<u8>) -> Vec<u8> {
    let end = at(&b, "<fileChecksum>") + "<fileChecksum".len();
    let hex: String = Sha1::digest(&b[..end])
        .iter()
        .map(|x| format!("{x:02x}"))
        .collect();
    let value = end + 1;
    b[value..value + 40].copy_from_slice(hex.as_bytes());
    b
}

/// The same with the whole tag, which is what the standard says.
fn hash_with_the_bracket(mut b: Vec<u8>) -> Vec<u8> {
    let value = at(&b, "<fileChecksum>") + "<fileChecksum>".len();
    let hex: String = Sha1::digest(&b[..value])
        .iter()
        .map(|x| format!("{x:02x}"))
        .collect();
    b[value..value + 40].copy_from_slice(hex.as_bytes());
    b
}

/// Puts a line break and two spaces before `<indexList` and leaves `indexListOffset` where it was, so that it
/// now points at the first of those bytes. `shift` moves the written offset away from that line.
fn offset_on_the_line_before(shift: i64) -> Vec<u8> {
    let b = indexed();
    let list = at(&b, "<indexList");
    let mut out = b[..list].to_vec();
    out.extend_from_slice(b"\n  ");
    out.extend_from_slice(&b[list..]);
    let value = at(&out, "<indexListOffset>") + "<indexListOffset>".len();
    let end = value + out[value..].iter().position(|c| *c == b'<').unwrap();
    let wanted = format!("{}", (list as i64 + shift).max(0));
    assert_eq!(wanted.len(), end - value, "the offset keeps its length");
    out[value..end].copy_from_slice(wanted.as_bytes());
    hash_with_the_bracket(out)
}

#[test]
fn a_checksum_over_the_prefix_without_the_bracket_is_accepted() {
    let r = report(&hash_without_the_bracket(indexed()));
    assert_eq!(errors(&r), Vec::<&str>::new(), "{}", show_all(&r));
}

#[test]
fn a_checksum_over_the_whole_tag_is_accepted_too() {
    let r = report(&hash_with_the_bracket(indexed()));
    assert_eq!(errors(&r), Vec::<&str>::new(), "{}", show_all(&r));
}

#[test]
fn a_checksum_of_neither_prefix_is_still_an_error() {
    let mut b = hash_without_the_bracket(indexed());
    let value = at(&b, "<fileChecksum>") + "<fileChecksum>".len();
    b[value] = if b[value] == b'0' { b'1' } else { b'0' };
    assert_eq!(errors(&report(&b)), ["index.checksum"]);
}

#[test]
fn an_offset_at_the_start_of_the_line_is_accepted() {
    let r = report(&offset_on_the_line_before(0));
    assert_eq!(errors(&r), Vec::<&str>::new(), "{}", show_all(&r));
}

#[test]
fn an_offset_further_back_is_still_an_error() {
    let r = report(&offset_on_the_line_before(-20));
    assert_eq!(errors(&r), ["index.listOffset"], "{}", show_all(&r));
}

/// `cv_param` on one intensity array with a unit the term does not take.
fn unit_on_an_intensity_array(path: &str) -> Vec<(&'static str, bool)> {
    let tag = BytesStart::from_content(
        r#"cvParam cvRef="MS" accession="MS:1000515" name="intensity array" unitCvRef="UO" unitAccession="UO:0000110" unitName="pascal""#,
        "cvParam".len(),
    );
    let cvs: HashSet<String> = ["MS", "UO"].iter().map(|s| (*s).to_string()).collect();
    let mut out = Vec::new();
    cv_param(&Attrs::of(&tag), &cvs, path, &mut out);
    out.iter()
        .map(|p| (p.code, p.severity == super::Severity::Error))
        .collect()
}

#[test]
fn a_unit_on_the_intensity_array_of_a_chromatogram_is_only_a_warning() {
    assert_eq!(
        unit_on_an_intensity_array(
            "/mzML/run/chromatogramList/chromatogram[1]/binaryDataArrayList/binaryDataArray"
        ),
        [("unit.notAllowed", false)]
    );
}

#[test]
fn the_same_unit_on_a_spectrum_is_an_error() {
    assert_eq!(
        unit_on_an_intensity_array(
            "/mzML/run/spectrumList/spectrum[1]/binaryDataArrayList/binaryDataArray"
        ),
        [("unit.notAllowed", true)]
    );
}

#[test]
fn a_former_name_of_a_term_is_only_a_warning() {
    let tag = BytesStart::from_content(
        r#"cvParam cvRef="MS" accession="MS:1000016" name="scan time""#,
        "cvParam".len(),
    );
    let cvs: HashSet<String> = ["MS"].iter().map(|s| (*s).to_string()).collect();
    let mut out = Vec::new();
    cv_param(&Attrs::of(&tag), &cvs, "/x", &mut out);
    assert_eq!(
        out.iter()
            .map(|p| (p.code, p.severity == super::Severity::Error))
            .collect::<Vec<_>>(),
        [("name", false)]
    );
}

#[test]
fn every_former_name_belongs_to_a_term_that_has_another_name_today() {
    let mut rows = 0;
    for (accession, former) in super::names::former() {
        let (name, _) = super::cv::get().term(accession).unwrap();
        assert_ne!(name, former, "{accession}");
        rows += 1;
    }
    assert!(rows > 20, "{rows}");
}

#[test]
fn an_optical_spectrum_needs_neither_profile_nor_centroid() {
    let terms = ["MS:1000804".to_string()];
    let mut out = Vec::new();
    required_terms("spectrum", &terms, "/x", &mut out);
    assert!(
        out.iter().all(|p| !p.message.contains("centroid")),
        "{out:?}"
    );
}

/// Two SRM traces with one name, as some vendor files have them: the writer keeps both and tells them apart.
#[test]
fn chromatograms_with_the_same_name_are_written_with_different_ids() {
    let mut w =
        MzmlWriter::indicizzato(Vec::new(), &Header::default(), Options::default()).unwrap();
    let c = Chromatogram {
        index: 0,
        id: "SRM SIC 445.1,150.2".into(),
        kind: ChromKind::Srm,
        q1: Some(445.1),
        q3: Some(150.2),
        unit: "number of detector counts".into(),
        time: vec![0.5, 1.5],
        intensity: vec![30.0, 31.0],
    };
    w.open_chromatograms(3).unwrap();
    for _ in 0..3 {
        w.chromatogram(&c).unwrap();
    }
    w.close_chromatograms().unwrap();
    let text = String::from_utf8(w.finish().unwrap()).unwrap();
    for id in ["150.2\"", "150.2 (2)\"", "150.2 (3)\""] {
        assert!(text.contains(id), "{id}");
    }
    let r = report(text.as_bytes());
    assert!(
        !errors(&r)
            .iter()
            .any(|c| *c == "duplicateId" || c.starts_with("index")),
        "{}",
        show_all(&r)
    );
}
