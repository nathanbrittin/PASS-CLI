//! The centroids of an index in memory against the route of the Flow (`spectra.centroid`, then the index of the centroid mzML): the same peaks.

use super::tests::profile_file;
use super::{centroid_index, mzml_to_centroids, Over};
use crate::idxread::{Index, ReadAt};
use crate::mzidx;
use crate::upload;

pub(super) fn index_of(mzml: &[u8]) -> Index<Vec<u8>> {
    let p = upload::prepare(&mut mzml.to_vec(), mzml.len() as u64, "demo.mzML").unwrap();
    let (bytes, _) = mzidx::build_mzml_to_vec(&p.table, mzml, mzidx::DEFAULT_BUDGET).unwrap();
    let n = bytes.len() as u64;
    Index::open(bytes, n).unwrap()
}

fn peaks<R: ReadAt>(ix: &mut Index<R>) -> Vec<(usize, f64, f64)> {
    let si = ix.section_of(1, Some(1)).unwrap();
    let n = ix.sections[si].n_peaks;
    let mut out = Vec::new();
    ix.each_peak(si, 0, n, |p, mz, y| out.push((p, mz, y)))
        .unwrap();
    out
}

#[test]
fn the_centroids_of_an_index_are_those_of_the_centroid_mzml() {
    let src = profile_file(40, true);
    let mut ix = index_of(&src);
    assert!(ix.scans.iter().all(|s| s.profile));
    let made = centroid_index(&mut ix, Over::default()).unwrap().unwrap();
    let mut mine = made.index;
    assert!(mine.scans.iter().all(|s| !s.profile));
    let mut out = Vec::new();
    assert!(
        mzml_to_centroids(|| Ok(src.as_slice()), &mut out, "demo.mzML", &mut |_, _| {}).unwrap()
    );
    let mut theirs = index_of(&out);
    let (a, b) = (peaks(&mut mine), peaks(&mut theirs));
    assert!(a.len() >= 40 * 3, "{}", a.len());
    assert_eq!(a.len(), b.len());
    for (x, y) in a.iter().zip(&b) {
        assert!(
            x.0 == y.0 && (x.1 - y.1).abs() < 1e-9 && (x.2 - y.2).abs() < 1e-6,
            "{x:?} {y:?}"
        );
    }
}

/// A file that says no polarity, or not that of every scan: its unsigned scans are in the sections of both, and each scan keeps its centroids.
#[test]
fn a_scan_with_no_polarity_has_its_centroids_too() {
    let term = r#"<cvParam cvRef="MS" accession="MS:1000130" name="positive scan" value=""/>"#;
    let src = String::from_utf8(profile_file(40, true)).unwrap();
    assert_eq!(src.matches(term).count(), 40);
    let signed = peaks_of(src.as_bytes());
    assert!(signed.len() >= 40 * 3);
    assert_eq!(peaks_of(src.replace(term, "").as_bytes()), signed);
    assert_eq!(peaks_of(src.replacen(term, "", 7).as_bytes()), signed);
}

fn peaks_of(mzml: &[u8]) -> Vec<(usize, f64, f64)> {
    let mut ix = index_of(mzml);
    let made = centroid_index(&mut ix, Over::default()).unwrap().unwrap();
    peaks(&mut { made.index })
}

/// The note says where the width comes from: measured (an estimate, with its proof) or given by the plan (not an estimate).
#[test]
fn the_note_tells_a_measured_width_from_a_given_one() {
    let src = profile_file(40, true);
    let note = |over: Over| {
        let e = super::mzml_to_centroids_with(
            || Ok(src.as_slice()),
            &mut Vec::new(),
            "demo.mzML",
            over,
            &mut |_, _| {},
        );
        let e = e.unwrap().unwrap();
        super::Note::of(&e, over.fwhm.is_some())
    };
    let (measured, given) = (
        note(Over::default()),
        note(Over {
            fwhm: Some(0.5),
            ..Over::default()
        }),
    );
    assert_eq!(
        (measured.estimates.len(), given.estimates.len()),
        (1, 0),
        "{measured:?} {given:?}"
    );
    assert!(measured.json().contains("\"fwhm_basis\":\"measured\""));
    assert!(given.json().contains("\"fwhm_basis\":\"given\""));
}

#[test]
fn an_index_of_centroids_is_left_alone() {
    let src = profile_file(10, false);
    let mut ix = index_of(&src);
    assert!(centroid_index(&mut ix, Over::default()).unwrap().is_none());
}

/// The centroid copy is written like every other converted file: `indexedmzML` with the byte offset of each spectrum and chromatogram and the SHA-1 of the file.
#[test]
fn the_centroid_copy_is_an_indexed_mzml_with_its_checksum() {
    use sha1::{Digest as _, Sha1};
    let src = profile_file(40, true);
    let mut out = Vec::new();
    assert!(
        mzml_to_centroids(|| Ok(src.as_slice()), &mut out, "demo.mzML", &mut |_, _| {}).unwrap()
    );
    let t = String::from_utf8(out.clone()).unwrap();
    assert!(t.contains("<indexedmzML ") && t.trim_end().ends_with("</indexedmzML>"));
    // the first spectrum and the chromatogram are where the index says
    for (kind, tag) in [
        ("spectrum", "<spectrum index=\"0\""),
        ("chromatogram", "<chromatogram index=\"0\""),
    ] {
        let list = &t[t.find(&format!("<index name=\"{kind}\">")).unwrap()..];
        let off: usize = list
            .split("\">")
            .nth(2)
            .unwrap()
            .split('<')
            .next()
            .unwrap()
            .parse()
            .unwrap();
        assert!(out[off..].starts_with(tag.as_bytes()), "{kind}");
    }
    let tag = t.find("<fileChecksum>").unwrap() + "<fileChecksum>".len();
    let hex: String = Sha1::digest(&out[..tag])
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect();
    assert_eq!(&t[tag..tag + 40], hex);
    let r = crate::mzml_validate::validate(&out[..]).unwrap();
    assert!(r.is_valid(), "{:?}", r.problems);
    assert_eq!(crate::mzml::read(&out[..]).unwrap().spectra.len(), 40);
}
