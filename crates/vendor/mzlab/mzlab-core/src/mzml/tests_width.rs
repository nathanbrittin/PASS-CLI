//! An array whose label says 32 or 64 bit but whose bytes hold the declared count at the other width (the 0.99 drafts) is read at the width the
//! bytes prove and counted in `Losses::rewidth`; a consistent file is not. All numbers are invented.
#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation
)]
use super::Item;
use base64::Engine;
use std::io::{Cursor, Write};

fn b64(raw: &[u8]) -> String {
    base64::engine::general_purpose::STANDARD.encode(raw)
}

/// Two spectra of three peaks; the arrays are labelled `label` bits and hold `data` bits, zlib or not.
fn file(label: u32, data: u32, zl: bool) -> Vec<u8> {
    let mz = [400.5f64, 500.25, 600.75];
    let raw: Vec<u8> = if data == 64 {
        mz.iter().flat_map(|x| x.to_le_bytes()).collect()
    } else {
        mz.iter().flat_map(|x| (*x as f32).to_le_bytes()).collect()
    };
    let raw = if zl {
        let mut e = flate2::write::ZlibEncoder::new(Vec::new(), flate2::Compression::default());
        e.write_all(&raw).unwrap();
        e.finish().unwrap()
    } else {
        raw
    };
    let acc = if label == 64 {
        "MS:1000523"
    } else {
        "MS:1000521"
    };
    let z = if zl { "MS:1000574" } else { "MS:1000576" };
    let pack = |v: &[u8]| {
        if zl {
            let mut e = flate2::write::ZlibEncoder::new(Vec::new(), flate2::Compression::default());
            e.write_all(v).unwrap();
            e.finish().unwrap()
        } else {
            v.to_vec()
        }
    };
    let it: Vec<u8> = if data == 64 {
        [1.0f64, 2.0, 3.0]
            .iter()
            .flat_map(|x| x.to_le_bytes())
            .collect()
    } else {
        [1.0f32, 2.0, 3.0]
            .iter()
            .flat_map(|x| x.to_le_bytes())
            .collect()
    };
    let it = pack(&it);
    let spec = |i: usize| {
        format!(
            r#"<spectrum index="{i}" id="scan={i}" defaultArrayLength="3"><cvParam accession="MS:1000511" value="1"/><binaryDataArrayList count="2"><binaryDataArray><cvParam accession="{acc}"/><cvParam accession="{z}"/><cvParam accession="MS:1000514"/><binary>{}</binary></binaryDataArray><binaryDataArray><cvParam accession="{acc}"/><cvParam accession="{z}"/><cvParam accession="MS:1000515"/><binary>{}</binary></binaryDataArray></binaryDataArrayList></spectrum>"#,
            b64(&raw),
            b64(&it)
        )
    };
    format!(
        r#"<mzML><run><spectrumList count="2">{}{}</spectrumList></run></mzML>"#,
        spec(0),
        spec(1)
    )
    .into_bytes()
}

fn read(b: &[u8]) -> (Vec<Vec<f64>>, crate::readers::Losses) {
    let mut mz = Vec::new();
    let l = super::parse_counted(Cursor::new(b), |it| {
        if let Item::Spectrum(s) = it {
            mz.push(s.mz)
        }
    })
    .unwrap();
    (mz, l)
}

#[test]
fn the_bytes_win_over_the_label_and_the_read_says_so() {
    for (label, data, zl) in [
        (32, 64, false),
        (64, 32, false),
        (32, 64, true),
        (64, 32, true),
    ] {
        let (mz, l) = read(&file(label, data, zl));
        assert_eq!(mz.len(), 2, "{label}/{data} zlib {zl}");
        assert_eq!(
            mz[0],
            vec![400.5, 500.25, 600.75],
            "{label}/{data} zlib {zl}"
        );
        assert_eq!(l.rewidth, 2, "{label}/{data} zlib {zl}");
        assert!(!l.partial() && l.cause.is_empty());
    }
}

#[test]
fn a_consistent_file_is_not_flagged() {
    for (w, zl) in [(32, false), (64, false), (64, true)] {
        let (mz, l) = read(&file(w, w, zl));
        assert_eq!(mz.len(), 2);
        assert_eq!(l.rewidth, 0, "{w} zlib {zl}");
    }
}

#[test]
fn the_notice_names_the_file_and_the_count() {
    let (_, l) = read(&file(32, 64, false));
    let line = l.width_notice(std::path::Path::new("draft.mzML")).unwrap();
    assert!(
        line.starts_with("warn.file.arrayWidth: draft.mzML: 2 spectra"),
        "{line}"
    );
    assert!(l
        .report(std::path::Path::new("draft.mzML"))
        .unwrap()
        .contains("arrayWidth"));
}

#[test]
fn one_array_alone_of_half_size_is_damage_not_a_width() {
    // m/z consistent (64 bit, 3 values); intensity holds 12 bytes under a 64-bit label: 3 values at 32 bit would fit the count, but only one array disagrees
    let good = file(64, 64, false);
    let text = String::from_utf8(good).unwrap();
    let short: Vec<u8> = [1.0f32, 2.0, 3.0]
        .iter()
        .flat_map(|x| x.to_le_bytes())
        .collect();
    let long: Vec<u8> = [1.0f64, 2.0, 3.0]
        .iter()
        .flat_map(|x| x.to_le_bytes())
        .collect();
    let bad = text.replace(&b64(&long), &b64(&short));
    // the m/z array holds the same bytes as the intensity one: only the intensity text is replaced where it differs
    let (mz, l) = read(bad.as_bytes());
    assert_eq!(l.rewidth, 0);
    assert!(l.partial() && mz.iter().all(Vec::is_empty));
}
