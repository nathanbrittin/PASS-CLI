#![allow(clippy::unwrap_used, clippy::indexing_slicing)]
//! The mzML drafts before 1.0 store binary arrays big-endian: they read as the same values as their little-endian 1.1 twin.
use crate::mzml::read;
use base64::Engine;
use std::io::Write;

fn b64(raw: &[u8]) -> String {
    base64::engine::general_purpose::STANDARD.encode(raw)
}

fn file(version: &str, zlib: bool, mz: &[u8], inten: &[u8]) -> String {
    let z = |raw: &[u8]| {
        if zlib {
            let mut e = flate2::write::ZlibEncoder::new(Vec::new(), flate2::Compression::default());
            e.write_all(raw).unwrap();
            e.finish().unwrap()
        } else {
            raw.to_vec()
        }
    };
    let comp = if zlib {
        r#"<cvParam accession="MS:1000574"/>"#
    } else {
        ""
    };
    let a = |acc: &str, raw: &[u8]| {
        format!(
            r#"<binaryDataArray><cvParam accession="MS:1000523"/>{comp}<cvParam accession="{acc}"/><binary>{}</binary></binaryDataArray>"#,
            b64(&z(raw))
        )
    };
    format!(
        r#"<mzML version="{version}"><run><spectrumList count="1"><spectrum index="0" id="scan=1" defaultArrayLength="3"><binaryDataArrayList>{}{}</binaryDataArrayList></spectrum></spectrumList></run></mzML>"#,
        a("MS:1000514", mz),
        a("MS:1000515", inten)
    )
}

fn bytes(v: &[f64], big: bool) -> Vec<u8> {
    v.iter()
        .flat_map(|x| {
            if big {
                x.to_be_bytes()
            } else {
                x.to_le_bytes()
            }
        })
        .collect()
}

#[test]
fn draft_arrays_read_big_endian() {
    let (mz, it) = ([100.25, 200.5, 300.75], [10.0, 20.0, 30.0]);
    for zlib in [false, true] {
        for v in ["0.93", "0.99.0", "0.99.1", "0.99.8"] {
            let run = read(file(v, zlib, &bytes(&mz, true), &bytes(&it, true)).as_bytes()).unwrap();
            assert_eq!(run.spectra[0].mz, mz, "{v} zlib={zlib}");
            assert_eq!(run.spectra[0].intensity, [10.0f32, 20.0, 30.0]);
            assert!(!run.losses.partial());
        }
    }
}

/// Some files of the drafts hold little-endian values: read the other way round they are absurd numbers.
#[test]
fn a_draft_with_little_endian_values_is_read_as_such() {
    let (mz, it) = ([100.25, 200.5, 300.75], [10.0, 0.0, 30.0]);
    for zlib in [false, true] {
        let text = file("0.99.1", zlib, &bytes(&mz, false), &bytes(&it, false));
        let run = read(text.as_bytes()).unwrap();
        assert_eq!(run.spectra[0].mz, mz);
        assert_eq!(run.spectra[0].intensity, [10.0f32, 0.0, 30.0]);
    }
}

#[test]
fn later_versions_stay_little_endian() {
    let (mz, it) = ([100.25, 200.5, 300.75], [10.0, 20.0, 30.0]);
    for v in ["0.99.9", "0.99.10", "1.0.0", "1.0.1"] {
        let run = read(file(v, false, &bytes(&mz, false), &bytes(&it, false)).as_bytes()).unwrap();
        assert_eq!(run.spectra[0].mz, mz, "{v}");
    }
}

/// A draft array that inflates far past the undeclared cap reads under its declared length, and a broken extra array leaves the peaks.
#[test]
fn draft_zlib_ratio_and_broken_extra() {
    let n = 300_000usize;
    let zeros = bytes(&vec![0.0f64; n], true);
    let mut e = flate2::write::ZlibEncoder::new(Vec::new(), flate2::Compression::best());
    e.write_all(&zeros).unwrap();
    let z = b64(&e.finish().unwrap());
    let arr = |acc: &str, zl: bool, data: &str| {
        let c = if zl {
            r#"<cvParam accession="MS:1000574"/>"#
        } else {
            ""
        };
        format!(
            r#"<binaryDataArray arrayLength="{n}"><cvParam accession="MS:1000523"/>{c}<cvParam accession="{acc}"/><binary>{data}</binary></binaryDataArray>"#
        )
    };
    let xml = format!(
        r#"<mzML version="0.99.8"><run><spectrumList count="1"><spectrum index="0" id="scan=1" defaultArrayLength="{n}"><binaryDataArrayList>{}{}{}</binaryDataArrayList></spectrum></spectrumList></run></mzML>"#,
        arr("MS:1000514", true, &z),
        arr("MS:1000515", true, &z),
        r#"<binaryDataArray arrayLength="3"><cvParam accession="MS:1000523"/><cvParam accession="MS:1000786" name="x" value="x"/><binary>!!!</binary></binaryDataArray>"#
    );
    let run = read(xml.as_bytes()).unwrap();
    assert_eq!(run.spectra[0].mz.len(), n);
    assert!(!run.losses.partial());
}

/// A declared length past the memory budget is refused before anything is inflated.
#[test]
fn draft_declared_length_over_budget_is_refused() {
    let z = b64(&[0x78, 0x9c, 3, 0]);
    let e =
        crate::mzmlarray::big_to_little(crate::numarray::Num::F64, true, &z, 1 << 40).unwrap_err();
    assert_eq!(e.key, crate::error::Error::memory_budget().key);
}

/// A chromatogram read by chunk (`Mzml::chromatogram`) sees the draft version through the header, as the full parse does.
#[test]
fn draft_chromatogram_chunk_reads_big_endian() {
    let (t, y) = ([1.5f64, 2.5, 3.5], [10.0f64, 20.0, 30.0]);
    let arr = |acc: &str, v: &[f64]| {
        format!(
            r#"<binaryDataArray arrayLength="3"><cvParam accession="MS:1000523"/><cvParam accession="{acc}"/><binary>{}</binary></binaryDataArray>"#,
            b64(&bytes(v, true))
        )
    };
    let xml = format!(
        r#"<mzML version="0.99.1"><run><spectrumList count="0"></spectrumList><chromatogramList count="1"><chromatogram index="0" id="TIC" defaultArrayLength="3"><cvParam accession="MS:1000235"/><binaryDataArrayList>{}{}</binaryDataArrayList></chromatogram></chromatogramList></run></mzML>"#,
        arr("MS:1000595", &t),
        arr("MS:1000515", &y)
    );
    let size = xml.len() as u64;
    let mut m = crate::mzmlhead::Mzml::new(xml.into_bytes(), size);
    let cs = m.chromatograms(0).unwrap();
    assert_eq!(m.chromatogram(&cs[0]).unwrap(), (t.to_vec(), y.to_vec()));
}

/// A draft array with no `arrayLength` of its own reads under the spectrum's `defaultArrayLength`.
#[test]
fn draft_zlib_array_uses_the_default_length() {
    let n = 300_000usize;
    let mut e = flate2::write::ZlibEncoder::new(Vec::new(), flate2::Compression::best());
    e.write_all(&bytes(&vec![0.0f64; n], true)).unwrap();
    let z = b64(&e.finish().unwrap());
    let arr = |acc: &str| {
        format!(
            r#"<binaryDataArray><cvParam accession="MS:1000523"/><cvParam accession="MS:1000574"/><cvParam accession="{acc}"/><binary>{z}</binary></binaryDataArray>"#
        )
    };
    let xml = format!(
        r#"<mzML version="0.99.1"><run><spectrumList count="1"><spectrum index="0" id="scan=1" defaultArrayLength="{n}"><binaryDataArrayList>{}{}</binaryDataArrayList></spectrum></spectrumList></run></mzML>"#,
        arr("MS:1000514"),
        arr("MS:1000515")
    );
    assert_eq!(read(xml.as_bytes()).unwrap().spectra[0].mz.len(), n);
}

/// One spectrum read by its offset sees the draft version of the root, as the full parse does.
#[test]
fn one_draft_spectrum_reads_big_endian() {
    use crate::source::Scansioni;
    let (mz, it) = ([100.25, 200.5, 300.75], [10.0, 20.0, 30.0]);
    for (version, big) in [("0.99.1", true), ("0.99.10", false)] {
        let mut data = file(version, false, &bytes(&mz, big), &bytes(&it, big))
            .replace(
                "<binaryDataArrayList>",
                "<spectrumDescription/><binaryDataArrayList>",
            )
            .into_bytes();
        let at = |what: &[u8]| data.windows(what.len()).position(|w| w == what).unwrap() as u64;
        let sc = crate::idxread::Scan {
            start: at(b"<spectrum index"),
            end: at(b"</spectrum>") + 11,
            ..Default::default()
        };
        assert_eq!(
            data.spettro(&sc).unwrap(),
            (mz.to_vec(), it.to_vec()),
            "{version}"
        );
    }
}

/// Several chromatograms read together do too.
#[test]
fn draft_chromatograms_read_together_are_big_endian() {
    let arr = |acc: &str, v: &[f64]| {
        format!(
            r#"<binaryDataArray arrayLength="2"><cvParam accession="MS:1000523"/><cvParam accession="{acc}"/><binary>{}</binary></binaryDataArray>"#,
            b64(&bytes(v, true))
        )
    };
    let one = |id: &str, y: f64| {
        format!(
            r#"<chromatogram index="0" id="{id}" defaultArrayLength="2"><cvParam accession="MS:1000235"/><binaryDataArrayList>{}{}</binaryDataArrayList></chromatogram>"#,
            arr("MS:1000595", &[1.5, 2.5]),
            arr("MS:1000515", &[y, 2.0 * y])
        )
    };
    let xml = format!(
        r#"<mzML version="0.99.1"><run><spectrumList count="0"></spectrumList><chromatogramList count="2">{}{}</chromatogramList></run></mzML>"#,
        one("TIC", 10.0),
        one("B", 30.0)
    );
    let size = xml.len() as u64;
    let mut m = crate::mzmlhead::Mzml::new(xml.into_bytes(), size);
    let cs = m.chromatograms(0).unwrap();
    let mut got = Vec::new();
    m.chromatograms_each(&cs.iter().collect::<Vec<_>>(), |_, p| got.push(p))
        .unwrap();
    let t = vec![1.5, 2.5];
    assert_eq!(got, [(t.clone(), vec![10.0, 20.0]), (t, vec![30.0, 60.0])]);
}

/// A label of 32 bits over 64-bit values: the bytes of each value are turned at the width they have, plain and zlib.
#[test]
fn draft_values_wider_than_their_label_are_read() {
    let (mz, it) = ([100.25, 200.5, 300.75], [500.0, 1000.0, 1500.0]);
    for zlib in [false, true] {
        let xml = file("0.99.1", zlib, &bytes(&mz, true), &bytes(&it, true))
            .replace("MS:1000523", "MS:1000521");
        assert!(xml.contains("MS:1000521"));
        let run = read(xml.as_bytes()).unwrap();
        assert_eq!(run.spectra[0].mz, mz, "zlib {zlib}");
        assert_eq!(
            run.spectra[0].intensity,
            [500.0f32, 1000.0, 1500.0],
            "zlib {zlib}"
        );
    }
}

/// A byte of ISO-8859-1 in a spectrum: the file read whole and the spectrum read alone keep its points, and nothing is told as damaged.
#[test]
fn a_latin_byte_in_a_spectrum_costs_nothing() {
    use crate::source::Scansioni;
    let (mz, it) = ([100.25, 200.5, 300.75], [10.0, 20.0, 30.0]);
    let xml = file("1.1.0", false, &bytes(&mz, false), &bytes(&it, false)).replace(
        "<binaryDataArrayList>",
        r#"<userParam name="note" value="10 µL"/><binaryDataArrayList>"#,
    );
    let xml = xml.split_once("?>").map_or(xml.as_str(), |(_, t)| t);
    for (label, whole) in [
        ("ISO-8859-1", true),
        ("windows-1252", true),
        ("UTF-8", false),
    ] {
        let mut data: Vec<u8> = format!(r#"<?xml version="1.0" encoding="{label}"?>{xml}"#)
            .chars()
            .map(|c| c as u8)
            .collect();
        let mut seen = Vec::new();
        let told = crate::mzml::parse_counted(&data[..], |item| {
            if let crate::mzml::Item::Spectrum(s) = item {
                seen.push(s.mz);
            }
        });
        assert_eq!(told.unwrap().cause.is_empty(), whole, "{label}");
        if !whole {
            continue;
        }
        assert_eq!(seen, [mz.to_vec()], "{label}");
        let at = |what: &[u8]| data.windows(what.len()).position(|w| w == what).unwrap() as u64;
        let sc = crate::idxread::Scan {
            start: at(b"<spectrum index"),
            end: at(b"</spectrum>") + 11,
            ..Default::default()
        };
        assert_eq!(data.spettro(&sc).unwrap(), (mz.to_vec(), it.to_vec()));
    }
}
