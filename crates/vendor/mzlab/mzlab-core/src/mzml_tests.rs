#![allow(clippy::unwrap_used, clippy::indexing_slicing)]
use crate::mzml::read;
use base64::Engine;
use std::io::Write;

fn mzml(zlib: &[u8]) -> String {
    let b = base64::engine::general_purpose::STANDARD.encode(zlib);
    let a = |acc: &str| {
        format!(
            r#"<binaryDataArray><cvParam accession="MS:1000523"/><cvParam accession="MS:1000574"/><cvParam accession="{acc}"/><binary>{b}</binary></binaryDataArray>"#
        )
    };
    format!(
        r#"<mzML><run><spectrumList count="1"><spectrum index="0" id="scan=1" defaultArrayLength="3"><binaryDataArrayList>{}{}</binaryDataArrayList></spectrum></spectrumList></run></mzML>"#,
        a("MS:1000514"),
        a("MS:1000515")
    )
}

fn deflate(raw: &[u8]) -> Vec<u8> {
    let mut e = flate2::write::ZlibEncoder::new(Vec::new(), flate2::Compression::default());
    e.write_all(raw).unwrap();
    e.finish().unwrap()
}

/// What a bad array says: a spectrum of the file whose data do not decode is read with no points and counted (`warn.file.damaged`), and the
/// key and detail of the error come from decoding the array itself; an error that is not the spectrum's own (a bomb, memory) still refuses the file.
fn key(z: &[u8]) -> (String, String) {
    let e = match read(mzml(z).as_bytes()) {
        Err(e) => e,
        Ok(run) => {
            assert!(run.spectra[0].mz.is_empty(), "no points");
            assert_eq!(run.losses.cause, crate::readers::SPECTRUM_DAMAGED);
            assert_eq!((run.losses.declared, run.losses.read), (1, 0));
            let text = base64::engine::general_purpose::STANDARD.encode(z);
            let mut inf = crate::mzmlarray::Inflate::new();
            crate::mzmlarray::decode_array(
                crate::numarray::Num::F64,
                true,
                &text,
                3,
                &mut inf,
                crate::mzmlarray::Want::F64,
            )
            .unwrap_err()
        }
    };
    let detail = e
        .params
        .iter()
        .find(|(k, _)| *k == "detail")
        .map(|(_, v)| v.clone())
        .unwrap_or_default();
    (e.key.to_string(), detail)
}

#[test]
fn zlib_errors_keep_their_keys_and_details() {
    let raw: Vec<u8> = [1.0f64, 2.0, 3.0]
        .iter()
        .flat_map(|v| v.to_le_bytes())
        .collect();
    let good = deflate(&raw);
    let ok = read(mzml(&good).as_bytes()).unwrap();
    assert_eq!(ok.spectra[0].mz, vec![1.0, 2.0, 3.0]);
    let trailing = [good.clone(), b"xyz".to_vec()].concat();
    assert_eq!(
        read(mzml(&trailing).as_bytes()).unwrap().spectra[0]
            .mz
            .len(),
        3
    );
    let cut = &good[..good.len() - 6];
    assert_eq!(
        key(cut),
        ("err.file.zlib".into(), "incomplete deflate stream".into())
    );
    assert_eq!(key(&good[..5]).1, "incomplete deflate stream");
    assert_eq!(key(b"hello world 12345").1, "corrupt deflate stream");
    // 3 values declared, far more inflated: a bomb passes a fixed limit, neither a zlib error nor the memory one the pool retries
    let bomb = deflate(&vec![0u8; 8 << 20]);
    assert_eq!(key(&bomb), ("error.fixedLimit".into(), String::new()));
}

/// An mzML of `n` spectra (their size varies with the index) with a chromatogram and an analyzer among them; spectrum `bad` has a corrupt array.
fn series(n: usize, bad: Option<usize>) -> String {
    let array = |acc: &str, vals: &[f64], zlib: bool, corrupt: bool| {
        let raw: Vec<u8> = vals.iter().flat_map(|v| v.to_le_bytes()).collect();
        let mut bytes = if zlib { deflate(&raw) } else { raw };
        if corrupt {
            bytes.truncate(bytes.len() / 2);
        }
        let z = if zlib {
            r#"<cvParam accession="MS:1000574"/>"#
        } else {
            ""
        };
        format!(
            r#"<binaryDataArray><cvParam accession="MS:1000523"/>{z}<cvParam accession="{acc}"/><binary>{}</binary></binaryDataArray>"#,
            base64::engine::general_purpose::STANDARD.encode(bytes)
        )
    };
    let mut s = String::from(
        r#"<mzML><instrumentConfigurationList><instrumentConfiguration><componentList><analyzer><cvParam name="orbitrap" accession="MS:1000484"/></analyzer></componentList></instrumentConfiguration></instrumentConfigurationList><run><spectrumList>"#,
    );
    for i in 0..n {
        let len = 3 + i % 17;
        let mz: Vec<f64> = (0..len)
            .map(|k| 100.0 + i as f64 + k as f64 * 0.5)
            .collect();
        let it: Vec<f64> = (0..len).map(|k| 1e3 + (i * k) as f64).collect();
        let c = bad == Some(i);
        s += &format!(
            r#"<spectrum index="{i}" id="scan={i}" defaultArrayLength="{len}"><cvParam accession="MS:1000511" value="1"/><binaryDataArrayList>{}{}</binaryDataArrayList></spectrum>"#,
            array("MS:1000514", &mz, i % 3 != 0, c),
            array("MS:1000515", &it, i % 3 != 0, false)
        );
        if i == n / 2 {
            s += r#"<chromatogram index="0" id="TIC" defaultArrayLength="0"></chromatogram>"#;
        }
    }
    s + "</spectrumList></run></mzML>"
}

fn items(xml: &str, helpers: usize) -> (Vec<crate::mzml::Item>, Option<String>) {
    let mut out = Vec::new();
    let r = crate::mzml::help::pool::parse_helped(
        xml.as_bytes(),
        &mut |it| out.push(it),
        helpers,
        false,
    );
    // the error that refuses the file, else the cause of what the read lost (the damaged spectra counted)
    let said = match r {
        Err(e) => Some(e.key.to_string()),
        Ok(l) => (!l.cause.is_empty()).then(|| l.cause.to_string()),
    };
    (out, said)
}

#[test]
fn helpers_give_the_items_of_one_thread_in_the_same_order() {
    for bad in [None, Some(1), Some(151), Some(298)] {
        let xml = series(300, bad);
        let want = items(&xml, 0);
        assert_eq!(want.1.is_some(), bad.is_some(), "{bad:?}");
        for helpers in [1, 3, 8] {
            assert_eq!(items(&xml, helpers), want, "{helpers} helpers, bad {bad:?}");
        }
    }
}

/// The same file with its data type, compression and polarity once as inline cvParams and once in shared `referenceableParamGroup`s.
fn shared(groups: bool) -> String {
    let enc = |raw: Vec<u8>| base64::engine::general_purpose::STANDARD.encode(deflate(&raw));
    let mz = enc([100.5f32, 200.25, 300.0]
        .iter()
        .flat_map(|v| v.to_le_bytes())
        .collect());
    let it = enc([10.0f32, 20.0, 30.0]
        .iter()
        .flat_map(|v| v.to_le_bytes())
        .collect());
    let (head, pol, ty, zl) = if groups {
        (
            r#"<referenceableParamGroupList count="3"><referenceableParamGroup id="neg"><cvParam accession="MS:1000129" name="negative scan"/></referenceableParamGroup><referenceableParamGroup id="f32z"><cvParam accession="MS:1000521" name="32-bit float"/><cvParam accession="MS:1000574" name="zlib compression"/></referenceableParamGroup><referenceableParamGroup id="prof"><cvParam accession="MS:1000128" name="profile spectrum"/></referenceableParamGroup></referenceableParamGroupList>"#,
            r#"<referenceableParamGroupRef ref="neg"/><referenceableParamGroupRef ref="prof"/>"#,
            r#"<referenceableParamGroupRef ref="f32z"/>"#,
            "",
        )
    } else {
        (
            "",
            r#"<cvParam accession="MS:1000129" name="negative scan"/><cvParam accession="MS:1000128" name="profile spectrum"/>"#,
            r#"<cvParam accession="MS:1000521" name="32-bit float"/>"#,
            r#"<cvParam accession="MS:1000574" name="zlib compression"/>"#,
        )
    };
    format!(
        r#"<mzML>{head}<run><spectrumList count="1"><spectrum index="0" id="scan=1" defaultArrayLength="3"><cvParam accession="MS:1000511" name="ms level" value="1"/>{pol}<binaryDataArrayList><binaryDataArray>{ty}{zl}<cvParam accession="MS:1000514" name="m/z array"/><binary>{mz}</binary></binaryDataArray><binaryDataArray>{ty}{zl}<cvParam accession="MS:1000515" name="intensity array"/><binary>{it}</binary></binaryDataArray></binaryDataArrayList></spectrum></spectrumList></run></mzML>"#
    )
}

#[test]
fn shared_param_groups_read_like_inline_cvparams() {
    let inline = read(shared(false).as_bytes()).unwrap();
    let grouped = read(shared(true).as_bytes()).unwrap();
    assert_eq!(inline.spectra, grouped.spectra);
    let s = &grouped.spectra[0];
    assert_eq!((s.polarity, s.profile), (-1, true));
    assert_eq!(s.mz, vec![100.5, 200.25, 300.0]);
    assert_eq!(s.intensity, vec![10.0, 20.0, 30.0]);
}

#[test]
fn base64_split_by_white_space_and_character_references_reads_the_same() {
    let plain = shared(false);
    for gap in ["\r\n", "&#10;", " &#13;\n "] {
        let split = plain
            .replace("<binary>", &format!("<binary>{gap}"))
            .replace("</binary>", &format!("{gap}</binary>"));
        let (a, b) = (
            read(plain.as_bytes()).unwrap(),
            read(split.as_bytes()).unwrap(),
        );
        assert_eq!(a.spectra, b.spectra, "{gap:?}");
    }
}

#[test]
fn time_units_by_unit_name_or_accession_alone() {
    use super::rt_minutes;
    assert_eq!(rt_minutes(Some("second"), None), 1.0 / 60.0);
    assert_eq!(rt_minutes(None, Some("UO:0000010")), 1.0 / 60.0);
    assert_eq!(rt_minutes(Some("second"), Some("UO:0000010")), 1.0 / 60.0);
    assert_eq!(rt_minutes(Some("minute"), Some("UO:0000031")), 1.0);
    assert_eq!(rt_minutes(None, Some("UO:0000028")), 1.0 / 60_000.0);
    assert_eq!(rt_minutes(Some("hour"), None), 60.0);
    assert_eq!(rt_minutes(None, None), 1.0);
}

/// A NaN or infinite peak is dropped and the spectrum counted (`warn.file.damaged`), with or without the helpers; the other points stay.
#[test]
fn a_non_finite_peak_is_dropped_and_counted_with_or_without_helpers() {
    let enc = |v: &[f64]| {
        base64::engine::general_purpose::STANDARD
            .encode(v.iter().flat_map(|x| x.to_le_bytes()).collect::<Vec<u8>>())
    };
    for bad in [f64::NAN, f64::INFINITY] {
        let mut s = String::from(r#"<mzML><run><spectrumList>"#);
        for i in 0..40 {
            let m = if i == 21 { bad } else { 150.0 };
            s += &format!(
                r#"<spectrum index="{i}" id="scan={i}" defaultArrayLength="2"><cvParam accession="MS:1000511" value="1"/><binaryDataArrayList><binaryDataArray><cvParam accession="MS:1000523"/><cvParam accession="MS:1000514"/><binary>{}</binary></binaryDataArray><binaryDataArray><cvParam accession="MS:1000523"/><cvParam accession="MS:1000515"/><binary>{}</binary></binaryDataArray></binaryDataArrayList></spectrum>"#,
                enc(&[100.0, m]),
                enc(&[5.0, 6.0])
            );
        }
        s += "</spectrumList></run></mzML>";
        for helpers in [0, 1, 3] {
            assert_eq!(
                items(&s, helpers).1.as_deref(),
                Some("warn.file.damaged"),
                "{bad}, {helpers} helpers"
            );
        }
    }
}

/// Arrays compressed with a term the reader does not know decode to another count than `defaultArrayLength`: a damaged spectrum, never the
/// compressed bytes read as peaks (tolerance study, case M3): the spectrum stays with no points and is counted.
#[test]
fn an_unknown_compression_is_a_damaged_spectrum_not_noise() {
    use std::io::Write;
    let z = |v: &[f64]| {
        let mut e = flate2::write::ZlibEncoder::new(Vec::new(), flate2::Compression::default());
        e.write_all(&v.iter().flat_map(|x| x.to_le_bytes()).collect::<Vec<u8>>())
            .expect("deflate");
        base64::engine::general_purpose::STANDARD.encode(e.finish().expect("deflate"))
    };
    let mz: Vec<f64> = (0..40).map(|i| 100.0 + f64::from(i)).collect();
    let y = vec![5.0; 40];
    for (term, want) in [
        ("MS:1000574", None),
        ("MS:1009999", Some("warn.file.damaged")),
    ] {
        let s = format!(
            r#"<mzML><run><spectrumList><spectrum index="0" id="scan=1" defaultArrayLength="40"><cvParam accession="MS:1000511" value="1"/><binaryDataArrayList><binaryDataArray><cvParam accession="MS:1000523"/><cvParam accession="{term}"/><cvParam accession="MS:1000514"/><binary>{}</binary></binaryDataArray><binaryDataArray><cvParam accession="MS:1000523"/><cvParam accession="{term}"/><cvParam accession="MS:1000515"/><binary>{}</binary></binaryDataArray></binaryDataArrayList></spectrum></spectrumList></run></mzML>"#,
            z(&mz),
            z(&y)
        );
        for helpers in [0, 1] {
            assert_eq!(
                items(&s, helpers).1.as_deref(),
                want,
                "{term}, {helpers} helpers"
            );
        }
    }
}
