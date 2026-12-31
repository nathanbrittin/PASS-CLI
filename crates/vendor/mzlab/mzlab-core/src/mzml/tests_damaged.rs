//! An mzML whose spectra and traces are damaged one by one opens with all the rest, the damage counted (`warn.file.damaged`): the same through the
//! parser alone, with helper threads and through a courier. All numbers are invented.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]
use super::{Item, Run};
use crate::readers::SPECTRUM_DAMAGED;
use base64::Engine;
use std::io::Write;

fn b64(raw: &[u8]) -> String {
    base64::engine::general_purpose::STANDARD.encode(raw)
}
fn f64s(v: &[f64]) -> Vec<u8> {
    v.iter().flat_map(|x| x.to_le_bytes()).collect()
}
fn zlib(raw: &[u8]) -> Vec<u8> {
    let mut e = flate2::write::ZlibEncoder::new(Vec::new(), flate2::Compression::default());
    e.write_all(raw).unwrap();
    e.finish().unwrap()
}
fn array(acc: &str, zl: bool, text: &str) -> String {
    let z = if zl { "MS:1000574" } else { "MS:1000576" };
    format!(
        r#"<binaryDataArray><cvParam accession="MS:1000523"/><cvParam accession="{z}"/><cvParam accession="{acc}"/><binary>{text}</binary></binaryDataArray>"#
    )
}

/// What is wrong with one spectrum (or the trace) of `file`.
#[derive(Clone, Copy, Debug)]
pub(crate) enum Bad {
    Whole,
    NanMz,
    InfIntensity,
    Lengths,
    Base64,
    Zlib,
    NanRt,
}

/// Six spectra and a TIC, the third spectrum (and the trace when `trace`) damaged as `bad` says: the spectra hold five peaks.
pub(crate) fn file(bad: Bad, trace: bool) -> Vec<u8> {
    let mut s = String::from(r#"<mzML><run><spectrumList count="6">"#);
    for i in 0..6 {
        let mut mz = vec![100.0 + i as f64, 200.0, 300.0, 400.0, 500.0];
        let mut it = vec![10.0, 20.0, 30.0, 40.0, 50.0];
        let mut rt = format!("{}", i as f64 * 0.5);
        let (mut ma, mut ia) = (String::new(), String::new());
        let zl = matches!(bad, Bad::Zlib);
        if i == 2 {
            match bad {
                Bad::NanMz => mz[1] = f64::NAN,
                Bad::InfIntensity => it[3] = f64::INFINITY,
                Bad::Lengths => drop(it.pop()),
                Bad::NanRt => rt = "NaN".into(),
                Bad::Base64 => ma = "!!!".into(),
                Bad::Zlib => {
                    let z = zlib(&f64s(&mz));
                    ma = b64(&z[..z.len() / 2]);
                }
                Bad::Whole => {}
            }
        }
        let enc = |v: &[f64]| b64(&if zl { zlib(&f64s(v)) } else { f64s(v) });
        let (mt, it_t) = (
            if ma.is_empty() { enc(&mz) } else { ma },
            if ia.is_empty() {
                enc(&it)
            } else {
                std::mem::take(&mut ia)
            },
        );
        s += &format!(
            r#"<spectrum index="{i}" id="scan={i}" defaultArrayLength="5"><cvParam accession="MS:1000511" value="1"/><cvParam accession="MS:1000285" value="150"/><scanList count="1"><scan><cvParam accession="MS:1000016" value="{rt}" unitAccession="UO:0000031" unitName="minute"/></scan></scanList><binaryDataArrayList count="2">{}{}</binaryDataArrayList></spectrum>"#,
            array("MS:1000514", zl, &mt),
            array("MS:1000515", zl, &it_t)
        );
    }
    let t = [0.0, 0.5, 1.0, 1.5];
    let mut y = [5.0, 6.0, 7.0, 8.0];
    let text_t = b64(&f64s(&t));
    if trace {
        y[1] = f64::NAN;
    }
    s += &format!(
        r#"</spectrumList><chromatogramList count="1"><chromatogram index="0" id="TIC" defaultArrayLength="4"><cvParam accession="MS:1000235"/><binaryDataArrayList count="2">{}{}</binaryDataArrayList></chromatogram></chromatogramList></run></mzML>"#,
        array("MS:1000595", false, &text_t),
        array("MS:1000515", false, &b64(&f64s(&y)))
    );
    s.into_bytes()
}

/// The items and the losses of one parse with `helpers` threads.
fn run(b: &[u8], helpers: usize) -> (Vec<Item>, crate::readers::Losses) {
    let mut out = Vec::new();
    let l = super::help::pool::parse_helped(b, &mut |it| out.push(it), helpers, false).unwrap();
    (out, l)
}

fn spectra(items: &[Item]) -> Vec<&super::Spectrum> {
    items
        .iter()
        .filter_map(|i| match i {
            Item::Spectrum(s) => Some(s),
            _ => None,
        })
        .collect()
}

#[test]
fn a_whole_file_is_read_as_before_and_counts_nothing() {
    let b = file(Bad::Whole, false);
    let (items, l) = run(&b, 0);
    assert_eq!(l, crate::readers::Losses::complete(6));
    assert_eq!(spectra(&items).len(), 6);
    assert!(spectra(&items).iter().all(|s| s.mz.len() == 5));
    // read() and parse_counted agree
    let r: Run = super::read(&b[..]).unwrap();
    assert_eq!(r.losses, l);
    assert_eq!(r.chromatograms[0].intensity, [5.0, 6.0, 7.0, 8.0]);
}

#[test]
fn each_damage_keeps_the_file_the_spectrum_and_the_others() {
    for bad in [
        Bad::NanMz,
        Bad::InfIntensity,
        Bad::Lengths,
        Bad::Base64,
        Bad::Zlib,
        Bad::NanRt,
    ] {
        let b = file(bad, false);
        let want = run(&b, 0);
        assert_eq!(want.1.cause, SPECTRUM_DAMAGED, "{bad:?}");
        assert_eq!((want.1.declared, want.1.read), (6, 5), "{bad:?}");
        let sp = spectra(&want.0);
        // the same six spectra (the table and the engine agree on the count), the others whole
        assert_eq!(sp.len(), 6, "{bad:?}");
        assert!(
            sp.iter()
                .enumerate()
                .all(|(i, s)| i == 2 || s.mz.len() == 5),
            "{bad:?}"
        );
        let s = sp[2];
        match bad {
            Bad::NanMz => assert_eq!(s.mz, [102.0, 300.0, 400.0, 500.0], "the peak goes whole"),
            Bad::InfIntensity => assert_eq!(s.intensity, [10.0, 20.0, 30.0, 50.0]),
            Bad::NanRt => {
                assert_eq!(
                    (s.rt, s.mz.len()),
                    (0.0, 5),
                    "the points stay, the time reads 0"
                )
            }
            _ => assert!(
                s.mz.is_empty() && s.intensity.is_empty(),
                "{bad:?}: header only"
            ),
        }
        assert_eq!(s.id, "scan=2", "{bad:?}: the header stays");
        for helpers in [1, 3] {
            assert_eq!(run(&b, helpers), want, "{bad:?}, {helpers} helpers");
        }
    }
}

#[test]
fn a_damaged_trace_keeps_its_finite_points_and_is_counted() {
    let b = file(Bad::Whole, true);
    let r = super::read(&b[..]).unwrap();
    assert_eq!(r.chromatograms[0].time, [0.0, 1.0, 1.5]);
    assert_eq!(r.chromatograms[0].intensity, [5.0, 7.0, 8.0]);
    assert_eq!(r.losses.cause, SPECTRUM_DAMAGED);
    assert_eq!(
        (r.losses.declared, r.losses.read, r.losses.traces),
        (6, 6, 1)
    );
    for helpers in [1, 3] {
        assert_eq!(run(&b, helpers).1, r.losses, "{helpers} helpers");
    }
}

#[test]
fn a_cut_file_keeps_the_priority_over_the_damage() {
    let b = file(Bad::NanMz, false);
    let cut = &b[..b.len() - 900];
    let l = run(cut, 0).1;
    assert_eq!(l.cause, crate::readers::TRUNCATED);
}

#[test]
fn a_byte_order_mark_is_not_damage() {
    let sound = run(&file(Bad::Whole, false), 0);
    assert_eq!(sound.1.traces, 0);
    let with = |head: &[u8]| run(&[head, &file(Bad::Whole, false)].concat(), 0);
    assert_eq!(with(b"\xEF\xBB\xBF").1, sound.1);
    // two bytes of it, or the mark after other text, are not the start of a text file
    assert_eq!(with(b"\xEF\xBB").1.traces, 1);
    assert_eq!(with(b"\n\xEF\xBB\xBF").1.traces, 1);
}
