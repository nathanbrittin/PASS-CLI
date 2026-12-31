//! The optical rows and the unit of a trace read their terms like a spectrum: a param group, single-quoted attributes and a time in milliseconds
//! give the same rows, times and unit as the inline minute file; a file that does not say its precision is refused.

use super::tests::{b64, mz};
use crate::itemroutes::{pda_map, pda_spectrum, pda_wavelength};

const VALS: [f64; 6] = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0];

/// How a twin writes the terms of an array and the time of a row.
#[derive(Clone, Copy)]
enum Style {
    Inline,
    Group,
    Single,
    Millis,
}

fn terms(style: Style, acc: &str, zlib: bool) -> String {
    let z = if zlib {
        "<cvParam accession=\"MS:1000574\"/>"
    } else {
        ""
    };
    match style {
        Style::Group => format!(
            "<referenceableParamGroupRef ref=\"{}\"/><cvParam accession=\"{acc}\"/>",
            if zlib { "gz" } else { "plain" }
        ),
        _ => format!("<cvParam accession=\"MS:1000523\"/>{z}<cvParam accession=\"{acc}\"/>"),
    }
}

/// Two optical rows (`VALS` in two rows of three wavelengths), the second at 0.6 s, written in `style`.
fn spectra(style: Style, zlib: bool) -> Vec<u8> {
    let row = |i: usize| {
        let t = match style {
            Style::Millis => format!(
                "<cvParam accession=\"MS:1000016\" value=\"{}\" unitName=\"millisecond\"/>",
                i as f64 * 600.0
            ),
            _ => format!(
                "<cvParam accession=\"MS:1000016\" value=\"{}\" unitName=\"minute\"/>",
                i as f64 * 0.01
            ),
        };
        let wl = b64(&[200.0, 201.0, 202.0], true, zlib);
        let ab = b64(&VALS[i * 3..i * 3 + 3], true, zlib);
        format!("<spectrum index=\"{i}\" id=\"uv={i}\" defaultArrayLength=\"3\"><cvParam accession=\"MS:1000804\"/>{t}<binaryDataArrayList count=\"2\"><binaryDataArray encodedLength=\"1\">{}<binary>{wl}</binary></binaryDataArray><binaryDataArray encodedLength=\"1\">{}<binary>{ab}</binary></binaryDataArray></binaryDataArrayList></spectrum>", terms(style, "MS:1000617", zlib), terms(style, "MS:1000515", zlib))
    };
    let groups = "<referenceableParamGroupList count=\"2\"><referenceableParamGroup id=\"plain\"><cvParam accession=\"MS:1000523\"/></referenceableParamGroup><referenceableParamGroup id=\"gz\"><cvParam accession=\"MS:1000523\"/><cvParam accession=\"MS:1000574\"/></referenceableParamGroup></referenceableParamGroupList>";
    let xml = format!(
        "<mzML>{groups}<run><spectrumList count=\"2\">{}{}</spectrumList></run></mzML>",
        row(0),
        row(1)
    );
    match style {
        Style::Single => xml.replace('"', "'"),
        _ => xml,
    }
    .into_bytes()
}

fn answers(bytes: Vec<u8>) -> [String; 3] {
    let mut m = mz(bytes);
    [
        pda_map(&mut m),
        pda_spectrum(&mut m, 0.0, 0.1),
        pda_wavelength(&mut m, 200.0, 202.0),
    ]
    .map(|r| r.unwrap())
}

#[test]
fn twins_of_the_optical_rows_give_the_inline_answers() {
    for zlib in [false, true] {
        let base = answers(spectra(Style::Inline, zlib));
        assert!(
            base[0].contains("\"nrt\":2") && base[0].contains("\"nmz\":3"),
            "{}",
            base[0]
        );
        for style in [Style::Group, Style::Single, Style::Millis] {
            assert_eq!(
                answers(spectra(style, zlib)),
                base,
                "zlib={zlib} {}",
                style as u8
            );
        }
    }
}

#[test]
fn a_missing_precision_term_is_refused() {
    let xml = String::from_utf8(spectra(Style::Inline, false))
        .unwrap()
        .replace("<cvParam accession=\"MS:1000523\"/>", "");
    let e = pda_map(&mut mz(xml.into_bytes())).unwrap_err();
    assert_eq!(e.key, "err.file.mzmlPrecision");
}

/// The `dad_matrix` array of a chromatogram, its terms inline or from a param group, in double or single quotes.
fn matrix(group: bool, single: bool) -> Vec<u8> {
    let user = "<userParam name=\"wl_start\" value=\"200\"/><userParam name=\"wl_stop\" value=\"202\"/><userParam name=\"wl_step\" value=\"1\"/><userParam name=\"n_rt\" value=\"2\"/><userParam name=\"n_wl\" value=\"3\"/><userParam name=\"rt_start\" value=\"0\"/><userParam name=\"rt_stop\" value=\"0.01\"/>";
    let kind =
        "<cvParam accession=\"MS:1000786\" name=\"non-standard data array\" value=\"dad_matrix\"/>";
    let (head, groups) = if group {
        ("<referenceableParamGroupRef ref=\"f32z\"/>", "<referenceableParamGroupList count=\"1\"><referenceableParamGroup id=\"f32z\"><cvParam accession=\"MS:1000521\"/><cvParam accession=\"MS:1000574\"/></referenceableParamGroup></referenceableParamGroupList>")
    } else {
        (
            "<cvParam accession=\"MS:1000521\"/><cvParam accession=\"MS:1000574\"/>",
            "",
        )
    };
    let xml = format!("<mzML>{groups}<run><chromatogramList count=\"1\"><chromatogram index=\"0\" id=\"PDA\" defaultArrayLength=\"2\"><binaryDataArrayList count=\"1\"><binaryDataArray encodedLength=\"1\">{head}{kind}{user}<binary>{}</binary></binaryDataArray></binaryDataArrayList></chromatogram></chromatogramList></run></mzML>", b64(&VALS, false, true));
    if single { xml.replace('"', "'") } else { xml }.into_bytes()
}

#[test]
fn twins_of_the_matrix_array_give_the_inline_answers() {
    let base = answers(matrix(false, false));
    assert!(
        base[0].contains("\"nrt\":2") && base[0].contains("\"nmz\":3"),
        "{}",
        base[0]
    );
    for (group, single) in [(true, false), (false, true), (true, true)] {
        assert_eq!(
            answers(matrix(group, single)),
            base,
            "group={group} single={single}"
        );
    }
    let xml = String::from_utf8(matrix(false, false))
        .unwrap()
        .replace("<cvParam accession=\"MS:1000521\"/>", "");
    assert_eq!(
        pda_map(&mut mz(xml.into_bytes())).unwrap_err().key,
        "err.file.mzmlPrecision"
    );
}

/// A trace whose intensity array carries its unit inline or through a param group, in double or single quotes.
fn trace(group: bool, single: bool) -> Vec<u8> {
    let (head, groups) = if group {
        ("<referenceableParamGroupRef ref=\"y\"/>", "<referenceableParamGroupList count=\"1\"><referenceableParamGroup id=\"y\"><cvParam accession=\"MS:1000523\"/><cvParam accession=\"MS:1000515\" unitName=\"milli absorbance unit\"/></referenceableParamGroup></referenceableParamGroupList>")
    } else {
        ("<cvParam accession=\"MS:1000523\"/><cvParam accession=\"MS:1000515\" unitName=\"milli absorbance unit\"/>", "")
    };
    let t = "<binaryDataArray encodedLength=\"1\"><cvParam accession=\"MS:1000523\"/><cvParam accession=\"MS:1000595\"/>";
    let xml = format!("<mzML>{groups}<run><chromatogramList count=\"1\"><chromatogram index=\"0\" id=\"UV\" defaultArrayLength=\"2\"><binaryDataArrayList count=\"2\">{t}<binary>{}</binary></binaryDataArray><binaryDataArray encodedLength=\"1\">{head}<binary>{}</binary></binaryDataArray></binaryDataArrayList></chromatogram></chromatogramList></run></mzML>", b64(&[0.0, 1.0], true, false), b64(&[5.0, 6.0], true, false));
    if single { xml.replace('"', "'") } else { xml }.into_bytes()
}

#[test]
fn the_unit_of_a_trace_comes_from_a_group_or_single_quotes_too() {
    for (group, single) in [(false, false), (true, false), (false, true), (true, true)] {
        let mut m = mz(trace(group, single));
        let c = m.chromatograms(0).unwrap();
        assert_eq!(
            m.chromatogram_unit(&c[0]).unwrap(),
            "milli absorbance unit",
            "group={group} single={single}"
        );
    }
}
