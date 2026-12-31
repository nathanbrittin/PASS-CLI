//! MS-Numpress arrays of one spectrum or chromatogram (the bytes of one `<spectrum>`/`<chromatogram>` element) rewritten as plain 64-bit arrays,
//! so that the engine's mzML parser (`mzml::parse`, `Mzml::chromatogram`), which does not know numpress, reads them unchanged.

use std::borrow::Cow;

use mzlab_core::error::{Error, Result};
use mzlab_core::idxread::ReadAt;
use mzlab_core::numarray::ZSTD_ACCESSIONS;
use mzlab_core::numpress;
use mzlab_core::numpress::ACCESSIONS;
use mzlab_core::readers::Limits;
use mzlab_core::scantable::Row;

/// The cvParams of an array that say how it is stored: they are replaced by "64-bit float" and "no compression".
const SHAPE: [&str; 6] = [
    "MS:1000574",
    "MS:1000521",
    "MS:1000523",
    "MS:1000576",
    "MS:1000519",
    "MS:1000522",
];

const CLOSE: &str = "</cvParam>";

#[inline(never)]
fn attribute<'a>(tag: &'a str, key: &str) -> Option<&'a str> {
    let (_, value) = tag.split_once(key)?;
    Some(value.split_once('"')?.0)
}

#[inline(never)]
fn error(why: &str) -> Error {
    Error::new("err.file.xml").with("detail", why)
}

/// The terms of the group `id` in the file header `head` (empty when there is none).
fn group<'a>(head: &'a str, id: &str) -> &'a str {
    let mut rest = head;
    while let Some(i) = rest.find("<referenceableParamGroup ") {
        rest = &rest[i + 1..];
        let Some(e) = rest.find('>') else { break };
        if attribute(&rest[..e], " id=\"") == Some(id) && !rest[..e].ends_with('/') {
            let body = &rest[e + 1..];
            return body
                .find("</referenceableParamGroup>")
                .map_or("", |n| &body[..n]);
        }
    }
    ""
}

/// Arrays kept outside the XML (the datasets of an mzMLb, the `.ibd` of an imzML): `fill` gives the fragment of one spectrum or chromatogram its arrays inline, as plain base64.
pub trait Externals {
    fn fill(&mut self, xml: Vec<u8>) -> Result<Vec<u8>>;
    /// How many members of the archive are missing or damaged, and the cause (`Losses::with_members`).
    fn damaged(&self) -> (usize, &'static str) {
        (0, "")
    }
    /// What the file says of the run that the mzML written has no other place for (`Header::run_params`).
    fn run_params(&self) -> Vec<(String, String)> {
        Vec::new()
    }
    /// Takes out of `rows` the spectra whose arrays are past the end of the file that holds them; true when that file is cut.
    fn leave_out(&mut self, _xml: &mut dyn ReadAt, _rows: &mut Vec<Row>) -> Result<bool> {
        Ok(false)
    }
}

/// `xml` with each `referenceableParamGroupRef` replaced by the terms of its group in `head`, where it stands (as `spechead` replays it; an unknown one adds nothing).
pub fn expand(xml: Vec<u8>, head: &str) -> Vec<u8> {
    const REF: &str = "<referenceableParamGroupRef";
    let Ok(s) = std::str::from_utf8(&xml) else {
        return xml;
    };
    if !s.contains(REF) {
        return xml;
    }
    let mut out = String::with_capacity(s.len());
    let mut rest = s;
    while let Some(i) = rest.find(REF) {
        out.push_str(&rest[..i]);
        rest = &rest[i + REF.len()..];
        let e = rest.find('>').map_or(rest.len(), |e| e + 1);
        out.push_str(group(head, attribute(&rest[..e], " ref=\"").unwrap_or("")));
        rest = &rest[e..];
    }
    out.push_str(rest);
    out.into_bytes()
}

/// `xml` with every numpress array decoded and written as a plain 64-bit one (borrowed when it has none).
pub fn rewrite<'a>(xml: &'a [u8], limits: &Limits) -> Result<Cow<'a, [u8]>> {
    let Ok(s) = std::str::from_utf8(xml) else {
        return Ok(Cow::Borrowed(xml));
    };
    if !ACCESSIONS
        .iter()
        .chain(&ZSTD_ACCESSIONS)
        .any(|a| s.contains(a))
    {
        return Ok(Cow::Borrowed(xml));
    }
    let expected = attribute(s, " defaultArrayLength=\"")
        .and_then(|v| v.parse::<usize>().ok())
        .unwrap_or(0);
    let mut out = String::with_capacity(s.len());
    let mut da = 0usize;
    while let Some(rel) = s[da..].find("<binaryDataArray") {
        let a = da + rel;
        let after = s.as_bytes().get(a + "<binaryDataArray".len()).copied();
        if !matches!(after, Some(b' ' | b'>' | b'\n' | b'\r' | b'\t')) {
            // `<binaryDataArrayList`
            out.push_str(&s[da..a + 1]);
            da = a + 1;
            continue;
        }
        let fine = s[a..]
            .find("</binaryDataArray>")
            .map(|e| a + e + "</binaryDataArray>".len())
            .ok_or_else(|| error("unclosed binaryDataArray"))?;
        out.push_str(&s[da..a]);
        out.push_str(&block(&s[a..fine], expected, limits)?);
        da = fine;
    }
    out.push_str(&s[da..]);
    Ok(Cow::Owned(out.into_bytes()))
}

/// One `<binaryDataArray>`; unchanged when it is not numpress. Its own `arrayLength`, when it has one, overrides the `defaultArrayLength` of the spectrum.
fn block<'a>(b: &'a str, expected: usize, limits: &Limits) -> Result<Cow<'a, str>> {
    let expected = b
        .find('>')
        .and_then(|e| attribute(&b[..e], " arrayLength=\""))
        .and_then(|v| v.parse::<usize>().ok())
        .unwrap_or(expected);
    // the cvParams of the array: (start, end, accession)
    let mut cv: Vec<(usize, usize, &str)> = Vec::new();
    let mut da = 0usize;
    while let Some(rel) = b[da..].find("<cvParam") {
        let a = da + rel;
        let mut fine = a + b[a..].find('>').ok_or_else(|| error("unclosed cvParam"))? + 1;
        // a damaged term with no end of its own would run into the array that follows it
        if b[a + 1..fine].contains('<') {
            return Err(error("unclosed cvParam"));
        }
        let acc = attribute(&b[a..fine], " accession=\"").unwrap_or("");
        // some writers close the term with a tag of its own: it goes with the term
        if !b[a..fine].ends_with("/>") {
            let rest = b[fine..].trim_start();
            if rest.starts_with(CLOSE) {
                fine = b.len() - rest.len() + CLOSE.len();
            }
        }
        cv.push((a, fine, acc));
        da = fine;
    }
    if let Some((_, _, acc)) = cv.iter().find(|(_, _, a)| ZSTD_ACCESSIONS.contains(a)) {
        return zstd_block(b, &cv, acc, expected, limits);
    }
    let Some((np, z)) = cv
        .iter()
        .find_map(|(_, _, acc)| numpress::of_accession(acc))
    else {
        return Ok(Cow::Borrowed(b));
    };
    let zlib = z || cv.iter().any(|(_, _, acc)| *acc == "MS:1000574");
    let (text, bin_a, bin_f) = match b.find("<binary>") {
        Some(i) => {
            let f = b[i..]
                .find("</binary>")
                .ok_or_else(|| error("unclosed binary"))?;
            (
                &b[i + "<binary>".len()..i + f],
                i,
                i + f + "</binary>".len(),
            )
        }
        None => match b.find("<binary/>") {
            Some(i) => ("", i, i + "<binary/>".len()),
            None => return Ok(Cow::Borrowed(b)),
        },
    };
    let values = numpress::decode_text(np, zlib, text, expected)?;
    if (values.len() as u64).saturating_mul(8) > limits.byte {
        return Err(Error::fixed_limit("numpress array", limits.byte));
    }
    Ok(Cow::Owned(swap_compression(
        b,
        &cv,
        bin_a,
        bin_f,
        &numpress::plain_base64(&values),
        true,
    )))
}

/// Undo the byte transform after zstd, preserving the original number type.
fn zstd_block<'a>(
    b: &'a str,
    cv: &[(usize, usize, &str)],
    acc: &str,
    expected: usize,
    limits: &Limits,
) -> Result<Cow<'a, str>> {
    let dictionary_coded = acc == "MS:1003782";
    let shuffled = acc == "MS:1003781";
    crate::zstd_array::term(acc)?;
    let Some(i) = b.find("<binary>") else {
        if expected != 0 && (shuffled || dictionary_coded) {
            return Err(error("missing shuffled array"));
        }
        // `<binary/>` or none: an empty array, only the compression term goes
        return Ok(Cow::Owned(swap_compression(b, cv, 0, 0, "", false)));
    };
    let f = b[i..]
        .find("</binary>")
        .ok_or_else(|| error("unclosed binary"))?;
    let text = &b[i + "<binary>".len()..i + f];
    let bin_f = i + f + "</binary>".len();
    let width = cv
        .iter()
        .find_map(|(_, _, a)| mzlab_core::numarray::Num::of_accession(a))
        .map_or(8, |n| n.width());
    // no points declared and no text: an empty array, with no zstd frame to open
    if expected == 0 && text.trim().is_empty() {
        return Ok(Cow::Owned(swap_compression(b, cv, i, bin_f, "", false)));
    }
    let packed = base64::Engine::decode(
        &mzlab_core::numarray::BASE64,
        text.split_ascii_whitespace().collect::<String>(),
    )
    .map_err(|e| Error::new("err.file.base64").with("detail", e))?;
    let raw = crate::zstd_array::values(&packed, acc, width, expected, limits.byte)?;
    let plain = base64::Engine::encode(&base64::engine::general_purpose::STANDARD, &raw);
    Ok(Cow::Owned(swap_compression(b, cv, i, bin_f, &plain, false)))
}

/// Numpress becomes f64. Zstd retains the declared number type.
#[inline(never)]
fn swap_compression(
    b: &str,
    cv: &[(usize, usize, &str)],
    bin_a: usize,
    bin_f: usize,
    plain: &str,
    as_float: bool,
) -> String {
    const PLAIN: &str =
        r#"<cvParam cvRef="MS" accession="MS:1000576" name="no compression" value=""/>"#;
    let mut out = String::with_capacity(b.len() + plain.len());
    let mut da = 0usize;
    for (a, f, acc) in cv {
        if bin_f != 0 && *a >= bin_a {
            break;
        }
        let replace = if as_float {
            ACCESSIONS.contains(acc) || SHAPE.contains(acc)
        } else {
            ZSTD_ACCESSIONS.contains(acc)
        };
        if replace {
            out.push_str(&b[da..*a]);
            if !as_float {
                out.push_str(PLAIN);
            }
            da = *f;
        }
    }
    if bin_f == 0 {
        out.push_str(&b[da..]);
    } else {
        out.push_str(&b[da..bin_a]);
        if as_float {
            out.push_str(
                r#"<cvParam cvRef="MS" accession="MS:1000523" name="64-bit float" value=""/>"#,
            );
            out.push_str(PLAIN);
        }
        out.push_str("<binary>");
        out.push_str(plain);
        out.push_str("</binary>");
        out.push_str(&b[bin_f..]);
    }
    out
}

/// The `<mzML ...>` start tag of a header when it names a `version` (the drafts before 1.0 have big-endian arrays); empty otherwise.
pub(super) fn root_tag(head: &str) -> &str {
    head.find("<mzML")
        .and_then(|a| head[a..].find('>').map(|e| &head[a..a + e + 1]))
        .filter(|t| t.contains("version="))
        .unwrap_or("")
}

#[cfg(test)]
#[path = "np_rewrite_tests.rs"]
mod tests;

#[cfg(test)]
mod crafted {
    use super::*;

    #[test]
    fn a_multibyte_character_before_the_length_attribute_is_no_panic() {
        let xml =
            "<spectrum é defaultArrayLength=\"3\"><cvParam accession=\"MS:1002312\"/></spectrum>";
        let _ = rewrite(xml.as_bytes(), &Limits::sito());
    }

    #[test]
    fn a_term_that_runs_into_the_array_is_an_error() {
        for acc in ["MS:1002312", "MS:1003780"] {
            let xml = format!("<spectrum defaultArrayLength=\"3\"><binaryDataArray><cvParam accession=\"{acc}\" name=\"<binary>AAAA</binary></binaryDataArray></spectrum>");
            let e = rewrite(xml.as_bytes(), &Limits::sito()).unwrap_err();
            assert_eq!(e.key, "err.file.xml", "{acc}");
        }
    }
}
