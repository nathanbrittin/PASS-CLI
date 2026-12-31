//! Arrays an mzML keeps outside its XML, put back inline: shared by mzMLb (`hdf5/mzmlb.rs`, the arrays are HDF5 datasets) and imzML (`imzml.rs`, the
//! arrays are in the `.ibd`). Both work on the bytes of ONE spectrum or chromatogram, so the file is never expanded as a whole.
use mzlab_core::error::Result;

/// The type terms of an array: the accession and its name.
pub(crate) const PRECISION: [(&str, &str); 4] = [
    ("MS:1000521", "32-bit float"),
    ("MS:1000523", "64-bit float"),
    ("MS:1000519", "32-bit integer"),
    ("MS:1000522", "64-bit integer"),
];
pub(crate) const ZLIB: &str = "MS:1000574";
pub(crate) const NO_COMPRESSION: &str = "MS:1000576";

/// `xml` with each `<binaryDataArray>` that names the term `external` replaced by what `array` gives for it.
pub(crate) fn each_array(
    xml: Vec<u8>,
    external: &str,
    mut array: impl FnMut(&str) -> Result<String>,
) -> Result<Vec<u8>> {
    let Ok(s) = std::str::from_utf8(&xml) else {
        return Ok(xml);
    };
    if !s.contains(external) {
        return Ok(xml);
    }
    const TAG: &str = "</binaryDataArray>";
    let mut out = String::with_capacity(s.len());
    let mut at = 0usize;
    while let Some(rel) = s[at..].find("<binaryDataArray") {
        let a = at + rel;
        // `<binaryDataArrayList` is not an array
        if !s
            .as_bytes()
            .get(a + 16)
            .is_some_and(|b| b.is_ascii_whitespace() || *b == b'>')
        {
            out.push_str(&s[at..a + 1]);
            at = a + 1;
            continue;
        }
        let Some(end) = s[a..].find(TAG).map(|e| a + e + TAG.len()) else {
            break;
        };
        out.push_str(&s[at..a]);
        if s[a..end].contains(external) {
            out.push_str(&array(&s[a..end])?);
        } else {
            out.push_str(&s[a..end]);
        }
        at = end;
    }
    out.push_str(&s[at..]);
    Ok(out.into_bytes())
}

/// The array `block` with the type `precision` and no compression said before its data.
pub(crate) fn with_type(mut block: String, precision: (&str, &str)) -> String {
    let terms = format!(
        "<cvParam cvRef=\"MS\" accession=\"{}\" name=\"{}\" value=\"\"/><cvParam cvRef=\"MS\" accession=\"{NO_COMPRESSION}\" name=\"no compression\" value=\"\"/>",
        precision.0, precision.1
    );
    let at = binary(&block)
        .or_else(|| block.rfind("</binaryDataArray>"))
        .unwrap_or(block.len());
    block.insert_str(at, &terms);
    block
}

/// Where the `<binary>` element of `block` starts, also written `<binary/>` or `<binary />`.
fn binary(block: &str) -> Option<usize> {
    let mut at = 0usize;
    while let Some(i) = block[at..].find("<binary").map(|i| at + i) {
        match block.as_bytes().get(i + 7) {
            Some(b'>' | b'/' | b' ' | b'\t' | b'\r' | b'\n') => return Some(i),
            _ => at = i + 7,
        }
    }
    None
}

/// The array `block` with `bytes` as its data, in base64.
pub(crate) fn with_data(mut block: String, bytes: &[u8]) -> String {
    use base64::Engine;
    let text = format!(
        "<binary>{}</binary>",
        base64::engine::general_purpose::STANDARD.encode(bytes)
    );
    match binary(&block) {
        Some(i) => {
            let tag = block[i..].find('>').map_or(block.len(), |e| i + e + 1);
            let end = if block[i..tag].ends_with("/>") {
                tag
            } else {
                block[tag..]
                    .find("</binary>")
                    .map_or(block.len(), |e| tag + e + "</binary>".len())
            };
            block.replace_range(i..end, &text);
        }
        None => {
            let i = block.rfind("</binaryDataArray>").unwrap_or(block.len());
            block.insert_str(i, &text);
        }
    }
    block
}

/// The `value` of the cvParam with accession `acc` in `block`.
pub(crate) fn cv_value(block: &str, acc: &str) -> Option<String> {
    let at = block.find(&format!("accession=\"{acc}\""))?;
    let start = block[..at].rfind("<cvParam")?;
    let tag = &block[start..start + block[start..].find('>')? + 1];
    let v = tag.find(" value=\"")? + " value=\"".len();
    Some(tag[v..v + tag[v..].find('"')?].to_string())
}

/// `block` without the cvParam with accession `acc` (all its occurrences).
pub(crate) fn drop_term(block: &str, acc: &str) -> String {
    let key = format!("accession=\"{acc}\"");
    let mut out = block.to_string();
    while let Some(at) = out.find(&key) {
        let Some(start) = out[..at].rfind("<cvParam") else {
            break;
        };
        let Some(e) = out[start..].find('>') else {
            break;
        };
        out.replace_range(start..start + e + 1, "");
    }
    out
}
