//! A standalone Thermo instrument method (`.meth`): the same OLE2 container a `.raw` embeds (streams `LCQ Header`, `AuditData` and, per device, `Text`, `Data`,
//! `Comments`), as a whole file. The `.raw` decoders read its texts, so the `method/1` document has the same `ms`, `lc`, `detectors` and `autosampler`
//! sections as the method inside a `.raw`; what only a `.raw` holds (sample row, instrument block, scan trailer, logs) is absent, never guessed.

use super::*;
use crate::error::{Error, Result};
use crate::method::SrcFile;
use crate::ole::Ole;

/// Whether `bytes` start like an OLE2 container (a `.meth` is one from its first byte).
pub fn is_container(bytes: &[u8]) -> bool {
    bytes.starts_with(&ole_raw::SIGNATURE)
}

/// The `method/1` document of the `.meth` `bytes`. A container with no text stream, or a file that is not a container, is `err.file.notMeth`.
pub fn from_meth(bytes: Vec<u8>, name: &str, sha1: Option<String>) -> Result<String> {
    let size = bytes.len() as u64;
    let not = || Error::new("err.file.notMeth").with("name", name);
    if !is_container(&bytes) {
        return Err(not());
    }
    let ole = Ole::open(bytes, name, &crate::readers::Limits::held()).map_err(|_| not())?;
    let (streams, dropped) = ole_raw::streams_counted(&ole);
    let blocks: Vec<String> = streams.into_iter().map(|s| s.text).collect();
    if blocks.is_empty() {
        return Err(not());
    }
    let src = Source {
        format: "thermo-meth",
        files: vec![SrcFile {
            name: name.to_string(),
            sha1,
            bytes: size,
        }],
        sample: None,
    };
    Ok(document(&blocks, &src, dropped))
}

/// The sections that come from the texts alone, in the order of a `.raw` document.
fn document(blocks: &[String], src: &Source, dropped: usize) -> String {
    let by = |b: Block| blocks.iter().find(|t| script::classify(t) == b);
    let script_text = by(Block::Script).map(String::as_str).unwrap_or("");
    let pairs = script::script_pairs(script_text);
    let items = by(Block::Xml)
        .map(|x| script::xml_items(script::xml_of(x)))
        .unwrap_or_default();
    let (lc, _) = script::lc_of(script_text).map_or((None, None), |l| lc_sections(&l));
    let lc = lc.map(|v| lc_with_script_values(v, &pairs));
    let mut warn = Vec::new();
    let (exps, settings) = experiments_of(blocks, &items, &mut warn);
    // a method alone holds no spectra: nothing is missing
    warn.extend(block_warnings(blocks, Some(true)));
    if dropped > 0 {
        warn.push(obj(vec![
            ("key", Some(V::s("meta.notDecoded"))),
            (
                "place",
                Some(V::s(format!(
                    "{dropped} damaged or oversized text stream(s) left out"
                ))),
            ),
        ]));
    }
    let lock = lock::section_of_method(blocks);
    let doc = obj(vec![
        ("schema", Some(V::s(method::SCHEMA))),
        ("origin", method::origin(src, None)),
        ("ms", ms_of(None, exps, lock, settings::section(&settings))),
        ("lc", lc),
        ("detectors", detectors::section(blocks)),
        ("autosampler", sampler(&pairs)),
        ("raw", Some(V::Arr(raw_texts(blocks)))),
        (
            "warnings",
            Some(V::Arr(warn.into_iter().flatten().collect())),
        ),
    ]);
    doc.map_or_else(String::new, |d| d.json())
}

#[cfg(test)]
#[path = "meth_tests.rs"]
mod tests;

/// A small synthetic `.meth` for the tests of the readers that open it.
#[cfg(test)]
pub(crate) fn synthetic_for_tests() -> Vec<u8> {
    tests::meth(tests::TSQ)
}
