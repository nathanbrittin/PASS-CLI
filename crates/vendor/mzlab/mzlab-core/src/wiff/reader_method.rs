//! The source of the method document of an injection (`WiffReader::method`).

use super::reader::WiffReader;
use crate::method::{Source, SrcFile};

/// `origine` of the document of injection `sample`.
pub(super) fn source(l: &WiffReader, sample: u32) -> Source {
    let file = |name: String, sha1: Option<String>, bytes: u64| SrcFile { name, sha1, bytes };
    Source {
        format: "sciex-wiff",
        files: vec![
            file(l.name.clone(), Some(l.ole.sha1_hex()), 0),
            file(format!("{}.scan", l.name), None, l.scan_len),
        ],
        sample: Some(sample),
    }
}
