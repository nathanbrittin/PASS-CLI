//! What an archive lacks: the members its index lists and it does not hold, and the ones whose bytes do not match the checksum of the ZIP.
//! The archive opens with the rest; `Reader::losses` counts these members and the `mzPeak note` of the run names them.
use std::cell::RefCell;

use mzlab_core::error::{Error, Result};
use mzlab_core::json::Value;
use mzlab_core::readers::{CHECKSUM, MEMBER_MISSING};

use super::container::Archive;
use super::NOT_THIS_FORMAT;

/// The table that lists the spectra: without it a file with arrays has no scans.
const SPECTRA: &str = "spectra_metadata.parquet";

pub struct Damage {
    missing: Vec<String>,
    damaged: Vec<String>,
    /// The first error of a damaged member that did not open.
    first: RefCell<Option<Error>>,
}

impl Damage {
    pub fn of(a: &Archive, index: &Value) -> Damage {
        let files = index.get("files").map_or(&[][..], Value::arr);
        let mut missing: Vec<String> = files
            .iter()
            .filter_map(|f| f.get("name").and_then(Value::str))
            .filter(|n| a.part(n).is_none())
            .map(String::from)
            .collect();
        let listed = files.iter().any(|f| {
            f.get("entity_type").and_then(Value::str) == Some("spectrum")
                && f.get("data_kind").and_then(Value::str) == Some("metadata")
        });
        let arrays = ["spectra_data.parquet", "spectra_peaks.parquet"];
        if !listed && a.part(SPECTRA).is_none() && arrays.iter().any(|n| a.part(n).is_some()) {
            missing.push(SPECTRA.into());
        }
        Damage {
            missing,
            damaged: a.damaged.clone(),
            first: RefCell::new(None),
        }
    }

    pub fn any(&self) -> bool {
        self.count().0 > 0
    }

    /// The members missing or damaged, and the cause: a missing one comes first.
    pub fn count(&self) -> (usize, &'static str) {
        let cause = match (self.missing.is_empty(), self.damaged.is_empty()) {
            (false, _) => MEMBER_MISSING,
            (true, false) => CHECKSUM,
            _ => "",
        };
        (self.missing.len() + self.damaged.len(), cause)
    }

    /// The text of the note, none for a whole archive.
    pub fn note(&self) -> Option<String> {
        let mut out = Vec::new();
        if !self.missing.is_empty() {
            out.push(format!("missing members: {}", self.missing.join(", ")));
        }
        if !self.damaged.is_empty() {
            out.push(format!(
                "members that do not match their checksum, some values may be wrong: {}",
                self.damaged.join(", ")
            ));
        }
        (!out.is_empty()).then(|| out.join("; "))
    }

    /// A member that does not open is left out when its checksum says that it is damaged; any other error stays an error.
    pub fn tolerate<T>(&self, name: &str, r: Result<Option<T>>) -> Result<Option<T>> {
        let hit = |n: &String| n == name || n.rsplit('/').next() == Some(name);
        match r {
            Err(e) if e.key == NOT_THIS_FORMAT && self.damaged.iter().any(hit) => {
                self.first.borrow_mut().get_or_insert(e);
                Ok(None)
            }
            r => r,
        }
    }

    /// The error of an archive of which nothing could be read.
    pub fn nothing_read(&self) -> Result<()> {
        self.first.borrow_mut().take().map_or(Ok(()), Err)
    }
}
