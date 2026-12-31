//! The packed records of `MSScan.bin` and `IMSFrame.bin`, read by the names their xsd declares.

use std::collections::HashMap;

use super::super::lcprofile::bad;
use super::super::scan::{elements, int_of, real_of, strip_comments, Field, Kind};
use crate::error::Result;

/// The bytes at the start of a file that hold the place of its first record.
pub(super) const HEAD: usize = 92;

/// The packed record an xsd declares.
pub(super) struct Row {
    fields: HashMap<String, Field>,
    pub(super) len: usize,
}

impl Row {
    pub(super) fn from_xsd(xsd: &[u8], of: &str, need: &[&str]) -> Result<Row> {
        let clean = strip_comments(&String::from_utf8_lossy(xsd));
        let (mut fields, mut at) = (HashMap::new(), 0);
        for (name, ty) in elements(&clean, of)? {
            let kind = Kind::of_xsd(&ty)
                .ok_or_else(|| bad(format!("{of}: field {name} has the unknown type {ty}")))?;
            let size = kind.size();
            fields.insert(name.clone(), Field { name, kind, at });
            at += size;
        }
        match need.iter().find(|n| !fields.contains_key(**n)) {
            Some(n) => Err(bad(format!("{of} has no {n}"))),
            None => Ok(Row { fields, len: at }),
        }
    }

    pub(super) fn int(&self, r: &[u8], name: &str) -> Option<i64> {
        int_of(r, self.fields.get(name)?)
    }

    /// A number the file sets: the instrument writes NaN for the ones it does not know.
    pub(super) fn real(&self, r: &[u8], name: &str) -> Option<f64> {
        real_of(r, self.fields.get(name)?).filter(|v| v.is_finite())
    }

    /// The offset of the profile block of a scan record, its bytes and its points; `None` for a bin without one.
    pub(super) fn block(&self, r: &[u8]) -> Option<(u64, u32, u32)> {
        let n = |k| self.int(r, k).filter(|v| *v > 0);
        Some((
            n("MsProfOffset")? as u64,
            u32::try_from(n("MsProfByteCount")?).ok()?,
            u32::try_from(n("MsProfPointCount")?).ok()?,
        ))
    }
}

/// The start the header of a file gives for its records.
pub(super) fn start(b: &[u8], at: usize, name: &str) -> Result<u64> {
    b.get(at..at + 4)
        .map(|v| i32::from_le_bytes([v[0], v[1], v[2], v[3]]))
        .filter(|v| *v >= HEAD as i32 - 16)
        .map(|v| v as u64)
        .ok_or_else(|| bad(format!("{name}: no place of the first record")))
}
