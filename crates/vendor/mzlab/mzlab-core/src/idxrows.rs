//! The scan table of an index as the compact JSON rows its file holds, read again from the file: for a copy of the index whose rows change in a few
//! columns (`centroids::index`), and for a lean index (`Index::open_lean`) that needs its scan table after all (`load_scans`).

use crate::error::{Error, Result};
use crate::idxread::{u64_at, Head, Index, ReadAt, HEADER, READER_FLAG};
use crate::readat::index_bytes;

/// Whether the header is of an index of a vendor file (version 3 to 6 with `READER_FLAG`) or of an mzML (version 3 to 6); `None` for any other, older versions included.
pub(crate) fn nativo(h: &[u8]) -> Option<bool> {
    let w = |a: usize| {
        h.get(a..a + 4)
            .and_then(|b| b.try_into().ok())
            .map(u32::from_le_bytes)
    };
    match (w(8)?, w(12)?) {
        (3..=7, 0) => Some(false),
        (3..=7, READER_FLAG) => Some(true),
        _ => None,
    }
}

impl<R: ReadAt> Index<R> {
    /// The rows of the scan table (`SCAN_COLUMNS`), as the file has them.
    pub fn rows_bytes(&mut self) -> Result<Vec<u8>> {
        let mut h = [0u8; HEADER];
        index_bytes(&mut self.r, 0, &mut h)?;
        let size = u64_at(&h, 48);
        let head = Head::read(&mut self.r, size)?;
        Ok(head.rows.unwrap_or_default())
    }

    /// The scan table of an index opened lean (`Index::open_lean`), read and parsed now: the index is then what `open` would have given (a no-op when
    /// it holds its scan table). For the one file of the gap filling that is centroided, whose centroids are built from the scan rows.
    pub fn load_scans(&mut self) -> Result<()> {
        if !self.scans.is_empty() {
            return Ok(());
        }
        let bad = || Error::new("error.badIndex");
        let mut h = [0u8; HEADER];
        index_bytes(&mut self.r, 0, &mut h)?;
        let nat = nativo(&h).ok_or_else(bad)?;
        let head = Head::read(&mut self.r, u64_at(&h, 48))?;
        let rows = head.rows.unwrap_or_default();
        let scans = crate::scanrow::scans_of(&rows, nat)?;
        self.layout = crate::layout::Layout::of_index(&self.source, &scans);
        self.layout.seed(&self.run, nat).ok_or_else(bad)?;
        self.scans = std::sync::Arc::new(scans);
        Ok(())
    }
}
