//! Checks that a Waters folder is not cut short: an IDX cut short (its whole rows are read), a DAT cut inside a scan, a `_FUNCTNS.INF` that lists fewer functions than the folder holds,
//! a `_HEADER.TXT` emptied or cut inside a calibration line. Each leaves the part out with its count of scans, never data read short; the folder is refused only when nothing else in it can be read.

use super::folder::Folder;
use super::idx;
use super::idx::Row;
use super::mend::skewed;
use mzlab_core::error::{Error, Result};

/// A copy cut short in the IDX or DAT of a function. `None`: rows read in the wrong variant, whose offsets go back or lie far past any DAT. Else the scans not whole
/// in a DAT cut short are emptied (neither the index nor the channels read them short), with their count, and whether the IDX is cut at a whole row (a DAT that goes
/// on for at least one more scan past the last row, or an empty IDX next to data): its whole rows are read, the scans past them are lost.
pub(super) fn cuts(
    rows: &mut [Row],
    larg: Option<u64>,
    ha_dat: bool,
    dat_len: u64,
    ha_idx: bool,
) -> Option<(usize, bool)> {
    let tail = match rows.last() {
        Some(r) => {
            let l = larg.map_or(0, |w| u64::from(r.count).saturating_mul(w));
            l > 0 && dat_len.saturating_sub(r.offset.saturating_add(l)) >= l
        }
        None => ha_idx && dat_len > 0,
    };
    if ha_dat && skewed(rows) {
        return None;
    }
    let mut cut = 0;
    if let Some(w) = larg {
        for r in rows.iter_mut().filter(|r| r.count > 0) {
            let fine = u64::from(r.count)
                .checked_mul(w)
                .and_then(|l| r.offset.checked_add(l));
            if fine.is_none_or(|f| f > dat_len) {
                r.count = 0;
                r.lost = true;
                cut += 1;
            }
        }
    }
    Some((cut, tail))
}

/// The functions past the end of a `_FUNCTNS.INF` cut short at a whole record (their IDX or DAT is in the folder), and the rows of their indexes: they have
/// no record to read them by, so they are left out and counted.
pub(super) fn unlisted(c: &mut Folder, n: usize) -> Result<(usize, usize)> {
    let (mut funs, mut rows) = (0, 0);
    for k in n + 1..1000 {
        let name = |e: &str| format!("_FUNC{k:03}.{e}");
        if c.search(&name("IDX")).is_none() && c.search(&name("DAT")).is_none() {
            break;
        }
        funs += 1;
        if let Some(b) = c.read_run(&name("IDX"))? {
            let dat = c.search(&name("DAT"));
            rows += idx::whole_rows(&b, dat.map_or(0, |i| c.fs.members[i].dim));
        }
    }
    Ok((funs, rows))
}

/// Whether `_HEADER.TXT` was emptied or cut mid-line (including before or inside a calibration line): the functions without a whole `Cal Function` line are then left out, never read with other m/z unsaid.
pub(super) fn header_cut(header: Option<&[u8]>) -> bool {
    header.is_some_and(|b| b.is_empty() || b.last() != Some(&b'\n'))
}

/// The error `key` about one `file` of the folder, with the folder name.
pub(super) fn in_file(c: &Folder, key: &'static str, file: &str) -> Error {
    Error::new(key).with("name", &c.name).with("file", file)
}
