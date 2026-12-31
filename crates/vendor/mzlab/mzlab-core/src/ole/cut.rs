//! How long an OLE2 file must be for its header to point inside it: the test for a copy cut before `Ole::open` can follow its directory.

use std::collections::HashSet;

use super::{u16_at, u32_at, Ole, END};
use crate::idxread::ReadAt;

const HEADER: u64 = 512;

impl Ole {
    /// The bytes the header of an OLE2 file `data` points into (its directory, mini FAT, DIFAT chain and every FAT sector the header and the DIFAT list),
    /// when they lie past its end: a copy cut before `open` can follow its directory. `None` for a file without the OLE2 magic or whose header sectors are
    /// all there. A file with the magic but shorter than its header is cut too. The DIFAT walk is bounded as in `open`: by the DIFAT count, by the sectors
    /// the file holds and by never visiting a sector twice, so a hostile header costs one linear pass.
    pub fn header_cut(data: &[u8]) -> Option<u64> {
        let mut get = |off: u64, buf: &mut [u8]| {
            let at = usize::try_from(off).ok()?;
            buf.copy_from_slice(data.get(at..at.checked_add(buf.len())?)?);
            Some(())
        };
        needed(data.len() as u64, &mut get)
    }

    /// `header_cut` of a file of `len` bytes read at offsets: only its header and its DIFAT sectors are read.
    pub fn header_cut_at(src: &mut dyn ReadAt, len: u64) -> Option<u64> {
        let mut get = |off: u64, buf: &mut [u8]| {
            let end = off.checked_add(buf.len() as u64)?;
            (end <= len).then(|| src.read_at(off, buf).ok()).flatten()
        };
        needed(len, &mut get)
    }
}

/// `get` fills the buffer with the bytes at an offset, `None` when they are not all there.
fn needed(len: u64, get: &mut dyn FnMut(u64, &mut [u8]) -> Option<()>) -> Option<u64> {
    let mut head = vec![0u8; len.min(HEADER) as usize];
    get(0, &mut head)?;
    if head.get(..8) != Some(&[0xD0, 0xCF, 0x11, 0xE0, 0xA1, 0xB1, 0x1A, 0xE1][..]) {
        return None;
    }
    let Ok(shift) = u16_at(&head, 0x1E) else {
        return Some(HEADER);
    };
    let ss: usize = match shift {
        9 => 512,
        12 => 4096,
        _ => return None,
    };
    // the header sector itself: its 109 FAT slots end at 0x200, so a shorter file lacks part of what it points to
    if len < HEADER {
        return Some(HEADER);
    }
    let word = |o: usize| u32_at(&head, o).ok();
    let (n_fat, n_dif) = (word(0x2C)? as usize, word(0x48)? as usize);
    let mut top = [0x30, 0x3C, 0x44]
        .into_iter()
        .filter_map(word)
        .filter(|&s| s < END)
        .max();
    let mut note = |sid: u32| {
        if sid < END {
            top = top.max(Some(sid));
        }
    };
    let mut left = n_fat; // FAT sectors still to list; `open` takes the first `n_fat` of the DIFAT in the same way
    for i in 0..left.min(109) {
        if let Some(sid) = word(0x4C + 4 * i) {
            note(sid);
        }
    }
    left = left.saturating_sub(109);
    let (mut s, mut visited, mut sec) = (word(0x44)?, HashSet::new(), vec![0u8; ss]);
    for _ in 0..(n_dif as u64).min(len / ss as u64) {
        if s >= END || left == 0 || !visited.insert(s) {
            break;
        }
        note(s);
        if get((u64::from(s) + 1) * ss as u64, &mut sec).is_none() {
            break; // the DIFAT sector is not all there: its own end is what is needed, and the entries after it are unknown
        }
        for i in 0..(ss / 4 - 1).min(left) {
            if let Ok(sid) = u32_at(&sec, 4 * i) {
                note(sid);
            }
        }
        left = left.saturating_sub(ss / 4 - 1);
        s = u32_at(&sec, ss - 4).unwrap_or(END);
    }
    let need = (u64::from(top?) + 2).saturating_mul(ss as u64);
    (need > len).then_some(need)
}
