//! The end of a copy of the right length that was not written to its end: an interrupted download or copy leaves zeros there.

use super::{Ole, END};
use crate::error::Result;
use crate::idxread::ReadAt;
use crate::readers::Limits;

/// The largest sector of the container: a whole file ends with a sector in use, so it never ends with so many zeros.
pub(super) const STEP: u64 = 4096;

/// Where the zeros at the end of a file of `len` bytes start; `len` when they are fewer than a sector (a whole file) or the end does not read.
pub fn written(src: &mut dyn ReadAt, len: u64) -> u64 {
    let end = zeros_from(src, len);
    if len - end < STEP {
        len
    } else {
        end
    }
}

/// `written` for any number of zeros.
fn zeros_from(src: &mut dyn ReadAt, len: u64) -> u64 {
    let (mut end, mut step) = (len, STEP);
    while end > 0 {
        let n = step.min(end);
        // never over 1 MiB
        let mut b = vec![0; usize::try_from(n).unwrap_or_default()];
        if src.read_at(end - n, &mut b).is_err() {
            return len;
        }
        if let Some(last) = b.iter().rposition(|&v| v != 0) {
            end = end - n + last as u64 + 1;
            break;
        }
        end -= n;
        step = (2 * step).min(1 << 20);
    }
    end
}

impl Ole {
    /// `open_at` of a copy that may not be written to its end: zeros over a sector of the FAT or of the directory, over the start of a stream or over the part of a stream that `full` says is written (its path, its last byte), are missing
    /// bytes, and the file ends with the sector before them. A whole file can hold zeros there too (the last samples of a detector that was off): these stay values.
    pub fn open_written(
        mut src: Box<dyn ReadAt>,
        len: u64,
        name: &str,
        limits: &Limits,
        full: impl Fn(&Ole) -> Vec<(String, usize)>,
    ) -> Result<Ole> {
        let end = zeros_from(&mut *src, len);
        if end == len {
            return Self::open_at(src, len, name, limits);
        }
        // the last sector with something in it is all there: the zeros after its last byte are its own
        let mut shift = [0; 2];
        let small = src.read_at(0x1E, &mut shift).is_ok() && shift == [9, 0];
        let up = end
            .next_multiple_of(if small { 512 } else { STEP })
            .min(len);
        let lost = Self::header_cut_at(&mut *src, up).is_some();
        let o = Self::open_at(src, up, name, limits)?;
        let lost = lost || o.hole > up || o.starts_past(end, &full(&o));
        let end = match (lost, up < len) {
            (false, false) => return Ok(o),
            (false, true) => len,
            (true, true) => up,
            // the zeros are all in the last sector
            (true, false) => end,
        };
        let mut o = Self::open_at(o.src.0.into_inner(), end, name, limits)?;
        o.blank = len - end;
        Ok(o)
    }

    /// Whether a stream starts at or after byte `end` of the file, or a part of a stream that `full` gives lies there.
    /// The sectors of a stream can be anywhere: zeros at the end of the file can be a hole in the middle of it.
    fn starts_past(&self, end: u64, full: &[(String, usize)]) -> bool {
        let root = self.dir.first();
        let mini = root.map_or(vec![], |r| self.places(&self.fat, r.start, usize::MAX));
        let past = |i: usize, at: usize| {
            let Some(e) = self.dir.get(i).filter(|e| e.size as usize > at) else {
                return false;
            };
            let own = i == 0 || e.size >= self.cutoff;
            let (table, unit) = if own {
                (&self.fat, self.ss)
            } else {
                (&self.minifat, self.mss)
            };
            let sids = self.places(table, e.start, at / unit);
            sids.iter().enumerate().any(|(k, &sid)| {
                let rest = if k == at / unit { at % unit } else { 0 };
                if own {
                    return self.offset(sid, rest) >= end;
                }
                let at = sid as usize * unit + rest;
                let sector = mini.get(at / self.ss);
                sector.is_some_and(|&s| self.offset(s, at % self.ss) >= end)
            })
        };
        past(0, 0)
            || self.streams.iter().any(|&(_, i)| past(i, 0))
            || full.iter().any(|(path, at)| {
                let stream = self.streams.iter().find(|(p, _)| p == path);
                stream.is_some_and(|&(_, i)| past(i, *at))
            })
    }

    /// The sectors of the chain that starts at `sid`, up to the one number `last`.
    fn places(&self, table: &[u32], mut sid: u32, last: usize) -> Vec<u32> {
        let mut sids = vec![];
        while sid < END && sids.len() <= last.min(table.len()) {
            sids.push(sid);
            sid = table.get(sid as usize).copied().unwrap_or(END);
        }
        sids
    }

    fn offset(&self, sid: u32, at: usize) -> u64 {
        (u64::from(sid) + 1) * self.ss as u64 + at as u64
    }
}
