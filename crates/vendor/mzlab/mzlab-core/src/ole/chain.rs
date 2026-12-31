//! The bytes of an OLE2 file: read at offsets, by sector and by chain. Every length is cut at the end of the file, and a chain at the sectors it can have.

use std::ops::Range;

use super::{u32_at, Entry, Ole, END};
use crate::error::Result;
use crate::idxread::ReadAt;

/// The bytes of the file, read at offsets (a `Vec<u8>` is one too).
pub(super) struct Src(
    pub(super) std::cell::RefCell<Box<dyn ReadAt>>,
    pub(super) u64,
);

impl Src {
    pub(super) fn len(&self) -> u64 {
        self.1
    }

    /// Up to `n` bytes at `off`, cut at the end of the file (a read that fails gives what a cut file would: nothing).
    #[inline(never)]
    pub(super) fn read(&self, off: u64, n: usize) -> Vec<u8> {
        let mut b = Vec::new();
        self.read_into(off, n, &mut b);
        b
    }

    /// `read` at the end of `out`; false when the file could not be read there.
    fn read_into(&self, off: u64, n: usize, out: &mut Vec<u8>) -> bool {
        let end = off.saturating_add(n as u64).min(self.1);
        let (had, len) = (
            out.len(),
            usize::try_from(end.saturating_sub(off)).unwrap_or(n),
        );
        out.resize(had + len, 0);
        let ok = len == 0
            || out
                .get_mut(had..)
                .is_some_and(|b| self.0.borrow_mut().read_at(off, b).is_ok());
        if !ok {
            out.truncate(had);
        }
        ok
    }
}

impl Ole {
    pub(super) fn sector(&self, sid: u32) -> Vec<u8> {
        let off = (sid as u64)
            .saturating_add(1)
            .saturating_mul(self.ss as u64);
        self.src.read(off, self.ss)
    }

    /// Notes a sector of a table that is not whole in the file.
    fn note_hole(&mut self, sid: u32) {
        let end = (u64::from(sid) + 2).saturating_mul(self.ss as u64);
        self.hole = self.hole.max(end);
    }

    /// A sector of the DIFAT or of the FAT. In a copy that may be `cut` the entries past the end are free ones: a chain that comes to them stops.
    pub(super) fn table_sector(&mut self, sid: u32, cut: bool) -> Vec<u8> {
        let mut b = self.sector(sid);
        if cut && b.len() < self.ss {
            self.note_hole(sid);
            b.truncate(b.len() / 4 * 4);
            b.resize(self.ss, 0xFF);
        }
        b
    }

    /// The directory from `start`. A sector past the end of the file is a sector of empty entries, so that the entries after it keep their numbers.
    pub(super) fn dir_bytes(&mut self, start: u32, cap: usize, cut: bool) -> Vec<u8> {
        let (mut out, mut sid) = (Vec::new(), start);
        let mut left = self.fat.len().min(self.len() / self.ss) + 1;
        while sid < END && out.len() < cap && left > 0 {
            let mut b = self.sector(sid);
            if b.len() < self.ss {
                // the last sector of a whole file may lack its padding
                if cut || b.is_empty() {
                    self.note_hole(sid);
                }
                b.truncate(b.len() / 128 * 128);
                if out.is_empty() && b.is_empty() {
                    break; // no root entry: nothing leads to the others
                }
                b.resize(self.ss, 0);
            }
            out.extend_from_slice(&b);
            sid = self.fat.get(sid as usize).copied().unwrap_or(END);
            left -= 1;
        }
        out
    }

    pub(super) fn len(&self) -> usize {
        usize::try_from(self.src.len()).unwrap_or(usize::MAX)
    }

    /// The sectors of the chain from `start`, up to `cap` bytes: a chain is at most as long as the file has sectors, so a loop ends after one pass.
    /// The first sector past the end of a copy cut short ends the bytes: the sectors after it would take its place.
    pub(super) fn chain_bytes(&self, start: u32, cap: usize) -> Vec<u8> {
        self.follow(start, cap, None)
    }

    /// `chain_bytes` of a table whose parts are found by their place (the mini stream, the mini FAT): the bytes past the end of the file are `fill`, so that
    /// what comes after them keeps its place, and the ranges they take among the first `used` bytes are given too.
    pub(super) fn chain_padded(&mut self, start: u32, cap: usize, used: usize, fill: u8) -> Padded {
        let mut holes = Vec::new();
        let out = self.follow(start, cap, Some((fill, &mut holes)));
        holes.retain(|h: &Hole| h.bytes.start < used);
        for h in &holes {
            self.hole = self.hole.max(h.end);
        }
        (out, holes.into_iter().map(|h| h.bytes).collect())
    }

    /// The mini stream and its FAT, from the root entry and the first sector of the mini FAT.
    pub(super) fn load_mini(&mut self, root: &Entry, mfat0: u32, held: usize) -> Result<()> {
        // the bytes the mini stream uses of its last sector; damage that writes 0 there does not hide a cut
        let size = match root.size as usize {
            0 => usize::MAX,
            n => n,
        };
        if root.start < END {
            (self.ministream, self.mini_holes) = self.chain_padded(root.start, held, size, 0);
        }
        if mfat0 < END {
            // an entry past the end is a free one: the chain that comes to it stops
            let used = size.div_ceil(self.mss).saturating_mul(4);
            let (raw, _) = self.chain_padded(mfat0, held, used, 0xFF);
            self.minifat = (0..raw.len() / 4)
                .map(|i| u32_at(&raw, 4 * i))
                .collect::<Result<_>>()?;
        }
        Ok(())
    }

    /// Sectors that follow each other in the file are read together: a writer lays a long stream in few such runs.
    fn follow(&self, start: u32, cap: usize, mut pad: Option<(u8, &mut Vec<Hole>)>) -> Vec<u8> {
        let (mut out, mut sid, mut left) = (
            Vec::new(),
            start,
            self.fat.len().min(self.len() / self.ss) + 1,
        );
        while sid < END && out.len() < cap && left > 0 {
            let most = left.min((cap - out.len()).div_ceil(self.ss));
            let (mut n, mut next) = (0usize, sid);
            while n < most && u64::from(next) == u64::from(sid) + n as u64 {
                n += 1;
                next = self.fat.get(next as usize).copied().unwrap_or(END);
            }
            let at = |k: usize| (u64::from(sid) + 1 + k as u64).saturating_mul(self.ss as u64);
            let (past, had) = (at(n) > self.src.len(), out.len());
            if !self.src.read_into(at(0), n * self.ss, &mut out) {
                // a part of the disk that does not read costs its own sectors only
                (0..n).for_each(|k| {
                    self.src.read_into(at(k), self.ss, &mut out);
                });
            }
            match &mut pad {
                Some((fill, holes)) if past => {
                    let (got, whole) = (out.len(), had + n * self.ss);
                    out.resize(whole, *fill);
                    holes.push(Hole {
                        bytes: got..whole,
                        end: at(n),
                    });
                }
                _ if past => break,
                _ => {}
            }
            (sid, left) = (next, left - n);
        }
        out
    }
}

/// Bytes of a chain that lie past the end of the file, and where the last of their sectors ends.
struct Hole {
    bytes: Range<usize>,
    end: u64,
}

/// The bytes of a chain and the ranges of them the file does not hold.
pub(super) type Padded = (Vec<u8>, Vec<Range<usize>>);
