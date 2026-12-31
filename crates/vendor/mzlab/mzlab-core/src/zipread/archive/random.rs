//! A packed file of an archive read at any offset (the Thermo `.raw` inside a `.cmbx`), without its bytes in memory: one pass keeps the state of the inflate at
//! regular places (`Mark`), and a read starts again from the last one before it.

use miniz_oxide::inflate::stream::{inflate, InflateState};
use miniz_oxide::{DataFormat, MZError, MZFlush, MZStatus};

use super::Shared;
use crate::error::Result;
use crate::idxread::ReadAt;
use crate::readat::read_error;
use crate::zip::Crc32;

/// Bytes unpacked at a time.
const PIECE: usize = 1 << 16;
/// Packed bytes asked for at a time.
const INPUT: usize = 1 << 16;
/// Pieces kept: a scan reads its points and its trailer, far from each other in the file.
const KEPT: usize = 32;
/// Pieces between two marks, at least: a mark takes 43 kB.
const APART: u64 = 16;
/// Marks of a big file, at most.
const MARKS: u64 = 128;

/// A file stored as it is, or the packed bytes of another.
pub(super) struct Stored {
    pub(super) src: Shared,
    pub(super) start: u64,
    pub(super) len: u64,
}

impl ReadAt for Stored {
    fn read_at(&mut self, off: u64, buf: &mut [u8]) -> Result<()> {
        let end = off.checked_add(buf.len() as u64);
        if end.is_none_or(|e| e > self.len) {
            return Err(read_error(off, buf.len()));
        }
        self.src.borrow_mut().read_at(self.start + off, buf)
    }
}

/// The inflate just before piece `piece`, with `taken` packed bytes read.
#[derive(Clone)]
struct Mark {
    piece: u64,
    taken: u64,
    state: Box<InflateState>,
}

pub(super) struct Packed {
    src: Stored,
    /// Bytes unpacked: fewer than declared in a cut or damaged copy.
    pub(super) size: u64,
    marks: Vec<Mark>,
    now: Mark,
    /// The packed bytes read last, and where they start.
    input: (u64, Vec<u8>),
    /// The pieces read last, the newest at the end.
    kept: Vec<(u64, Vec<u8>)>,
}

impl Packed {
    /// Unpacks the file once. `size` and `crc` are those declared; the answer says whether the file is what they say.
    pub(super) fn open(src: Stored, size: u64, crc: u32) -> Result<(Packed, bool)> {
        let now = Mark {
            piece: 0,
            taken: 0,
            state: InflateState::new_boxed(DataFormat::Raw),
        };
        let mut p = Packed {
            src,
            size: 0,
            marks: Vec::new(),
            now,
            input: (0, Vec::new()),
            kept: Vec::new(),
        };
        let apart = APART.max(size / PIECE as u64 / MARKS);
        let mut sum = Crc32::new();
        let mut out = vec![0; PIECE];
        // no more than declared: a small file can unpack without end
        while p.size < size {
            if p.now.piece.is_multiple_of(apart) {
                p.marks.push(p.now.clone());
            }
            let n = p.unpack(&mut out)?;
            sum.update(&out[..n]);
            p.size += n as u64;
            if n < PIECE {
                break;
            }
        }
        let whole = p.size == size && sum.value() == crc;
        p.size = p.size.min(size);
        Ok((p, whole))
    }

    /// Unpacks the next piece in `out`; fewer bytes than asked at the end of the file or at its damage.
    fn unpack(&mut self, out: &mut [u8]) -> Result<usize> {
        let mut n = 0;
        while n < out.len() {
            let skip = self.now.taken.wrapping_sub(self.input.0) as usize;
            if skip >= self.input.1.len() {
                let left = self.src.len - self.now.taken;
                self.input = (self.now.taken, vec![0; left.min(INPUT as u64) as usize]);
                self.src.read_at(self.now.taken, &mut self.input.1)?;
            }
            let skip = (self.now.taken - self.input.0) as usize;
            let given = &self.input.1[skip..];
            let r = inflate(&mut self.now.state, given, &mut out[n..], MZFlush::None);
            self.now.taken += r.bytes_consumed as u64;
            n += r.bytes_written;
            let moved = r.bytes_consumed + r.bytes_written > 0;
            match r.status {
                Ok(MZStatus::Ok) | Err(MZError::Buf) if moved => {}
                _ => break,
            }
        }
        self.now.piece += 1;
        Ok(n)
    }

    /// Piece `k`, from those kept or unpacked.
    fn piece(&mut self, k: u64) -> Result<&[u8]> {
        if let Some(i) = self.kept.iter().position(|p| p.0 == k) {
            let p = self.kept.remove(i);
            self.kept.push(p);
        } else {
            let mark = self.marks.iter().rev().find(|m| m.piece <= k);
            if let Some(m) = mark.filter(|m| self.now.piece > k || m.piece > self.now.piece) {
                self.now = m.clone();
            }
            // the oldest piece gives its room
            let old = (self.kept.len() >= KEPT).then(|| self.kept.remove(0).1);
            let mut out = old.unwrap_or_default();
            out.resize(PIECE, 0);
            while self.now.piece < k {
                self.unpack(&mut out)?;
            }
            let n = self.unpack(&mut out)?;
            out.truncate(n);
            self.kept.push((k, out));
        }
        Ok(self.kept.last().map_or(&[], |p| &p.1))
    }
}

impl ReadAt for Packed {
    fn read_at(&mut self, off: u64, buf: &mut [u8]) -> Result<()> {
        let short = read_error(off, buf.len());
        let end = off.checked_add(buf.len() as u64);
        if end.is_none_or(|e| e > self.size) {
            return Err(short);
        }
        let mut done = 0;
        while done < buf.len() {
            let at = off + done as u64;
            let from = (at % PIECE as u64) as usize;
            let bytes = self.piece(at / PIECE as u64)?.get(from..);
            let bytes = bytes.filter(|b| !b.is_empty());
            let bytes = bytes.ok_or_else(|| short.clone())?;
            let n = bytes.len().min(buf.len() - done);
            buf[done..done + n].copy_from_slice(&bytes[..n]);
            done += n;
        }
        Ok(())
    }
}

#[cfg(test)]
#[path = "random_tests.rs"]
mod tests;
