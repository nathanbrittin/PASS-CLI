//! Bytes at any place of one packed file of an archive, without holding the file: the state of the inflate is kept every few MB, and a read starts from the last one before it.

use super::super::entry::data_start;
use super::super::{Entry, DEFLATE, STEP};
use crate::error::Result;
use crate::idxread::ReadAt;
use miniz_oxide::inflate::stream::{inflate, InflateState};
use miniz_oxide::{DataFormat, MZError, MZFlush, MZStatus};

/// Bytes between two states kept, at least, and how many of them (about 43 kB each) at most.
const EVERY: u64 = 4 << 20;
const MARKS: u64 = 64;
/// Bytes inflated at a time.
const PIECE: u64 = 64 << 10;

/// How far the inflate is: bytes taken and bytes given.
#[derive(Clone)]
struct Mark {
    packed: u64,
    at: u64,
    state: Box<InflateState>,
}

pub struct Seek {
    /// The packed bytes: where they start and how many the archive holds.
    start: u64,
    packed: u64,
    size: u64,
    stored: bool,
    every: u64,
    /// In order; the first is the start of the file.
    marks: Vec<Mark>,
    now: Mark,
    input: Vec<u8>,
    /// Where `input` is in the packed bytes.
    from: u64,
}

impl Seek {
    /// `e` in an archive of `len` bytes, which may end before it. `None`: a method other than stored and deflate.
    pub fn new(src: &mut dyn ReadAt, len: u64, e: &Entry) -> Result<Option<Seek>> {
        if !matches!(e.method, 0 | DEFLATE) {
            return Ok(None);
        }
        let start = data_start(
            src,
            len,
            &Entry {
                csize: 0,
                ..e.clone()
            },
        )?;
        let first = Mark {
            packed: 0,
            at: 0,
            state: InflateState::new_boxed(DataFormat::Raw),
        };
        Ok(Some(Seek {
            start,
            packed: e.csize.min(len - start),
            size: e.size,
            stored: e.method == 0,
            every: EVERY.max(e.size / MARKS),
            marks: vec![first.clone()],
            now: first,
            input: Vec::new(),
            from: 0,
        }))
    }

    /// `n` bytes from `at`; `None` when the archive does not hold them all, cut or damaged before their end.
    pub fn read(&mut self, src: &mut dyn ReadAt, at: u64, n: usize) -> Result<Option<Vec<u8>>> {
        let end = at.checked_add(n as u64).filter(|e| *e <= self.size);
        let Some(end) = end else { return Ok(None) };
        let mut out = Vec::new();
        if self.stored {
            if end > self.packed {
                return Ok(None);
            }
            out.resize(n, 0);
            src.read_at(self.start + at, &mut out)?;
            return Ok(Some(out));
        }
        self.go(src, at)?;
        while self.now.at < end {
            let before = self.now.at;
            let piece = self.piece(src, end)?;
            if self.now.at == before {
                return Ok(None);
            }
            out.extend_from_slice(&piece);
        }
        Ok(Some(out))
    }

    /// How many bytes of the file the archive holds.
    pub fn held(&mut self, src: &mut dyn ReadAt) -> Result<u64> {
        if self.stored {
            return Ok(self.size.min(self.packed));
        }
        self.go(src, self.size)?;
        Ok(self.now.at)
    }

    /// Inflates up to `at`, from the nearest place before it; stops where the bytes end.
    fn go(&mut self, src: &mut dyn ReadAt, at: u64) -> Result<()> {
        let k = self.marks.partition_point(|m| m.at <= at).max(1) - 1;
        if self.now.at > at || self.now.at < self.marks[k].at {
            self.now = self.marks[k].clone();
        }
        while self.now.at < at {
            let before = self.now.at;
            self.piece(src, at)?;
            if self.now.at == before {
                break;
            }
        }
        Ok(())
    }

    /// The next bytes, none past `end`; none at all at the end of the file or where it is damaged.
    fn piece(&mut self, src: &mut dyn ReadAt, end: u64) -> Result<Vec<u8>> {
        let mut out = vec![0; (end - self.now.at).min(PIECE) as usize];
        loop {
            let known = self.from..self.from + self.input.len() as u64;
            if !known.contains(&self.now.packed) {
                self.from = self.now.packed;
                let n = (self.packed - self.from).min(STEP as u64);
                self.input.resize(n as usize, 0);
                if let Err(e) = src.read_at(self.start + self.from, &mut self.input) {
                    self.input.clear();
                    return Err(e);
                }
            }
            let input = &self.input[(self.now.packed - self.from) as usize..];
            let r = inflate(&mut self.now.state, input, &mut out, MZFlush::None);
            self.now.packed += r.bytes_consumed as u64;
            self.now.at += r.bytes_written as u64;
            let more = matches!(r.status, Ok(MZStatus::Ok) | Err(MZError::Buf));
            if r.bytes_written > 0 || r.bytes_consumed == 0 || !more {
                out.truncate(r.bytes_written);
                break;
            }
        }
        let last = self.marks.last().map_or(0, |m| m.at);
        if self.now.at >= last + self.every {
            self.marks.push(self.now.clone());
        }
        Ok(out)
    }
}

#[cfg(test)]
#[path = "seek_tests.rs"]
mod tests;
