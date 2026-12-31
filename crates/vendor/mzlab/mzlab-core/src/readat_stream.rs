//! A `ReadAt` read from start to end as a `Read`/`BufRead` in blocks of `BLOCK` bytes: how a step reads an mzML that stays in OPFS or on disk (one block
//! in memory, never the file) with the parsers that take a `Read`. Each pass opens its own stream, so a file is read once per pass.

use crate::error::{Error, Result};
use crate::idxread::ReadAt;
use crate::readat::read_error;
use std::io::{self, BufRead, Read};

/// Bytes of a block: a read of OPFS costs a fixed part per call, so blocks are big; one of them is all the stream holds.
pub const BLOCK: usize = 1 << 20;

pub struct ReadAtStream<R: ReadAt> {
    src: R,
    size: u64,
    pos: u64,
    block: Vec<u8>,
    at: usize,
}

impl<R: ReadAt> ReadAtStream<R> {
    pub fn new(src: R, size: u64) -> Self {
        Self {
            src,
            size,
            pos: 0,
            block: Vec::new(),
            at: 0,
        }
    }

    /// The `err.file.read` of the block that failed (its offset and length), for passes that report a failed read.
    pub fn read_failure(&self) -> Error {
        read_error(self.pos, (self.size - self.pos).min(BLOCK as u64) as usize)
    }

    fn refill(&mut self) -> io::Result<()> {
        let n = (self.size - self.pos).min(BLOCK as u64) as usize;
        self.block.resize(n, 0);
        self.src
            .read_at(self.pos, &mut self.block)
            .map_err(|e| io::Error::other(e.to_string()))?;
        self.pos += n as u64;
        self.at = 0;
        Ok(())
    }
}

impl<R: ReadAt> BufRead for ReadAtStream<R> {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        if self.at >= self.block.len() && self.pos < self.size {
            self.refill()?;
        }
        Ok(&self.block[self.at.min(self.block.len())..])
    }
    fn consume(&mut self, amt: usize) {
        self.at += amt;
    }
}

impl<R: ReadAt> Read for ReadAtStream<R> {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        let n = self.fill_buf()?.len().min(out.len());
        out[..n].copy_from_slice(&self.block[self.at..self.at + n]);
        self.consume(n);
        Ok(n)
    }
}

/// Every block of `src` in order, to `each` (which keeps what it needs); the first failed read stops the pass.
pub fn for_blocks<R: ReadAt>(src: R, size: u64, mut each: impl FnMut(&[u8])) -> Result<()> {
    let mut s = ReadAtStream::new(src, size);
    loop {
        if s.fill_buf().is_err() {
            return Err(s.read_failure());
        }
        let b = s.fill_buf().unwrap_or_default();
        if b.is_empty() {
            return Ok(());
        }
        let n = b.len();
        each(b);
        s.consume(n);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_stream_gives_the_bytes_in_order_across_blocks() {
        let data: Vec<u8> = (0..(BLOCK * 2 + 17)).map(|i| (i % 251) as u8).collect();
        let mut got = Vec::new();
        ReadAtStream::new(data.clone(), data.len() as u64)
            .read_to_end(&mut got)
            .unwrap();
        assert_eq!(got, data);
        let mut n = 0;
        for_blocks(data.clone(), data.len() as u64, |b| n += b.len()).unwrap();
        assert_eq!(n, data.len());
    }
}
