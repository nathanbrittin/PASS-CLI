//! The bytes of a run: its file, or the files of its folder one after the other, read in blocks.

use mzlab_core::error::Result;
use mzlab_core::idxread::{read_error, ReadAt};
use mzlab_core::method;
use mzlab_core::readers::Member;

/// The file, read in blocks: neighbour spectra are short and follow each other.
pub struct File {
    source: Box<dyn ReadAt>,
    pub len: u64,
    at: u64,
    block: Vec<u8>,
}

const BLOCK: u64 = 1 << 20;

impl File {
    /// The files of `members`, joined.
    pub fn of(mut members: Vec<Member>) -> File {
        let len = members.iter().map(|m| m.dim).sum();
        let source: Box<dyn ReadAt> = match members.len() {
            1 => members.remove(0).data,
            _ => Box::new(Joined(
                members.into_iter().map(|m| (m.dim, m.data)).collect(),
            )),
        };
        File::new(source, len)
    }

    /// The SHA-1 of `len` bytes from `from`.
    pub fn sha1(&mut self, from: u64, len: u64) -> Option<String> {
        method::sha1_dyn(&mut Piece(&mut *self.source, from), len).ok()
    }

    fn new(source: Box<dyn ReadAt>, len: u64) -> File {
        File {
            source,
            len,
            at: 0,
            block: Vec::new(),
        }
    }

    /// `None` past the end of the file.
    pub fn bytes(&mut self, at: u64, n: usize) -> Result<Option<&[u8]>> {
        let n = n as u64;
        let Some(end) = at.checked_add(n).filter(|e| *e <= self.len) else {
            return Ok(None);
        };
        if at < self.at || end > self.at + self.block.len() as u64 {
            let len = n.max(BLOCK).min(self.len - at);
            self.block.resize(len as usize, 0);
            self.at = at;
            if let Err(e) = self.source.read_at(at, &mut self.block) {
                self.block.clear();
                return Err(e);
            }
        }
        let from = (at - self.at) as usize;
        Ok(Some(&self.block[from..from + n as usize]))
    }
}

impl ReadAt for File {
    fn read_at(&mut self, at: u64, buf: &mut [u8]) -> Result<()> {
        let n = buf.len();
        let b = self.bytes(at, n)?;
        buf.copy_from_slice(b.ok_or_else(|| read_error(at, n))?);
        Ok(())
    }
}

/// The files of a run that is a folder, one after the other.
struct Joined(Vec<(u64, Box<dyn ReadAt>)>);

impl ReadAt for Joined {
    fn read_at(&mut self, at: u64, buf: &mut [u8]) -> Result<()> {
        let (mut start, mut done) = (0u64, 0usize);
        for (len, source) in &mut self.0 {
            let here = at + done as u64;
            if done < buf.len() && here < start + *len {
                let n = (start + *len - here).min((buf.len() - done) as u64) as usize;
                source.read_at(here - start, &mut buf[done..done + n])?;
                done += n;
            }
            start += *len;
        }
        Ok(())
    }
}

/// One file of `File`, for its SHA-1.
struct Piece<'a>(&'a mut dyn ReadAt, u64);

impl ReadAt for Piece<'_> {
    fn read_at(&mut self, at: u64, buf: &mut [u8]) -> Result<()> {
        self.0.read_at(self.1 + at, buf)
    }
}
