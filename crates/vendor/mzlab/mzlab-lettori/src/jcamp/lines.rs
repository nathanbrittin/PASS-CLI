//! The lines of a text file read in blocks, so a file of any size is never held whole.

use super::broken;
use mzlab_core::error::Result;
use mzlab_core::idxread::ReadAt;

const BLOCK: usize = 256 << 10;
/// The longest line read: a peak table of one line fits, a binary file with no line end stops here.
const LINE_MAX: usize = 32 << 20;

pub(crate) struct Lines<'a> {
    data: &'a mut dyn ReadAt,
    /// The next byte to read, and the end of the part asked for.
    next: u64,
    end: u64,
    held: Vec<u8>,
    /// The start of the next line in `held`.
    at: usize,
}

impl<'a> Lines<'a> {
    pub(crate) fn new(data: &'a mut dyn ReadAt, from: u64, end: u64) -> Self {
        Lines {
            data,
            next: from,
            end,
            held: Vec::new(),
            at: 0,
        }
    }

    /// Gives `each` every line with the place where it starts; CR, LF and CR LF all end a line (the last one leaves an empty line, which says nothing).
    pub(crate) fn each(mut self, mut each: impl FnMut(u64, &[u8]) -> Result<()>) -> Result<()> {
        loop {
            let start = self.next - (self.held.len() - self.at) as u64;
            let rest = &self.held[self.at..];
            if let Some(n) = rest.iter().position(|b| matches!(b, b'\n' | b'\r')) {
                each(start, &rest[..n])?;
                self.at += n + 1;
            } else if self.next >= self.end {
                return each(start, rest);
            } else if rest.len() > LINE_MAX {
                return Err(broken("a line that does not end"));
            } else {
                self.held.drain(..self.at);
                self.at = 0;
                let old = self.held.len();
                // a long line is read in larger and larger steps: it is searched again from its start
                let more = (self.end - self.next).min(BLOCK.max(old) as u64) as usize;
                self.held.resize(old + more, 0);
                self.data.read_at(self.next, &mut self.held[old..])?;
                self.next += more as u64;
            }
        }
    }
}
