//! XZ (method 95 of a `.zip`): what 7-Zip and WinZip write when asked for it, and what some public archives pack their runs with. One stream of LZMA2 blocks
//! without other filters. The checksum of a block and the index after the last one are passed over: the size and the CRC-32 of the entry cover every byte.

use super::ReadAt;
use crate::zip::crc32;
use std::io::{self, ErrorKind, Write};

mod lzma;
use lzma::Lzma;

/// The largest dictionary a stream may ask for: the highest level of 7-Zip takes this much. Never more than the size of the entry is set aside.
const DICTIONARY: u64 = 256 << 20;

fn broken(what: &str) -> io::Error {
    io::Error::other(what)
}

const CUT: &str = "the data ends before the stream does";

/// The input by the byte; `next` fills a block and says how many bytes it gave (0 at the end).
struct Input<'a> {
    next: &'a mut dyn FnMut(&mut [u8]) -> io::Result<usize>,
    block: Vec<u8>,
    at: usize,
    end: usize,
    /// Bytes given so far: every part of the stream starts at a multiple of four.
    given: u64,
}

impl Input<'_> {
    fn read(&mut self, mut to: &mut [u8]) -> io::Result<()> {
        self.given += to.len() as u64;
        while !to.is_empty() {
            if self.at == self.end {
                self.at = 0;
                self.end = (self.next)(&mut self.block)?;
                if self.end == 0 {
                    return Err(broken(CUT));
                }
            }
            let k = to.len().min(self.end - self.at);
            let (now, rest) = to.split_at_mut(k);
            now.copy_from_slice(&self.block[self.at..self.at + k]);
            self.at += k;
            to = rest;
        }
        Ok(())
    }

    fn byte(&mut self) -> io::Result<u8> {
        let mut b = [0];
        self.read(&mut b)?;
        Ok(b[0])
    }

    /// Two bytes, the high one first, plus one: the sizes of a chunk.
    fn size(&mut self) -> io::Result<usize> {
        Ok((usize::from(self.byte()?) << 8 | usize::from(self.byte()?)) + 1)
    }
}

/// The last bytes written, as many as the dictionary holds, in a ring. They go to `to` in pieces of `OUT`.
struct Window<'a> {
    to: &'a mut dyn Write,
    last: Vec<u8>,
    at: usize,
    sent: usize,
    /// Bytes since the dictionary was emptied: all of them (they place the next symbol), and those a match can reach.
    total: usize,
    have: usize,
}

impl Window<'_> {
    fn send(&mut self) -> io::Result<()> {
        self.to.write_all(&self.last[self.sent..self.at])?;
        self.at %= self.last.len();
        self.sent = self.at;
        Ok(())
    }

    fn clear(&mut self) {
        (self.total, self.have) = (0, 0);
    }

    /// Room for a dictionary of `size` bytes, empty.
    fn open(&mut self, size: usize) -> io::Result<()> {
        self.send()?;
        self.clear();
        if let Some(more) = size.checked_sub(self.last.len()) {
            let room = self.last.try_reserve_exact(more);
            room.map_err(|_| broken("no memory for the dictionary"))?;
            self.last.resize(size, 0);
        }
        Ok(())
    }

    /// `k` bytes were put at `at`.
    fn wrote(&mut self, k: usize) -> io::Result<()> {
        self.at += k;
        self.total = self.total.wrapping_add(k);
        self.have = (self.have + k).min(self.last.len());
        if self.at == self.last.len() || self.at - self.sent >= super::OUT {
            self.send()?;
        }
        Ok(())
    }

    fn push(&mut self, b: u8) -> io::Result<()> {
        self.last[self.at] = b;
        self.wrote(1)
    }

    /// The place of the byte `back` bytes ago.
    fn place(&self, back: usize) -> usize {
        match self.at.checked_sub(back) {
            Some(p) => p,
            None => self.at + self.last.len() - back,
        }
    }

    fn copy(&mut self, back: usize, mut length: usize) -> io::Result<()> {
        while length > 0 {
            let from = self.place(back);
            let k = length.min(self.last.len() - self.at.max(from));
            if back >= k {
                self.last.copy_within(from..from + k, self.at);
            } else {
                for i in 0..k {
                    self.last[self.at + i] = self.last[from + i];
                }
            }
            self.wrote(k)?;
            length -= k;
        }
        Ok(())
    }

    /// `length` bytes as they are in the input.
    fn plain(&mut self, i: &mut Input, mut length: usize) -> io::Result<()> {
        while length > 0 {
            let k = length.min(self.last.len() - self.at);
            i.read(&mut self.last[self.at..self.at + k])?;
            self.wrote(k)?;
            length -= k;
        }
        Ok(())
    }
}

/// The chunks of one block.
fn chunks(i: &mut Input, w: &mut Window) -> io::Result<()> {
    let mut l = Lzma::default();
    let mut packed = Vec::new();
    // the first chunk empties the dictionary and the first LZMA one brings its properties
    let mut fresh = true;
    loop {
        let control = i.byte()?;
        let empties = control == 1 || control >= 0xE0;
        if empties {
            w.clear();
        } else if control == 0 {
            return Ok(());
        } else if fresh {
            return Err(broken("a first chunk that leans on another"));
        }
        fresh = false;
        if control < 0x80 {
            if control > 2 {
                return Err(broken("a chunk of an unknown kind"));
            }
            let size = i.size()?;
            w.plain(i, size)?;
            continue;
        }
        let size = (usize::from(control & 0x1F) << 16) + i.size()?;
        packed.resize(i.size()?, 0);
        if control >= 0xC0 {
            l.properties(i.byte()?)?;
        } else if l.is_new() {
            return Err(broken("a chunk without properties"));
        }
        if control >= 0xA0 {
            l.reset();
        }
        i.read(&mut packed)?;
        l.chunk(&packed, size, w)?;
    }
}

/// A number of seven bits a byte, the low ones first.
fn number(b: &mut &[u8]) -> Option<u64> {
    let mut v = 0;
    for k in 0..9 {
        let (&x, rest) = b.split_first()?;
        *b = rest;
        v |= u64::from(x & 0x7F) << (7 * k);
        if x < 0x80 {
            return Some(v);
        }
    }
    None
}

/// The dictionary a block asks for, from its header without the first byte and the CRC; `None` for a filter that is not LZMA2 alone.
fn dictionary(mut b: &[u8]) -> Option<u64> {
    let (&flags, rest) = b.split_first()?;
    b = rest;
    for size in [0x40, 0x80] {
        if flags & size != 0 {
            number(&mut b)?;
        }
    }
    let [0x21, 1, bits, ..] = *b else { return None };
    match bits {
        _ if flags & 0x3F != 0 => None,
        0..40 => Some((2 | u64::from(bits) & 1) << (bits / 2 + 11)),
        40 => Some(u64::from(u32::MAX)),
        _ => None,
    }
}

/// The bytes that end with their own CRC-32, without it.
fn checked(b: &[u8]) -> io::Result<&[u8]> {
    match b.split_last_chunk::<4>() {
        Some((b, crc)) if crc32(b).to_le_bytes() == *crc => Ok(b),
        _ => Err(broken("a header with a wrong checksum")),
    }
}

/// Unpacks the stream `next` gives into `to`; `size` is what the archive says it unpacks to.
fn unpack(
    next: &mut dyn FnMut(&mut [u8]) -> io::Result<usize>,
    size: u64,
    to: &mut dyn Write,
) -> io::Result<()> {
    let mut i = Input {
        next,
        block: vec![0; super::STEP],
        at: 0,
        end: 0,
        given: 0,
    };
    let mut head = [0; 12];
    i.read(&mut head)?;
    if !head.starts_with(b"\xFD7zXZ\0\0") {
        return Err(broken("not an XZ stream"));
    }
    let check = match checked(&head[6..])?[1] {
        0 => 0,
        c @ 1..16 => 4usize << ((c - 1) / 3),
        _ => return Err(broken("not an XZ stream")),
    };
    let mut w = Window {
        to,
        last: vec![0; 4096],
        at: 0,
        sent: 0,
        total: 0,
        have: 0,
    };
    loop {
        let first = i.byte()?;
        if first == 0 {
            return w.send();
        }
        let mut b = vec![first; usize::from(first) * 4 + 4];
        i.read(&mut b[1..])?;
        let of_another_kind = |what: String| io::Error::new(ErrorKind::Unsupported, what);
        let asked = dictionary(&checked(&b)?[1..])
            .ok_or_else(|| of_another_kind("XZ with a filter other than LZMA2".into()))?;
        if asked > DICTIONARY {
            let asked = asked >> 20;
            return Err(of_another_kind(format!("XZ dictionary of {asked} MiB")));
        }
        w.open(asked.min(size) as usize)?;
        chunks(&mut i, &mut w)?;
        let padding = (4 - i.given % 4) % 4;
        i.read(&mut [0; 67][..padding as usize + check])?;
    }
}

/// Unpacks the `packed` bytes at `start` of the archive into `to`, `size` bytes by its directory.
pub(super) fn entry(
    src: &mut dyn ReadAt,
    start: u64,
    (packed, size): (u64, u64),
    to: &mut dyn Write,
) -> io::Result<()> {
    let mut at = 0u64;
    let mut next = |b: &mut [u8]| {
        let k = (packed - at).min(b.len() as u64) as usize;
        src.read_at(start + at, &mut b[..k])
            .map_err(|x| io::Error::other(x.to_string()))?;
        at += k as u64;
        Ok(k)
    };
    unpack(&mut next, size, to)
}

#[cfg(test)]
#[path = "unxz_tests.rs"]
mod tests;
