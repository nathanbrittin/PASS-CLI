//! Deflate64 (method 9 of a `.zip`): what the Windows folder menu «Compressed folder» writes for a file over 2 GB. It is deflate with a window of 64 KiB,
//! two more distance codes and a last length code of 16 bits, so the inflate of `miniz_oxide` cannot read it.

use super::ReadAt;
use std::io::{self, Write};

const WINDOW: usize = 1 << 16;
/// Codes up to this many bits are found in one look.
const FAST: u32 = 10;

fn broken(what: &str) -> io::Error {
    io::Error::other(what)
}

/// The input, a bit at a time from the low end; `next` fills a block and says how many bytes it gave (0 at the end).
struct Bits<'a> {
    next: &'a mut dyn FnMut(&mut [u8]) -> io::Result<usize>,
    block: Vec<u8>,
    at: usize,
    end: usize,
    hold: u64,
    n: u32,
}

impl Bits<'_> {
    /// Tops the reserve up; at the end of the input it stays short and `skip` says so.
    fn fill(&mut self) -> io::Result<()> {
        while self.n <= 56 {
            if self.at == self.end {
                self.at = 0;
                self.end = (self.next)(&mut self.block)?;
                if self.end == 0 {
                    break;
                }
            }
            self.hold |= u64::from(self.block[self.at]) << self.n;
            self.at += 1;
            self.n += 8;
        }
        Ok(())
    }

    fn skip(&mut self, k: u32) -> io::Result<()> {
        if k > self.n {
            return Err(broken("the data ends before the stream does"));
        }
        self.hold >>= k;
        self.n -= k;
        Ok(())
    }

    fn take(&mut self, k: u32) -> io::Result<usize> {
        if self.n < k {
            self.fill()?;
        }
        let v = self.hold & ((1 << k) - 1);
        self.skip(k)?;
        Ok(v as usize)
    }

    fn symbol(&mut self, c: &Codes) -> io::Result<usize> {
        if self.n < 15 {
            self.fill()?;
        }
        let e = c.fast[(self.hold & ((1 << FAST) - 1)) as usize];
        if e != 0 {
            self.skip(u32::from(e & 15))?;
            return Ok(usize::from(e >> 4));
        }
        let (mut code, mut first, mut index) = (0usize, 0usize, 0usize);
        for len in 1..16 {
            code |= (self.hold >> (len - 1) & 1) as usize;
            let count = usize::from(c.count[len]);
            if code < first + count {
                self.skip(len as u32)?;
                return Ok(usize::from(c.sorted[index + code - first]));
            }
            index += count;
            first = (first + count) << 1;
            code <<= 1;
        }
        Err(broken("a code that is not in the table"))
    }
}

/// A canonical Huffman table: how many codes of each length, the symbols in the order of their codes, and the short codes by their bits.
struct Codes {
    count: [u16; 16],
    sorted: Vec<u16>,
    fast: Vec<u16>,
}

impl Codes {
    fn new(lengths: &[u8]) -> io::Result<Codes> {
        let mut count = [0u16; 16];
        for &l in lengths {
            count[usize::from(l)] += 1;
        }
        count[0] = 0;
        let (mut starts, mut next) = ([0usize; 16], [0u32; 16]);
        let mut left = 1i32;
        for l in 1..16 {
            left = (left << 1) - i32::from(count[l]);
            if left < 0 {
                return Err(broken("more codes than their lengths allow"));
            }
            starts[l] = starts[l - 1] + usize::from(count[l - 1]);
            next[l] = (next[l - 1] + u32::from(count[l - 1])) << 1;
        }
        let mut sorted = vec![0u16; lengths.len()];
        let mut fast = vec![0u16; 1 << FAST];
        for (symbol, &l) in lengths.iter().enumerate().filter(|(_, l)| **l > 0) {
            let (k, bits) = (usize::from(l), u32::from(l));
            sorted[starts[k]] = symbol as u16;
            starts[k] += 1;
            if bits <= FAST {
                let code = next[k].reverse_bits() >> (32 - bits);
                for i in (code as usize..1 << FAST).step_by(1 << bits) {
                    fast[i] = (symbol as u16) << 4 | u16::from(l);
                }
            }
            next[k] += 1;
        }
        Ok(Codes {
            count,
            sorted,
            fast,
        })
    }
}

/// The last 64 KiB written, given to `to` each time they are full.
struct Window<'a> {
    to: &'a mut dyn Write,
    last: Vec<u8>,
    at: usize,
    full: bool,
}

impl Window<'_> {
    fn push(&mut self, b: u8) -> io::Result<()> {
        self.last[self.at] = b;
        self.at += 1;
        if self.at == WINDOW {
            self.to.write_all(&self.last)?;
            (self.at, self.full) = (0, true);
        }
        Ok(())
    }

    fn copy(&mut self, length: usize, distance: usize) -> io::Result<()> {
        if distance > self.at && !self.full {
            return Err(broken("a distance before the start"));
        }
        for _ in 0..length {
            self.push(self.last[(self.at + WINDOW - distance) % WINDOW])?;
        }
        Ok(())
    }
}

/// The two tables a block of its own codes opens with.
fn tables(b: &mut Bits) -> io::Result<(Codes, Codes)> {
    const ORDER: [usize; 19] = [
        16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15,
    ];
    let (literals, distances) = (b.take(5)? + 257, b.take(5)? + 1);
    let mut short = [0u8; 19];
    for &k in ORDER.iter().take(b.take(4)? + 4) {
        short[k] = b.take(3)? as u8;
    }
    let of_lengths = Codes::new(&short)?;
    let mut all = Vec::with_capacity(literals + distances);
    while all.len() < literals + distances {
        let (value, times) = match b.symbol(&of_lengths)? {
            16 => (
                *all.last().ok_or_else(|| broken("nothing to repeat"))?,
                b.take(2)? + 3,
            ),
            17 => (0, b.take(3)? + 3),
            18 => (0, b.take(7)? + 11),
            l => (l as u8, 1),
        };
        all.resize(all.len() + times, value);
    }
    if all.len() > literals + distances {
        return Err(broken("too many code lengths"));
    }
    Ok((Codes::new(&all[..literals])?, Codes::new(&all[literals..])?))
}

/// The tables of a block that uses the ones the format fixes.
fn fixed() -> io::Result<(Codes, Codes)> {
    let mut l = [8u8; 288];
    l[144..256].fill(9);
    l[256..280].fill(7);
    Ok((Codes::new(&l)?, Codes::new(&[5; 32])?))
}

fn stored(b: &mut Bits, w: &mut Window) -> io::Result<()> {
    b.skip(b.n % 8)?;
    let (size, check) = (b.take(16)?, b.take(16)?);
    if size != !check & 0xFFFF {
        return Err(broken("a stored block with a wrong size"));
    }
    for _ in 0..size {
        let x = b.take(8)? as u8;
        w.push(x)?;
    }
    Ok(())
}

fn coded(b: &mut Bits, w: &mut Window, (literals, distances): (Codes, Codes)) -> io::Result<()> {
    loop {
        let length = match b.symbol(&literals)? {
            256 => return Ok(()),
            x @ 0..256 => {
                w.push(x as u8)?;
                continue;
            }
            x @ 257..265 => x - 254,
            x @ 265..285 => {
                let (s, extra) = (x - 257, (x - 257) as u32 / 4 - 1);
                ((4 + s % 4) << extra) + 3 + b.take(extra)?
            }
            285 => 3 + b.take(16)?,
            _ => return Err(broken("a length that does not exist")),
        };
        let d = b.symbol(&distances)?;
        let extra = (d as u32 / 2).saturating_sub(1);
        let base = if d < 4 { d } else { (2 + d % 2) << extra };
        let distance = base + 1 + b.take(extra)?;
        w.copy(length, distance)?;
    }
}

/// Inflates the stream `next` gives into `to`.
fn inflate(
    next: &mut dyn FnMut(&mut [u8]) -> io::Result<usize>,
    to: &mut dyn Write,
) -> io::Result<()> {
    let mut b = Bits {
        next,
        block: vec![0; super::STEP],
        at: 0,
        end: 0,
        hold: 0,
        n: 0,
    };
    let mut w = Window {
        to,
        last: vec![0; WINDOW],
        at: 0,
        full: false,
    };
    loop {
        let end = b.take(1)? == 1;
        match b.take(2)? {
            0 => stored(&mut b, &mut w)?,
            1 => coded(&mut b, &mut w, fixed()?)?,
            2 => {
                let t = tables(&mut b)?;
                coded(&mut b, &mut w, t)?;
            }
            _ => return Err(broken("a block of an unknown kind")),
        }
        if end {
            return w.to.write_all(&w.last[..w.at]);
        }
    }
}

/// Inflates the `size` bytes at `start` of the archive into `to`.
pub(super) fn entry(
    src: &mut dyn ReadAt,
    start: u64,
    size: u64,
    to: &mut dyn Write,
) -> io::Result<()> {
    let mut at = 0u64;
    let mut next = |b: &mut [u8]| {
        let k = (size - at).min(b.len() as u64) as usize;
        src.read_at(start + at, &mut b[..k])
            .map_err(|x| io::Error::other(x.to_string()))?;
        at += k as u64;
        Ok(k)
    };
    inflate(&mut next, to)
}

#[cfg(test)]
#[path = "inflate64_tests.rs"]
mod tests;
