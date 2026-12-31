//! Raw DEFLATE (RFC 1951) of one small profile block, as the first MassHunter programs wrote them. The Agilent `.wasm` module inflates nothing else: with `zlib-rs` it
//! weighs 21 KB more and with `miniz_oxide` 8 KB more, so this decoder reads bit by bit and has no window but the output itself.

/// The bits of the stream, the lowest of each byte first.
struct Bits<'a> {
    s: &'a [u8],
    at: usize,
}

impl Bits<'_> {
    fn take(&mut self, n: u32) -> Option<usize> {
        let mut v = 0;
        for i in 0..n {
            v |= ((*self.s.get(self.at >> 3)? as usize >> (self.at & 7)) & 1) << i;
            self.at += 1;
        }
        Some(v)
    }
}

/// A canonical Huffman code: how many symbols each length has, and the symbols in the order of their codes.
struct Code {
    count: [u16; 16],
    symbols: Vec<u16>,
}

impl Code {
    /// `None` when the lengths give more codes than there is room for.
    fn new(lengths: &[u8]) -> Option<Code> {
        let mut count = [0u16; 16];
        for l in lengths {
            *count.get_mut(*l as usize)? += 1;
        }
        count[0] = 0;
        let mut room = 1i32;
        for c in &count[1..] {
            room = (room << 1) - *c as i32;
            if room < 0 {
                return None;
            }
        }
        let mut symbols = Vec::with_capacity(lengths.len());
        for len in 1..16u8 {
            let own = lengths.iter().enumerate().filter(|(_, l)| **l == len);
            symbols.extend(own.map(|(i, _)| i as u16));
        }
        Some(Code { count, symbols })
    }

    fn next(&self, b: &mut Bits) -> Option<usize> {
        let (mut code, mut first, mut index) = (0usize, 0usize, 0usize);
        for c in &self.count[1..] {
            code |= b.take(1)?;
            let c = *c as usize;
            if code < first + c {
                return self.symbols.get(index + code - first).map(|s| *s as usize);
            }
            index += c;
            first = (first + c) << 1;
            code <<= 1;
        }
        None
    }
}

/// The codes of a block of dynamic codes: literals and lengths, then distances.
fn dynamic(b: &mut Bits) -> Option<(Code, Code)> {
    const ORDER: [u8; 19] = [
        16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15,
    ];
    let (literals, distances) = (b.take(5)? + 257, b.take(5)? + 1);
    let mut lengths = [0u8; 19];
    for o in ORDER.iter().take(b.take(4)? + 4) {
        lengths[*o as usize] = b.take(3)? as u8;
    }
    let code = Code::new(&lengths)?;
    let mut all: Vec<u8> = Vec::with_capacity(320);
    while all.len() < literals + distances {
        let (value, times) = match code.next(b)? {
            16 => (*all.last()?, 3 + b.take(2)?),
            17 => (0, 3 + b.take(3)?),
            18 => (0, 11 + b.take(7)?),
            l => (l as u8, 1),
        };
        all.resize(all.len() + times, value);
    }
    let (l, d) = all.split_at_checked(literals)?;
    Some((Code::new(l)?, Code::new(d.get(..distances)?)?))
}

/// The codes the format fixes for the blocks that carry none.
fn fixed() -> Option<(Code, Code)> {
    let l: Vec<u8> = (0..288)
        .map(|i| match i {
            0..144 => 8,
            144..256 => 9,
            256..280 => 7,
            _ => 8,
        })
        .collect();
    Some((Code::new(&l)?, Code::new(&[5; 30])?))
}

/// The base and the extra bits of the length `s` (0 for the symbol 257) and of the distance `s`: the steps double every `per` symbols.
fn step(b: &mut Bits, s: usize, per: usize) -> Option<usize> {
    if s < per * 2 {
        return Some(s);
    }
    let extra = (s / per - 1) as u32;
    Some(((per + s % per) << extra) + b.take(extra)?)
}

/// The `size` bytes of the stream `s`, or `None` when it is no DEFLATE stream of that length.
pub(super) fn inflate(s: &[u8], size: usize) -> Option<Vec<u8>> {
    let mut b = Bits { s, at: 0 };
    let mut out: Vec<u8> = Vec::with_capacity(size);
    loop {
        let last = b.take(1)?;
        let (literals, distances) = match b.take(2)? {
            0 => {
                b.at = b.at.next_multiple_of(8);
                let (n, not) = (b.take(16)?, b.take(16)?);
                let from = b.at >> 3;
                let run = s.get(from..from + n).filter(|_| n ^ not == 0xffff)?;
                if out.len() + n > size {
                    return None;
                }
                out.extend_from_slice(run);
                b.at += n * 8;
                if last == 1 {
                    break;
                }
                continue;
            }
            1 => fixed()?,
            2 => dynamic(&mut b)?,
            _ => return None,
        };
        loop {
            let n = match literals.next(&mut b)? {
                256 => break,
                c @ 0..256 => {
                    out.push(c as u8);
                    0
                }
                285 => 258,
                c => step(&mut b, c - 257, 4).filter(|_| c < 285)? + 3,
            };
            if out.len() + n > size {
                return None;
            }
            if n > 0 {
                let d = distances.next(&mut b).filter(|d| *d < 30)?;
                let from = out.len().checked_sub(step(&mut b, d, 2)? + 1)?;
                for i in from..from + n {
                    out.push(out[i]);
                }
            }
        }
        if last == 1 {
            break;
        }
    }
    (out.len() == size).then_some(out)
}

#[cfg(test)]
#[path = "inflate_tests.rs"]
mod tests;
