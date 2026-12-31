//! One packed vector of a tile (`blob`): differences of whole numbers in groups, each group with the bits its values take.
//!
//! The bits are read from the lowest of each byte on. A code of 4 bits comes before each group: 0 to 8 change the width of the values by -4 to +4, 9 and 10 (with
//! more codes behind) by more, 11, 12 and 15 with a 0 behind are places whose value is zero, 15 with 14 ends the vector. The first group has one value, the others
//! four; a value is its sign and its size. A minus zero is not a value: the vector ends there, inside its last group, and so it does at a value with no room for all its
//! bits. What the vector does not reach is zero.

use super::broken;
use mzlab_core::error::Result;

/// The width of the values before the first code, and the most a value can take (the sum of a vector is a 32-bit number).
const START: i64 = 8;
const WIDEST: i64 = 34;

struct Bits<'a> {
    bytes: &'a [u8],
    at: usize,
    end: usize,
}

impl Bits<'_> {
    fn new(bytes: &[u8]) -> Bits<'_> {
        Bits {
            bytes,
            at: 0,
            end: bytes.len() * 8,
        }
    }

    /// The next `n` bits (at most 57) without taking them, zeros past the end.
    fn peek(&self, n: usize) -> u64 {
        let from = self.at / 8;
        let word = match self.bytes.get(from..from + 8) {
            Some(b) => super::u64_at(b, 0),
            None => {
                let mut b = [0u8; 8];
                let rest = self.bytes.get(from..).unwrap_or_default();
                b[..rest.len()].copy_from_slice(rest);
                u64::from_le_bytes(b)
            }
        };
        (word >> (self.at % 8)) & ((1u64 << n) - 1)
    }

    fn take(&mut self, n: usize) -> u64 {
        let v = self.peek(n);
        self.at += n;
        v
    }

    /// The change of width that codes 9 and 10 give: the code repeated counts nine each time, and the one behind says the rest.
    fn wide(&mut self, code: u64) -> Result<i64> {
        let mut again = 0;
        loop {
            match self.take(4) as i64 {
                n if n as u64 == code && self.at < self.end => again += 1,
                n @ 0..=8 if code == 9 => return Ok(n - 13 - 9 * again),
                n @ 0..=8 => return Ok(n + 5 + 9 * again),
                n => return Err(broken(format!("code {n} in a vector"))),
            }
        }
    }
}

/// The vector packed in `bytes`, in `out` (as long as the vector is).
pub fn unpack(bytes: &[u8], out: &mut [f64]) -> Result<()> {
    if bytes.len() > (usize::MAX - 64) / 8 {
        return Err(mzlab_core::error::Error::memory_budget());
    }
    out.fill(0.0);
    let mut bits = Bits::new(bytes);
    let (mut width, mut sum, mut at) = (START, 0i64, 0usize);
    let mut group = 1;
    while bits.at + 4 <= bits.end && at < out.len() {
        match bits.take(4) {
            n @ 0..=8 => width += n as i64 - 4,
            n @ (9 | 10) => width += bits.wide(n)?,
            11 => {
                at += 1;
                continue;
            }
            12 => {
                at += bits.take(4) as usize + 1;
                continue;
            }
            15 if bits.peek(4) == 0 && bits.peek(20) != 0 => {
                at += (bits.take(20) >> 4) as usize + 1;
                continue;
            }
            15 => return Ok(()),
            n => return Err(broken(format!("code {n} in a vector"))),
        }
        if !(0..=WIDEST).contains(&width) {
            return Err(broken(format!("values of {width} bits in a vector")));
        }
        for _ in 0..group {
            if bits.at + width as usize > bits.end {
                return Ok(());
            }
            let v = bits.take(width as usize);
            let size = (v >> 1) as i64;
            match (v & 1, size) {
                (1, 0) => return Ok(()),
                (1, _) => sum -= size,
                _ => sum += size,
            }
            if let Some(o) = out.get_mut(at) {
                *o = sum as f64;
            }
            at += 1;
        }
        group = 4;
    }
    Ok(())
}

#[cfg(test)]
#[path = "vector_tests.rs"]
mod tests;
