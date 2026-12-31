//! The data of a spectrum: its profile block (plain, zlib or one of two packed codings) and its line block (positions as fractional sample indices).

use super::records::texts;
use super::{broken, bytes, f32_at, f64_at, u32_at};
use mzlab_core::error::Result;
use mzlab_core::readers::Limits;
use std::io::Read;

/// First word of the two packed codings.
const CLASSES: u32 = 0xEE77;
const GOLOMB: u32 = 0xBCA2;
/// The same code in a `.mcf` container.
const GOLOMB_MCF: u32 = 0xBCA3;

/// The body of a block after its header, for the spectrum `id`.
fn body(rec: &[u8], id: u32) -> Result<&[u8]> {
    if u32_at(rec, 12) != Some(id) {
        return Err(broken(format!(
            "the block of spectrum {id} is of another one"
        )));
    }
    let h = u32_at(rec, 8).unwrap_or(0) as usize;
    rec.get(h.max(28)..).ok_or_else(|| broken("block header"))
}

/// Numbers of `size` bytes (4 or 8).
fn floats(b: &[u8], size: usize) -> Vec<f64> {
    let one = |k: usize| match size {
        8 => f64_at(b, 8 * k),
        _ => f32_at(b, 4 * k).map(f64::from),
    };
    (0..b.len() / size).filter_map(one).collect()
}

/// Positions and intensities of a line block.
pub fn lines(rec: &[u8], id: u32) -> Result<(Vec<f64>, Vec<f64>)> {
    let b = body(rec, id)?;
    let n = u32_at(rec, 24).unwrap_or(0) as usize;
    if n == 0 {
        return Ok(Default::default());
    }
    // the count, then the offsets of eight arrays (0: absent), each up to the next one: positions, intensities, widths, ...
    let at = |k: usize| u32_at(b, 4 + 4 * k).unwrap_or(0) as usize;
    let end = |k: usize| (k + 1..8).map(at).find(|&o| o > 0).unwrap_or(b.len());
    let array = |k: usize| {
        let a = b.get(at(k)..end(k)).filter(|_| at(k) >= 36)?;
        let size = a.len() / n;
        (matches!(size, 4 | 8) && size * n == a.len()).then(|| floats(a, size))
    };
    if u32_at(b, 0) != Some(n as u32) {
        return Err(broken(format!("line count of spectrum {id}")));
    }
    array(0)
        .zip(array(1))
        .ok_or_else(|| broken(format!("line arrays of spectrum {id}")))
}

/// The samples of a profile block, from sample index 0.
pub fn profile(rec: &[u8], id: u32, limits: &Limits) -> Result<Vec<f64>> {
    let b = body(rec, id)?;
    let coding: [u8; 4] = bytes(rec, 20).unwrap_or_default();
    let size = u32_at(rec, 24).unwrap_or(0) as usize;
    match coding {
        [_, 4, ..] if size.checked_mul(4) == Some(b.len()) => Ok(floats(b, 4)),
        [_, 1, 9, _] if size == b.len() => {
            // the header does not say the inflated size: no more than what may be held, and a sample more tells it
            let most = limits.byte / 4;
            let mut raw = Vec::new();
            flate2::read::ZlibDecoder::new(b)
                .take(most + 1)
                .read_to_end(&mut raw)
                .map_err(|e| broken(format!("zlib profile of spectrum {id}: {e}")))?;
            limits.fits(4 * raw.len() as u64)?;
            if raw.len() % 4 != 0 {
                return Err(broken(format!(
                    "zlib profile of spectrum {id}: a part of a sample"
                )));
            }
            Ok(floats(&raw, 4))
        }
        [_, 1, c, _] if c != 9 => packed(b, limits),
        _ => Err(broken(format!(
            "profile coding {coding:02x?} of spectrum {id}"
        ))),
    }
}

/// The samples that say something, with their indices (`beside_signal`): between two zeros the profile stays at zero.
pub fn without_gaps(y: &[f64]) -> (Vec<f64>, Vec<f64>) {
    mzlab_core::signal_runs::beside_signal(y)
        .map(|i| (i as f64, y[i]))
        .unzip()
}

/// Bits, most significant first.
struct Bits<'a> {
    b: &'a [u8],
    pos: usize,
}

impl Bits<'_> {
    /// The next 57 bits at least, at the top; zeros past the end.
    fn next(&self) -> u64 {
        let at = self.pos / 8;
        let word = bytes::<8>(self.b, at).unwrap_or_else(|| {
            let mut w = [0u8; 8];
            let rest = self.b.get(at..).unwrap_or(&[]);
            w[..rest.len()].copy_from_slice(rest);
            w
        });
        u64::from_be_bytes(word) << (self.pos % 8)
    }

    /// The zero bits before a one, at most `most`, and past it.
    fn zeros(&mut self, most: u32) -> Result<u32> {
        let n = self.next().leading_zeros();
        self.pos += n as usize + 1;
        if n > most || self.pos > 8 * self.b.len() {
            return Err(broken("packed profile code"));
        }
        Ok(n)
    }

    /// `n` bits (1 to 57).
    fn take(&mut self, n: u32) -> Result<u64> {
        let v = self.next() >> (64 - n);
        self.pos += n as usize;
        if self.pos > 8 * self.b.len() {
            return Err(broken("packed profile cut short"));
        }
        Ok(v)
    }
}

/// `cur` moved by a code whose lowest bit is the sign and the rest the size, plus `base`.
fn moved(cur: i64, code: u64, base: i64) -> i64 {
    let size = (code >> 1) as i64 + base;
    cur.wrapping_add(if code & 1 == 1 { -size } else { size })
}

pub(crate) fn packed(b: &[u8], limits: &Limits) -> Result<Vec<f64>> {
    let n = u32_at(b, 4).unwrap_or(0);
    // the count of a damaged header is refused before anything is held
    limits.fits(8 * u64::from(n))?;
    match u32_at(b, 0) {
        Some(CLASSES) => classes(b, n as usize),
        Some(GOLOMB | GOLOMB_MCF) => golomb(b, n as usize),
        m => Err(broken(format!("packed profile {m:#x?}"))),
    }
}

/// Deltas in classes: a class is c zeros and a one. Class 0 repeats the sample; the last but one is a 32-bit delta, the last a 32-bit run; the others hold
/// a sign and a size of the width the table gives them, above the sizes of the class before.
fn classes(b: &[u8], n: usize) -> Result<Vec<f64>> {
    let t = bytes::<4>(b, 8).map_or(0, u32::from_be_bytes) as usize;
    let k = t.saturating_sub(8) / 2;
    let table = b.get(12..12usize.saturating_add(t)).unwrap_or(&[]);
    let known = table.len() == t
        && (3..=32).contains(&k)
        && table[0] == 0
        && table[k - 1] == 32
        && table[1..k - 1].iter().all(|w| (1..=30).contains(w))
        && table[k..2 * k].iter().zip(1..).all(|(&l, i)| l == i);
    if !known {
        return Err(broken("code table of a packed profile"));
    }
    let mut base = [1i64; 33];
    for c in 1..k - 1 {
        base[c + 1] = base[c] + (1 << table[c]);
    }
    let mut out = Vec::new();
    let mut r = Bits {
        b: &b[12 + t..],
        pos: 0,
    };
    let mut cur = 0i64;
    while out.len() < n {
        let c = r.zeros(k as u32)? as usize;
        if c == k {
            let run = r.take(32)? as usize;
            if run > n - out.len() {
                return Err(broken("run of a packed profile"));
            }
            out.resize(out.len() + run, cur as f64);
            continue;
        }
        if c == k - 1 {
            cur = cur.wrapping_add(i64::from(r.take(32)? as u32 as i32));
        } else if c > 0 {
            cur = moved(cur, r.take(u32::from(table[c]) + 1)?, base[c]);
        }
        out.push(cur as f64);
    }
    Ok(out)
}

/// Zeros that come before a sample written whole, where its delta is too large for the code.
const WHOLE: u32 = 7;
/// Zeros of the mark that closes the block.
const END: u32 = 15;

/// Deltas in an exponential Golomb code of order 5: q zeros, a one, 5 + q bits. Seven zeros and a one come before a sample of 32 bits, not a delta: a step
/// over 2032 counts is written so, and the first sample always.
fn golomb(b: &[u8], n: usize) -> Result<Vec<f64>> {
    let mut r = Bits {
        b: b.get(8..).unwrap_or(&[]),
        pos: 0,
    };
    if r.zeros(WHOLE)? != WHOLE {
        return Err(broken("header of a packed profile"));
    }
    let mut out = Vec::new();
    let mut cur = r.take(32)? as i64;
    if n > 0 {
        out.push(cur as f64);
    }
    while out.len() < n {
        let q = r.zeros(WHOLE)?;
        cur = if q == WHOLE {
            r.take(32)? as i64
        } else {
            moved(cur, (32u64 << q) - 32 + r.take(5 + q)?, 0)
        };
        out.push(cur as f64);
    }
    // the mark in its place says that every code was read as it was written
    if r.zeros(END)? != END {
        return Err(broken("the end of a packed profile"));
    }
    Ok(out)
}

/// The serial number of an instrument record: three strings, a number, the instrument name and a second number (the whole serial number on an FT-ICR).
pub fn serial(rec: &[u8]) -> Option<String> {
    let t = texts(rec, 40, 3);
    let (a, c) = (t.first()?.trim(), t.get(2)?.trim());
    match (a.is_empty(), c.is_empty()) {
        (true, true) => None,
        (_, true) => Some(a.into()),
        (true, _) => Some(c.into()),
        _ if c.contains('.') => Some(c.into()),
        _ => Some(format!("{a}.{c}")),
    }
}

#[cfg(test)]
#[path = "blocks_tests.rs"]
mod tests;
