//! The bytes of a page: levels (RLE and bit-packed hybrid), DELTA_BINARY_PACKED, BYTE_STREAM_SPLIT, gzip.
use super::thrift_out::{varint, zigzag};

/// Levels as runs of one value: a flat column of a million rows is one run.
#[derive(Default)]
pub(super) struct Levels {
    runs: Vec<(u8, u32)>,
}

impl Levels {
    pub fn push(&mut self, v: u8, n: usize) {
        if n == 0 {
            return;
        }
        match self.runs.last_mut() {
            Some((l, c)) if *l == v => *c += n as u32,
            _ => self.runs.push((v, n as u32)),
        }
    }
    pub fn clear(&mut self) {
        self.runs.clear();
    }
    /// The hybrid with its 4-byte length, as a data page v1 holds it; nothing when the column has no such level.
    pub fn write(&self, max: u8, out: &mut Vec<u8>) {
        if max == 0 {
            return;
        }
        let width = 8 - max.leading_zeros();
        let at = out.len();
        out.extend_from_slice(&[0; 4]);
        let mut loose: Vec<u8> = Vec::new();
        for &(v, n) in &self.runs {
            let mut n = n as usize;
            // a bit-packed run holds whole groups of 8: the group already begun is filled first
            let fill = (8 - loose.len() % 8) % 8;
            let k = n.min(fill);
            loose.resize(loose.len() + k, v);
            n -= k;
            if n >= 8 {
                packed(&mut loose, width, out);
                varint(out, (n as u64) << 1);
                out.push(v);
            } else {
                loose.resize(loose.len() + n, v);
            }
        }
        packed(&mut loose, width, out);
        let len = (out.len() - at - 4) as u32;
        out[at..at + 4].copy_from_slice(&len.to_le_bytes());
    }
}

fn packed(loose: &mut Vec<u8>, width: u32, out: &mut Vec<u8>) {
    if loose.is_empty() {
        return;
    }
    let groups = loose.len().div_ceil(8);
    loose.resize(groups * 8, 0);
    varint(out, ((groups as u64) << 1) | 1);
    pack(loose.iter().map(|v| u64::from(*v)), width, out);
    loose.clear();
}

/// `values` of `width` bits each, least significant bit first.
fn pack(values: impl Iterator<Item = u64>, width: u32, out: &mut Vec<u8>) {
    let (mut acc, mut bits) = (0u128, 0u32);
    for v in values {
        acc |= u128::from(v) << bits;
        bits += width;
        while bits >= 8 {
            out.push(acc as u8);
            acc >>= 8;
            bits -= 8;
        }
    }
    if bits > 0 {
        out.push(acc as u8);
    }
}

const BLOCK: usize = 128;
const MINI: usize = 32;

/// DELTA_BINARY_PACKED of the 64-bit integers whose plain bytes are in `plain`.
pub(super) fn delta(plain: &[u8], out: &mut Vec<u8>) {
    let v: Vec<i64> = plain
        .chunks_exact(8)
        .map(|c| i64::from_le_bytes(c.try_into().unwrap_or_default()))
        .collect();
    varint(out, BLOCK as u64);
    varint(out, (BLOCK / MINI) as u64);
    varint(out, v.len() as u64);
    zigzag(out, v.first().copied().unwrap_or(0));
    let deltas: Vec<i64> = v.windows(2).map(|w| w[1].wrapping_sub(w[0])).collect();
    for block in deltas.chunks(BLOCK) {
        let min = block.iter().copied().min().unwrap_or(0);
        zigzag(out, min);
        let over =
            |m: &[i64]| -> Vec<u64> { m.iter().map(|d| d.wrapping_sub(min) as u64).collect() };
        let minis: Vec<Vec<u64>> = block.chunks(MINI).map(over).collect();
        let widths: Vec<u32> = minis
            .iter()
            .map(|m| 64 - m.iter().fold(0, |a, x| a | x).leading_zeros())
            .collect();
        (0..BLOCK / MINI).for_each(|i| out.push(widths.get(i).copied().unwrap_or(0) as u8));
        for (m, w) in minis.iter().zip(widths) {
            if w > 0 {
                let padded = m.iter().copied().chain(std::iter::repeat(0)).take(MINI);
                pack(padded, w, out);
            }
        }
    }
}

/// BYTE_STREAM_SPLIT of values of `width` bytes.
pub(super) fn split(plain: &[u8], width: usize, out: &mut Vec<u8>) {
    for b in 0..width {
        out.extend(plain.iter().skip(b).step_by(width));
    }
}

/// Level 4 of zlib: on two real runs 2 to 10 % smaller than level 2 for 4 % more time; level 6 gains 1 % more and can take twice as long.
const LEVEL: u32 = 4;

pub(super) fn gzip(raw: &[u8]) -> std::io::Result<Vec<u8>> {
    use std::io::Write;
    let mut e = flate2::write::GzEncoder::new(
        Vec::with_capacity(raw.len() / 2 + 64),
        flate2::Compression::new(LEVEL),
    );
    e.write_all(raw)?;
    e.finish()
}
