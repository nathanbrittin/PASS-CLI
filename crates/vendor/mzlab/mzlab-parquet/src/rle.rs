//! The RLE / bit-packed hybrid of Parquet: definition and repetition levels, dictionary indices, boolean values in the RLE encoding.
use crate::{Error, Result};

/// Reads the unsigned varint at `*at`.
pub(crate) fn varint(b: &[u8], at: &mut usize) -> Result<u64> {
    let (mut v, mut shift) = (0u64, 0u32);
    loop {
        let byte = *b.get(*at).ok_or_else(|| Error::damaged("varint cut"))?;
        *at += 1;
        if shift > 63 {
            return Err(Error::damaged("varint too long"));
        }
        v |= u64::from(byte & 0x7f) << shift;
        if byte & 0x80 == 0 {
            return Ok(v);
        }
        shift += 7;
    }
}

/// `count` values of `width` bits each, packed LSB first from `b`, appended to `out`.
pub(crate) fn unpack(b: &[u8], width: u32, count: usize, out: &mut Vec<u64>) -> Result<()> {
    if width == 0 {
        out.resize(out.len() + count, 0);
        return Ok(());
    }
    let need = (count as u64 * u64::from(width)).div_ceil(8);
    if width > 64 || need > b.len() as u64 {
        return Err(Error::damaged("bit-packed run cut"));
    }
    let (mut acc, mut bits, mut at) = (0u128, 0u32, 0usize);
    let mask = if width == 64 {
        u64::MAX
    } else {
        (1u64 << width) - 1
    };
    for _ in 0..count {
        while bits < width {
            acc |= u128::from(b[at]) << bits;
            at += 1;
            bits += 8;
        }
        out.push((acc as u64) & mask);
        acc >>= width;
        bits -= width;
    }
    Ok(())
}

/// `count` values of the hybrid in `b` (no length prefix) with bit width `width`; `b` may hold more bytes than the runs use.
pub(crate) fn hybrid(b: &[u8], width: u32, count: usize) -> Result<Vec<u32>> {
    if width > 32 {
        return Err(Error::damaged("hybrid width above 32"));
    }
    let mut out: Vec<u64> = Vec::with_capacity(count.min(1 << 20));
    let (mut at, bytes) = (0usize, width.div_ceil(8) as usize);
    while out.len() < count {
        let h = varint(b, &mut at)?;
        let left = count - out.len();
        if h & 1 == 0 {
            let run = usize::try_from(h >> 1)
                .map_err(|_| Error::damaged("run length"))?
                .min(left);
            let raw = b
                .get(at..at + bytes)
                .ok_or_else(|| Error::damaged("RLE run cut"))?;
            at += bytes;
            let v = raw.iter().rev().fold(0u64, |a, x| (a << 8) | u64::from(*x));
            out.resize(out.len() + run, v);
        } else {
            let groups = usize::try_from(h >> 1).map_err(|_| Error::damaged("run length"))?;
            let n = groups
                .checked_mul(8)
                .ok_or_else(|| Error::damaged("run length"))?;
            let len = n.checked_mul(width as usize).map_or(usize::MAX, |v| v / 8);
            let slice = b
                .get(at..at.saturating_add(len))
                .ok_or_else(|| Error::damaged("bit-packed run cut"))?;
            at += len;
            let take = n.min(left);
            unpack(slice, width, take, &mut out)?;
        }
    }
    Ok(out.into_iter().map(|v| v as u32).collect())
}

/// Bits needed for a value up to `max`.
pub(crate) fn width_for(max: u16) -> u32 {
    16 - max.leading_zeros()
}
