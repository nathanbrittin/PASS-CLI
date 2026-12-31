//! DELTA_BINARY_PACKED and the two byte-array encodings built on it, BYTE_STREAM_SPLIT.
use crate::rle::{unpack, varint};
use crate::{Error, Result};

fn zigzag(b: &[u8], at: &mut usize) -> Result<i64> {
    let v = varint(b, at)?;
    Ok(((v >> 1) as i64) ^ -((v & 1) as i64))
}

/// The integers of a DELTA_BINARY_PACKED stream and the bytes it takes.
pub(crate) fn binary_packed(b: &[u8], limit: usize) -> Result<(Vec<i64>, usize)> {
    let mut at = 0usize;
    let block = varint(b, &mut at)? as usize;
    let minis = varint(b, &mut at)? as usize;
    let total = varint(b, &mut at)? as usize;
    let mut cur = zigzag(b, &mut at)?;
    if total > limit
        || minis == 0
        || block == 0
        || !block.is_multiple_of(minis)
        || !(block / minis).is_multiple_of(8)
    {
        return Err(Error::damaged("delta header"));
    }
    let per = block / minis;
    let mut out = Vec::with_capacity(total.min(1 << 20));
    if total > 0 {
        out.push(cur);
    }
    while out.len() < total {
        let min = zigzag(b, &mut at)?;
        let widths = b
            .get(at..at + minis)
            .ok_or_else(|| Error::damaged("delta widths cut"))?
            .to_vec();
        at += minis;
        for w in widths {
            if out.len() >= total {
                break;
            }
            let bytes = per * usize::from(w) / 8;
            let slice = b
                .get(at..at + bytes)
                .ok_or_else(|| Error::damaged("delta miniblock cut"))?;
            at += bytes;
            let mut deltas = Vec::with_capacity(per);
            unpack(slice, u32::from(w), per, &mut deltas)?;
            for d in deltas {
                if out.len() >= total {
                    break;
                }
                cur = cur.wrapping_add(min).wrapping_add(d as i64);
                out.push(cur);
            }
        }
    }
    Ok((out, at))
}

/// DELTA_LENGTH_BYTE_ARRAY: the lengths, then the bytes. Returns `(data, ends, bytes used)`.
pub(crate) fn length_bytes(b: &[u8], limit: usize) -> Result<(Vec<u8>, Vec<usize>, usize)> {
    let (lens, used) = binary_packed(b, limit)?;
    let (mut data, mut ends, mut at) = (Vec::new(), Vec::with_capacity(lens.len()), used);
    for l in lens {
        let n = usize::try_from(l).map_err(|_| Error::damaged("negative length"))?;
        data.extend_from_slice(
            b.get(at..at.saturating_add(n))
                .ok_or_else(|| Error::damaged("delta bytes cut"))?,
        );
        at += n;
        ends.push(data.len());
    }
    Ok((data, ends, at))
}

/// DELTA_BYTE_ARRAY: prefix lengths, then the suffixes as DELTA_LENGTH_BYTE_ARRAY.
pub(crate) fn byte_array(b: &[u8], limit: usize) -> Result<(Vec<u8>, Vec<usize>)> {
    let (prefixes, used) = binary_packed(b, limit)?;
    let (suffix, sends, _) = length_bytes(b.get(used..).unwrap_or(&[]), limit)?;
    if prefixes.len() != sends.len() {
        return Err(Error::damaged("delta byte array: lengths disagree"));
    }
    let (mut data, mut ends, mut prev, mut s) = (
        Vec::new(),
        Vec::with_capacity(sends.len()),
        (0usize, 0usize),
        0usize,
    );
    for (p, e) in prefixes.iter().zip(&sends) {
        let p = usize::try_from(*p).map_err(|_| Error::damaged("negative prefix"))?;
        if p > prev.1 - prev.0 {
            return Err(Error::damaged("prefix longer than the previous value"));
        }
        let start = data.len();
        data.extend_from_within(prev.0..prev.0 + p);
        data.extend_from_slice(&suffix[s..*e]);
        s = *e;
        prev = (start, data.len());
        ends.push(data.len());
    }
    Ok((data, ends))
}

/// BYTE_STREAM_SPLIT of `n` values of `width` bytes: stream k holds byte k of every value.
pub(crate) fn stream_split(b: &[u8], n: usize, width: usize) -> Result<Vec<u8>> {
    if b.len() < n * width {
        return Err(Error::damaged("byte stream split cut"));
    }
    let mut out = vec![0u8; n * width];
    for k in 0..width {
        for i in 0..n {
            out[i * width + k] = b[k * n + i];
        }
    }
    Ok(out)
}
