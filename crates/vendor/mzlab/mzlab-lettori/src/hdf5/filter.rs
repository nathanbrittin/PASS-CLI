//! The filters of a chunk, undone in reverse order: deflate, shuffle, Fletcher-32 (its 4 checksum bytes are verified, then dropped) and zstd (id 32015, through `zstd_hook`).
use super::object::Filter;
use super::{bad, File};
use mzlab_core::error::{Error, Result};
use std::io::Read;

const DEFLATE: u16 = 1;
const SHUFFLE: u16 = 2;
const FLETCHER32: u16 = 3;
const ZSTD: u16 = 32015;

impl File {
    /// The chunk as stored (`raw`) back to its plain bytes; `mask` has a bit set for each filter the writer skipped for this chunk; `plain` is the size it must come to.
    pub(crate) fn unfilter(
        &self,
        mut raw: Vec<u8>,
        filters: &[Filter],
        mask: u32,
        plain: u64,
    ) -> Result<Vec<u8>> {
        for (i, f) in filters.iter().enumerate().rev() {
            if i < 32 && mask & (1 << i) != 0 {
                continue;
            }
            raw = match f.id {
                DEFLATE => inflate(&raw, plain)?,
                SHUFFLE => unshuffle(&raw, f.values.first().copied().unwrap_or(1) as usize),
                FLETCHER32 => verified(raw)?,
                ZSTD => crate::zstd_hook::unpack(&raw, plain)?,
                id if f.optional => {
                    let _ = id;
                    raw
                }
                id => return Err(bad(format!("filter {id}"))),
            };
        }
        Ok(raw)
    }
}

/// The chunk without its 4 checksum bytes, once they agree with the data.
pub(super) fn verified(mut raw: Vec<u8>) -> Result<Vec<u8>> {
    let n = raw
        .len()
        .checked_sub(4)
        .ok_or_else(|| bad("chunk shorter than its checksum"))?;
    let stored = [raw[n], raw[n + 1], raw[n + 2], raw[n + 3]];
    let sum = fletcher32(&raw[..n]).to_le_bytes();
    // HDF5 before 1.6.3 wrote the two bytes of each half swapped on little-endian machines, and the library still reads those files
    if stored != sum && stored != [sum[1], sum[0], sum[3], sum[2]] {
        return Err(Error::new("err.file.zlib").with("detail", "a chunk fails its checksum"));
    }
    raw.truncate(n);
    Ok(raw)
}

/// The Fletcher-32 of the HDF5 library (`H5_checksum_fletcher32`): big-endian 16-bit words, an odd last byte is the high half of a word.
pub(super) fn fletcher32(b: &[u8]) -> u32 {
    let fold = |x: u32| (x & 0xffff) + (x >> 16);
    let (mut low, mut high) = (0u32, 0u32);
    // 360 words are the most that cannot overflow the sums
    for block in b.chunks(720) {
        for w in block.chunks(2) {
            low += (u32::from(w[0]) << 8) | u32::from(w.get(1).copied().unwrap_or(0));
            high += low;
        }
        (low, high) = (fold(low), fold(high));
    }
    (fold(high) << 16) | fold(low)
}

/// A zlib stream of at most `cap` bytes (the chunk's own size: more is a damaged or hostile file).
pub(super) fn inflate(raw: &[u8], cap: u64) -> Result<Vec<u8>> {
    let mut out = Vec::new();
    flate2::read::ZlibDecoder::new(raw)
        .take(cap + 1)
        .read_to_end(&mut out)
        .map_err(|e| Error::new("err.file.zlib").with("detail", e))?;
    if out.len() as u64 > cap {
        return Err(bad("deflated chunk larger than its size"));
    }
    Ok(out)
}

/// The inverse of the HDF5 shuffle: byte `j` of every element is stored together.
pub(super) fn unshuffle(b: &[u8], size: usize) -> Vec<u8> {
    if size < 2 || b.len() < size {
        return b.to_vec();
    }
    let n = b.len() / size;
    let mut out = vec![0u8; b.len()];
    for j in 0..size {
        for i in 0..n {
            out[i * size + j] = b[j * n + i];
        }
    }
    // the tail that is not a whole element is stored as it is
    out[n * size..].copy_from_slice(&b[n * size..]);
    out
}
