//! The head checksum of a `.raw`: Adler-32 with seed 0 over `file[0 : min(len, 10 MiB)]`, the 4 bytes of the checksum itself (byte 148, the last field of
//! the first audit tag) counted as zeros. Found on public files of versions 50 to 66 (#5877). It finds damage in the first 10 MiB, not a cut after them:
//! a hint, never a reason to refuse a file.
use crate::error::Result;
use crate::reader::BinaryReader;
use std::io::{Read, Seek};

/// Where the checksum is stored.
pub const AT: u64 = 148;
/// How many bytes of the head it covers.
pub const SPAN: u64 = 10 * 1024 * 1024;
const MOD: u32 = 65_521;
/// Bytes after which the sums are reduced so `b` never overflows a `u32`.
const NMAX: usize = 5552;
/// Bytes read at once.
const BLOCK: usize = 64 * 1024;

fn update(sum: u32, data: &[u8]) -> u32 {
    let (mut a, mut b) = (sum & 0xffff, sum >> 16);
    for chunk in data.chunks(NMAX) {
        for &x in chunk {
            a += u32::from(x);
            b += a;
        }
        a %= MOD;
        b %= MOD;
    }
    (b << 16) | a
}

/// The checksum of the head of the stream (`len` bytes long), read in blocks; the position of `r` is not kept.
pub(crate) fn compute<R: Read + Seek>(r: &mut BinaryReader<R>, len: u64) -> Result<u32> {
    let end = len.min(SPAN);
    r.seek_to(0)?;
    let mut buf = vec![0u8; BLOCK];
    let (mut at, mut sum) = (0u64, 0u32);
    while at < end {
        let n = usize::try_from((end - at).min(BLOCK as u64)).unwrap_or(BLOCK);
        let block = &mut buf[..n];
        r.read_bytes_into(block)?;
        for k in AT.max(at)..(AT + 4).min(at + n as u64) {
            block[(k - at) as usize] = 0;
        }
        sum = update(sum, block);
        at += n as u64;
    }
    Ok(sum)
}

/// The checksum of a file in memory, by the same rule (for tests).
#[cfg(test)]
pub(crate) fn of_bytes(file: &[u8]) -> u32 {
    let mut head = file[..file.len().min(SPAN as usize)].to_vec();
    let top = head.len().min(AT as usize + 4);
    if top > AT as usize {
        head[AT as usize..top].fill(0);
    }
    update(0, &head)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    fn streamed(b: &[u8]) -> u32 {
        let mut r = BinaryReader::new(Cursor::new(b.to_vec()));
        compute(&mut r, b.len() as u64).unwrap()
    }

    #[test]
    fn adler_gives_the_zlib_value() {
        assert_eq!(update(1, b"Wikipedia"), 0x11E6_0398);
    }

    #[test]
    fn streamed_sum_equals_the_sum_in_memory() {
        let n = SPAN as usize + 1000;
        let b: Vec<u8> = (0..n).map(|i| (i * 31 % 251) as u8).collect();
        assert_eq!(streamed(&b), of_bytes(&b));
        assert_eq!(streamed(&b[..300]), of_bytes(&b[..300]));
        assert_eq!(streamed(&b[..150]), of_bytes(&b[..150]));
    }

    #[test]
    fn a_byte_inside_the_head_changes_it_a_byte_after_does_not() {
        let n = SPAN as usize + 1000;
        let b: Vec<u8> = (0..n).map(|i| (i % 253) as u8).collect();
        let base = streamed(&b);
        let mut stored_changed = b.clone();
        stored_changed[AT as usize] ^= 0xff;
        assert_eq!(streamed(&stored_changed), base, "the stored bytes count as zeros");
        let mut inside = b.clone();
        inside[SPAN as usize - 1] ^= 1;
        assert_ne!(streamed(&inside), base);
        let mut after = b;
        after[SPAN as usize + 10] ^= 1;
        assert_eq!(streamed(&after), base);
    }
}
