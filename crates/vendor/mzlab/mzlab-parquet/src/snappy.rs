//! Snappy raw block decoder (the framing-free format Parquet uses) and the LZ4 raw block decoder.
use crate::rle::varint;
use crate::{Error, Result};

fn cut() -> Error {
    Error::damaged("compressed page cut")
}

pub(crate) fn snappy(b: &[u8], expected: usize) -> Result<Vec<u8>> {
    let mut at = 0usize;
    let n = varint(b, &mut at)? as usize;
    if n != expected {
        return Err(Error::damaged(
            "snappy length disagrees with the page header",
        ));
    }
    let mut out = Vec::with_capacity(n);
    while out.len() < n {
        let tag = *b.get(at).ok_or_else(cut)?;
        at += 1;
        match tag & 3 {
            0 => {
                let mut len = usize::from(tag >> 2);
                if len >= 60 {
                    let extra = len - 59;
                    let raw = b.get(at..at + extra).ok_or_else(cut)?;
                    at += extra;
                    len = raw
                        .iter()
                        .rev()
                        .fold(0usize, |a, x| (a << 8) | usize::from(*x));
                }
                len += 1;
                out.extend_from_slice(b.get(at..at.saturating_add(len)).ok_or_else(cut)?);
                at += len;
            }
            t => {
                let (len, off) = match t {
                    1 => {
                        let o =
                            (usize::from(tag >> 5) << 8) | usize::from(*b.get(at).ok_or_else(cut)?);
                        at += 1;
                        (usize::from((tag >> 2) & 7) + 4, o)
                    }
                    2 => {
                        let r = b.get(at..at + 2).ok_or_else(cut)?;
                        at += 2;
                        (
                            usize::from(tag >> 2) + 1,
                            usize::from(u16::from_le_bytes([r[0], r[1]])),
                        )
                    }
                    _ => {
                        let r = b.get(at..at + 4).ok_or_else(cut)?;
                        at += 4;
                        (
                            usize::from(tag >> 2) + 1,
                            u32::from_le_bytes([r[0], r[1], r[2], r[3]]) as usize,
                        )
                    }
                };
                copy_back(&mut out, off, len)?;
            }
        }
        if out.len() > n {
            return Err(Error::damaged("snappy output longer than declared"));
        }
    }
    Ok(out)
}

fn copy_back(out: &mut Vec<u8>, off: usize, len: usize) -> Result<()> {
    if off == 0 || off > out.len() {
        return Err(Error::damaged("copy before the start of the output"));
    }
    for _ in 0..len {
        out.push(out[out.len() - off]);
    }
    Ok(())
}

pub(crate) fn lz4_block(b: &[u8], expected: usize) -> Result<Vec<u8>> {
    let longer = || Error::damaged("lz4 output longer than declared");
    let (mut out, mut at) = (Vec::with_capacity(expected), 0usize);
    while at < b.len() {
        let token = b[at];
        at += 1;
        let mut lit = usize::from(token >> 4);
        if lit == 15 {
            loop {
                let x = *b.get(at).ok_or_else(cut)?;
                at += 1;
                lit += usize::from(x);
                if x != 255 {
                    break;
                }
            }
        }
        let literals = b.get(at..at.saturating_add(lit)).ok_or_else(cut)?;
        if lit > expected - out.len() {
            return Err(longer());
        }
        out.extend_from_slice(literals);
        at += lit;
        if at >= b.len() {
            break;
        }
        let r = b.get(at..at + 2).ok_or_else(cut)?;
        at += 2;
        let off = usize::from(u16::from_le_bytes([r[0], r[1]]));
        let mut len = usize::from(token & 15);
        if len == 15 {
            loop {
                let x = *b.get(at).ok_or_else(cut)?;
                at += 1;
                len += usize::from(x);
                if x != 255 {
                    break;
                }
            }
        }
        // checked before the copy: a long match cannot grow the output past the size the header declares
        if len + 4 > expected - out.len() {
            return Err(longer());
        }
        copy_back(&mut out, off, len + 4)?;
    }
    if out.len() != expected {
        return Err(cut());
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn an_lz4_block_must_come_to_the_declared_size() {
        let lit = [0x30, b'A', b'B', b'C'];
        assert_eq!(lz4_block(&lit, 3).unwrap(), b"ABC");
        assert!(lz4_block(&lit, 100).is_err(), "shorter");
        assert!(lz4_block(&lit, 2).is_err(), "longer literals");
        // the literal A, then a match of 4 + 6 bytes at distance 1, then the literal B
        let run = [0x16, b'A', 1, 0, 0x10, b'B'];
        assert_eq!(lz4_block(&run, 12).unwrap(), b"AAAAAAAAAAAB");
        for n in [0, 1, 10, 11, 13] {
            assert!(lz4_block(&run, n).is_err(), "{n}");
        }
        assert!(lz4_block(&[], 0).unwrap().is_empty());
        assert!(lz4_block(&[], 1).is_err());
    }
}
