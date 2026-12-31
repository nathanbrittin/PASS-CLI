//! The arrays stored in 32 bits that are read as 64 (docs/agenti/mzidx-narrow.md, version 7): an m/z or intensity array of level 2 or above whose every value is
//! exactly one of 32 bits. Its place is made up, past the end of the file, and `Index::bytes`, which every read of the index goes through, widens what
//! is asked for there: whoever reads the section finds the 64-bit array it would have had, bit for bit.

use crate::error::{Error, Result};
use crate::idxread::{index_bytes, Index, ReadAt};
use crate::json::Value;

/// Where the widened arrays start: past the end of any file, before the shared ones (`idxshared`).
pub(crate) const WIDE: u64 = 1 << 50;
/// One narrowed array: where it is made up, where its 32-bit values are, and how many.
#[derive(Clone, Copy)]
pub(crate) struct Narrow {
    at: u64,
    real: u64,
    n: u64,
}

fn bad() -> Error {
    Error::new("error.badIndex")
}

/// The bytes at `off`: of the file, or of an array of `all` widened.
pub(crate) fn read(r: &mut dyn ReadAt, all: &[Narrow], off: u64, buf: &mut [u8]) -> Result<()> {
    // other made-up places lie further on (`idxshared`, `centroids::joined`): only those of `all` are widened here
    let end = all.last().map_or(0, |a| a.at + a.n * 8);
    if !(WIDE..end).contains(&off) {
        return index_bytes(r, off, buf);
    }
    let a = all.iter().rev().find(|a| a.at <= off).ok_or_else(bad)?;
    let from = off - a.at;
    if from + buf.len() as u64 > a.n * 8 {
        return Err(bad());
    }
    let (first, skip, len) = (from / 8, (from % 8) as usize, buf.len());
    if skip == 0 && len % 8 == 0 {
        return widen(r, a.real + first * 4, buf);
    }
    // a request that cuts a value (the reader asks for whole ones)
    let mut whole = vec![0u8; (skip + len).div_ceil(8) * 8];
    widen(r, a.real + first * 4, &mut whole)?;
    buf.copy_from_slice(&whole[skip..skip + len]);
    Ok(())
}

/// Fills `buf` (8 bytes a value) with the 32-bit values at `at`, widened, with one read: they are read into its second half and widened from the front,
/// which never overwrites a value not yet read.
fn widen(r: &mut dyn ReadAt, at: u64, buf: &mut [u8]) -> Result<()> {
    let half = buf.len() / 2;
    index_bytes(r, at, &mut buf[half..])?;
    for i in 0..buf.len() / 8 {
        let mut x = [0u8; 4];
        x.copy_from_slice(&buf[half + 4 * i..half + 4 * i + 4]);
        buf[8 * i..8 * i + 8].copy_from_slice(&f64::from(f32::from_le_bytes(x)).to_le_bytes());
    }
    Ok(())
}

impl<R: ReadAt> Index<R> {
    /// Gives the narrowed arrays (`narrow` of a section of the meta) their made-up places, for an index just opened. A section that shares its peaks
    /// takes those of its table (`find_shared`, which comes after).
    pub(crate) fn find_narrow(&mut self, meta: &Value, size: u64) -> Result<()> {
        let mut at = WIDE;
        let mut found = Vec::new();
        let sections = meta.get("sections").ok_or_else(bad)?.arr();
        for (s, section) in sections.iter().zip(&mut self.sections) {
            let Some(names) = s.get("narrow") else {
                continue;
            };
            if section.f4 {
                return Err(bad());
            }
            if s.get("shared").is_some() {
                continue;
            }
            for name in names.arr() {
                let k = match name.str() {
                    Some("mz") => 7,
                    Some("inten") => 8,
                    _ => return Err(bad()),
                };
                let (real, n) = (section.off[k], section.n_peaks);
                let end = n.checked_mul(4).and_then(|len| real.checked_add(len));
                if real >= WIDE || end.is_none_or(|end| end > size) {
                    return Err(bad());
                }
                found.push(Narrow { at, real, n });
                section.off[k] = at;
                at += n * 8;
            }
        }
        self.shared.narrow = found.into();
        Ok(())
    }
}

#[cfg(test)]
#[path = "narrow_tests.rs"]
mod tests;
