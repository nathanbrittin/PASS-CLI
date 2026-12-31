//! A minimal read-only HDF5 reader (family `hdf5`, docs/agenti/readers-hdf5.md): only what mzMLb, mz5 and the runs of MOBILion (`mbi`) and TOFWERK (`tofwerk`) need, written from the HDF5 file format specification.
//! Superblock 0-3, object headers 1 and 2, groups by symbol table or link messages, attributes in the header, both also in a fractal heap (`dense`), datasets that are compact, contiguous or chunked (layouts 1 to 3, B-tree v1 index)
//! with the deflate, shuffle and Fletcher-32 filters (and zstd through `zstd_hook`). Anything else is refused with `err.file.notThisFormat` naming the feature, never read wrongly.
//! Every size and address is checked against the file and against `Limits` before it allocates or reads: a damaged file is an error, not a panic or a huge buffer.
use mzlab_core::error::{Error, Result};
use mzlab_core::idxread::ReadAt;
use mzlab_core::readers::Limits;

mod attr;
mod data;
mod dense;
mod filter;
pub mod mz5;
mod mz5_run;
pub mod mzmlb;
mod object;
mod tree;
pub mod value;

pub use data::Dataset;
pub use object::Dtype;

/// The signature that starts every HDF5 file (and a netCDF-4 one).
pub const MAGIC: [u8; 8] = *b"\x89HDF\r\n\x1a\n";

/// The one error of this reader: the file is not valid HDF5 or uses something this reader does not carry; `detail` says what (English, for the CLI and the log).
/// The key is `err.file.notThisFormat` ("the start of {name} is not that of a {ext} file: copy again"); the format layers add `name`, `size` and `ext` (`named`).
pub(crate) fn bad(detail: impl ToString) -> Error {
    Error::new(NOT_THIS_FORMAT).with("detail", detail)
}

pub(crate) const NOT_THIS_FORMAT: &str = "err.file.notThisFormat";

/// `e` with the file's name, size and format when it is the error of `bad` (other errors, such as a failed read or the memory budget, pass unchanged).
pub(crate) fn named(e: Error, name: &str, size: u64, ext: &str) -> Error {
    if e.key == NOT_THIS_FORMAT {
        e.with("name", name).with("size", size).with("ext", ext)
    } else {
        e
    }
}

/// A bounds-checked reader of little-endian numbers over a byte slice.
pub(crate) struct Cur<'a> {
    pub b: &'a [u8],
    pub p: usize,
}

impl<'a> Cur<'a> {
    pub fn new(b: &'a [u8]) -> Self {
        Cur { b, p: 0 }
    }
    pub fn take(&mut self, n: usize) -> Result<&'a [u8]> {
        let end = self.p.checked_add(n).ok_or_else(|| bad("overflow"))?;
        let s = self
            .b
            .get(self.p..end)
            .ok_or_else(|| bad("structure cut short"))?;
        self.p = end;
        Ok(s)
    }
    pub fn skip(&mut self, n: usize) -> Result<()> {
        self.take(n).map(|_| ())
    }
    /// An unsigned integer of `n` bytes (1 to 8).
    pub fn uint(&mut self, n: usize) -> Result<u64> {
        let s = self.take(n)?;
        Ok(s.iter().rev().fold(0u64, |a, &x| (a << 8) | u64::from(x)))
    }
    pub fn u8(&mut self) -> Result<u8> {
        Ok(self.uint(1)? as u8)
    }
    pub fn u16(&mut self) -> Result<u16> {
        Ok(self.uint(2)? as u16)
    }
    pub fn u32(&mut self) -> Result<u32> {
        Ok(self.uint(4)? as u32)
    }
}

/// An open HDF5 file: the source, the sizes of its addresses and lengths, and the root group.
pub struct File {
    src: Box<dyn ReadAt>,
    size: u64,
    base: u64,
    pub(crate) osz: usize,
    pub(crate) lsz: usize,
    root: u64,
    /// The file is shorter than its superblock says: a copy cut short.
    pub(crate) cut: bool,
    pub(crate) limits: Limits,
    /// Global heap collections already read, by address (the strings and lists of a compound table).
    pub(crate) heaps: std::collections::HashMap<u64, Vec<u8>>,
}

impl File {
    pub fn open(mut src: Box<dyn ReadAt>, size: u64, limits: &Limits) -> Result<File> {
        // the superblock sits at 0 or, after a user block, at 512, 1024, 2048, ...
        let mut at = 0u64;
        let head = loop {
            let mut h = [0u8; 96];
            let n = (size.saturating_sub(at)).min(96) as usize;
            if n < 24 {
                return Err(bad("no superblock"));
            }
            src.read_at(at, &mut h[..n])?;
            if h[..8] == MAGIC {
                break h;
            }
            at = if at == 0 { 512 } else { at * 2 };
            if at >= size {
                return Err(bad("no superblock"));
            }
        };
        let (osz, lsz, root, end) = superblock(&head, at)?;
        let mut f = File {
            src,
            size,
            base: at,
            osz,
            lsz,
            root: 0,
            cut: end > size,
            limits: *limits,
            heaps: std::collections::HashMap::new(),
        };
        f.root = root;
        Ok(f)
    }

    /// `n` bytes at the file address `addr` (counted from the superblock).
    pub(crate) fn read(&mut self, addr: u64, n: u64) -> Result<Vec<u8>> {
        let end = addr.checked_add(n).ok_or_else(|| bad("address overflow"))?;
        if end > self.size.saturating_sub(self.base) {
            return Err(bad(format!("address {addr} past the end of the file")));
        }
        self.limits.fits(n)?;
        let mut b = Vec::new();
        b.try_reserve_exact(n as usize)
            .map_err(|_| Error::memory_budget())?;
        b.resize(n as usize, 0);
        self.src.read_at(self.base + addr, &mut b)?;
        Ok(b)
    }

    /// SHA-1 of the whole file.
    pub(crate) fn sha1(&mut self) -> Option<String> {
        mzlab_core::method::sha1_hex(&mut self.src, self.size).ok()
    }

    /// The "undefined address" of this file (all ones).
    pub(crate) fn undefined(&self) -> u64 {
        if self.osz >= 8 {
            u64::MAX
        } else {
            (1u64 << (8 * self.osz)) - 1
        }
    }
}

/// Offset size, length size, the address of the root object header and the size the file had when it was closed (its end-of-file address counts from the
/// start of the file; 0 when undefined) from the bytes of the superblock.
fn superblock(h: &[u8], at: u64) -> Result<(usize, usize, u64, u64)> {
    let mut c = Cur::new(h);
    c.skip(8)?;
    let version = c.u8()?;
    let (osz, lsz, root, end);
    match version {
        0 | 1 => {
            c.skip(4)?; // free space, root group, reserved, shared header versions
            osz = c.u8()? as usize;
            lsz = c.u8()? as usize;
            check_sizes(osz, lsz)?;
            c.skip(1 + 4 + 4)?; // reserved, group node K's, flags
            if version == 1 {
                c.skip(4)?;
            }
            let base = c.uint(osz)?;
            c.skip(osz)?; // free space address
            end = c.uint(osz)?;
            c.skip(osz)?; // driver information block
            c.skip(osz)?; // link name offset of the root entry
            root = c.uint(osz)?;
            if base != 0 && base != at {
                return Err(bad("base address that is not the superblock"));
            }
        }
        2 | 3 => {
            osz = c.u8()? as usize;
            lsz = c.u8()? as usize;
            check_sizes(osz, lsz)?;
            c.skip(1)?; // consistency flags
            let base = c.uint(osz)?;
            c.skip(osz)?; // extension address
            end = c.uint(osz)?;
            root = c.uint(osz)?;
            if base != 0 && base != at {
                return Err(bad("base address that is not the superblock"));
            }
        }
        v => return Err(bad(format!("superblock version {v}"))),
    }
    // an undefined address (all ones) says nothing
    let known = end.trailing_ones() as usize != 8 * osz;
    Ok((osz, lsz, root, if known { end } else { 0 }))
}

fn check_sizes(osz: usize, lsz: usize) -> Result<()> {
    if matches!(osz, 2 | 4 | 8) && matches!(lsz, 2 | 4 | 8) {
        Ok(())
    } else {
        Err(bad(format!("sizes of offsets {osz} and lengths {lsz}")))
    }
}

#[cfg(test)]
#[path = "tests.rs"]
mod tests;
