//! A minimal Parquet reader, and with the feature `write` a writer (`write`), written from the Apache Parquet format specification (no Arrow, no C library, no memory map).
//! `ParquetFile::open` reads the footer; `read_chunk` decodes one column chunk of one row group into definition levels, repetition levels and values.
//! Read by byte ranges from a `Source`, so a file in OPFS is never loaded whole. Not carried (each an `Error::Unsupported`): encrypted files, the codecs
//! LZO, Brotli and Hadoop LZ4, the old bit-packed level encoding and a page index. Every size comes from the file and is checked first (`Limits`).
mod codec;
#[cfg(not(feature = "zstd"))]
pub use codec::{set_zstd, ZstdFn};
mod column;
mod delta;
mod meta;
mod rle;
mod snappy;
mod thrift;
mod values;
#[cfg(feature = "write")]
pub mod write;

pub use column::Column;
pub use meta::{ColumnChunk, FileMeta, Leaf, Phys, RowGroup, Stats};
pub use values::{Bytes, Values};

use std::fmt;

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Error {
    /// The bytes are not a valid Parquet file (or are cut, or lie about a size).
    Damaged(String),
    /// A valid feature of Parquet that this reader does not carry.
    Unsupported(String),
    /// The source failed.
    Io(String),
    /// A size in the file is beyond `Limits`.
    Memory(String),
    /// A page is zstd and this build has no decoder (feature `zstd` off) and none installed with `set_zstd`.
    NeedZstd,
}

impl Error {
    pub fn damaged(why: impl Into<String>) -> Error {
        Error::Damaged(why.into())
    }
    pub fn unsupported(why: impl Into<String>) -> Error {
        Error::Unsupported(why.into())
    }
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Error::Damaged(s) | Error::Unsupported(s) | Error::Io(s) | Error::Memory(s) => {
                f.write_str(s)
            }
            Error::NeedZstd => f.write_str("a zstd page and no zstd decoder in this build"),
        }
    }
}

impl std::error::Error for Error {}

pub type Result<T> = std::result::Result<T, Error>;

/// Bytes at an offset (a file, a slice, a JS callback).
pub trait Source {
    fn len(&self) -> u64;
    fn is_empty(&self) -> bool {
        self.len() == 0
    }
    fn read_at(&mut self, off: u64, buf: &mut [u8]) -> Result<()>;
}

impl Source for Vec<u8> {
    fn len(&self) -> u64 {
        self.as_slice().len() as u64
    }
    fn read_at(&mut self, off: u64, buf: &mut [u8]) -> Result<()> {
        let start = usize::try_from(off).map_err(|_| Error::Io("offset".into()))?;
        let end = start.checked_add(buf.len()).filter(|e| *e <= self.len());
        let end = end.ok_or_else(|| Error::Io("read past the end".into()))?;
        buf.copy_from_slice(&self[start..end]);
        Ok(())
    }
}

/// Caps on what a file may ask for: a size that the file declares and that is beyond them is `Error::Memory`.
#[derive(Debug, Clone, Copy)]
pub struct Limits {
    /// Bytes of one decompressed page (and of one dictionary).
    pub page: usize,
    /// Values of one column chunk.
    pub values: usize,
    /// Bytes of the footer.
    pub footer: usize,
}

impl Default for Limits {
    fn default() -> Limits {
        Limits {
            page: 256 << 20,
            values: 1 << 28,
            footer: 64 << 20,
        }
    }
}

/// An open Parquet file: the footer is in memory, the columns are read on request.
pub struct ParquetFile<S: Source> {
    src: S,
    pub meta: FileMeta,
    limits: Limits,
}

impl<S: Source> ParquetFile<S> {
    pub fn open(mut src: S, limits: Limits) -> Result<ParquetFile<S>> {
        let meta = meta::read_footer(&mut src, &limits)?;
        Ok(ParquetFile { src, meta, limits })
    }

    /// The key-value metadata of the footer.
    pub fn kv(&self, key: &str) -> Option<&str> {
        self.meta
            .kv
            .iter()
            .find(|(k, _)| k == key)
            .map(|(_, v)| v.as_str())
    }

    /// The leaf whose path (names below the root, joined by `.`) is `path`.
    pub fn leaf(&self, path: &str) -> Option<usize> {
        self.meta
            .leaves
            .iter()
            .position(|l| l.path.join(".") == path)
    }

    /// The whole column `leaf`: every row group, one after the other (an empty file gives a column without entries).
    pub fn read_all(&mut self, leaf: usize) -> Result<Column> {
        let n = self.meta.row_groups.len();
        let mut parts = Vec::with_capacity(n);
        for g in 0..n {
            parts.push(self.read_chunk(g, leaf)?);
        }
        let mut c = Column::concat(parts);
        c.max_def = self.meta.leaves.get(leaf).map_or(0, |l| l.max_def);
        Ok(c)
    }

    /// One column chunk of one row group, decoded.
    pub fn read_chunk(&mut self, row_group: usize, leaf: usize) -> Result<Column> {
        let rg = self
            .meta
            .row_groups
            .get(row_group)
            .ok_or_else(|| Error::damaged("row group out of range"))?;
        let chunk = rg
            .columns
            .get(leaf)
            .ok_or_else(|| Error::damaged("column out of range"))?;
        let l = self
            .meta
            .leaves
            .get(leaf)
            .ok_or_else(|| Error::damaged("column out of range"))?;
        column::read_chunk(&mut self.src, chunk, l, &self.limits)
    }
}
