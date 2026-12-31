//! Bruker `.d` folders with `Analysis.yep` (docs/agenti/bruker-yep.md): the ion traps of the esquire, HCT and amaZon series.
//! `blocks`: the chain of compressed blocks; `params`: the dictionary of the parameters and the texts; `spectrum`: the points and the values of one spectrum; `reader`: the `Reader`;
//! `header`: method and mzML header. The layout was worked out from public files compared with the mzML the maker's library wrote of one; no code of another reader is used.
mod blocks;
mod header;
mod params;
pub mod reader;
mod spectrum;

#[cfg(feature = "tutte")]
pub(crate) use blocks::MAGIC;

use mzlab_core::error::Error;

/// A part of `Analysis.yep` that is damaged or in a layout this program does not know; `detail` is for the CLI.
fn broken(detail: impl std::fmt::Display) -> Error {
    Error::new("err.file.brukerDamaged").with("detail", detail)
}

/// Little-endian values at a byte offset, `None` past the end.
fn bytes<const N: usize>(b: &[u8], at: usize) -> Option<[u8; N]> {
    b.get(at..at.checked_add(N)?)?.try_into().ok()
}
fn u16_at(b: &[u8], at: usize) -> Option<u16> {
    bytes(b, at).map(u16::from_le_bytes)
}
fn u32_at(b: &[u8], at: usize) -> Option<u32> {
    bytes(b, at).map(u32::from_le_bytes)
}
fn i32_at(b: &[u8], at: usize) -> Option<i32> {
    bytes(b, at).map(i32::from_le_bytes)
}
fn f32_at(b: &[u8], at: usize) -> Option<f32> {
    bytes(b, at).map(f32::from_le_bytes)
}
