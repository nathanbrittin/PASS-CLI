//! Bruker `.d` folders with `analysis.baf` (docs/agenti/bruker-baf.md): the Q-TOFs outside the timsTOF line (micrOTOF, maXis, impact, compact) and the FT-ICR apex and solariX.
//! `records`: the chain of records and the acquisition header; `blocks`: profile and line data; `calib`: sample index to m/z; `reader`: the `Reader`; `header`: method and mzML header.
//! The layout follows the open description of the BAF module of OpenReadout (MIT OR Apache-2.0, THIRD-PARTY-LICENSES.md); no vendor library is used.
pub(crate) mod blocks;
pub(crate) mod calib;
#[cfg(test)]
#[path = "../../tests/common_baf/mod.rs"]
mod common_baf;
pub(crate) mod header;
mod listing;
mod offsets;
pub mod reader;
mod records;
mod row;
mod salvage;

#[cfg(feature = "tutte")]
pub(crate) use records::POINTERS;

use mzlab_core::error::Error;

/// A part of `analysis.baf` that is damaged or in a layout this program does not know; `detail` is for the CLI.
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
fn u64_at(b: &[u8], at: usize) -> Option<u64> {
    bytes(b, at).map(u64::from_le_bytes)
}
fn f32_at(b: &[u8], at: usize) -> Option<f32> {
    bytes(b, at).map(f32::from_le_bytes)
}
fn f64_at(b: &[u8], at: usize) -> Option<f64> {
    bytes(b, at).map(f64::from_le_bytes)
}
/// Where `pat` starts in `b`, from `from` on.
fn find(b: &[u8], from: usize, pat: &[u8]) -> Option<usize> {
    let i = b.get(from..)?.windows(pat.len()).position(|w| w == pat)?;
    Some(from + i)
}
