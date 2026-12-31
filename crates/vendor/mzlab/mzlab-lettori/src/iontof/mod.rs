//! The files of the IONTOF secondary ion mass spectrometers (SurfaceLab; docs/agenti/iontof.md): `.itm` (the raw run), `.ita` (the maker's analysis of it), `.itmx` and `.itax`
//! (the same two of SurfaceLab 7), with the time-of-flight analyser or the Orbitrap.
//! `tree`: the blocks they are all made of; `props`: the settings; `find`: where the spectra are; `run`: how they decode; `reader`: the `Reader`; `header`: method and mzML header.
//! The layout was worked out from public files and from the free library pySPM; no code of another reader is used.
mod find;
mod header;
mod props;
pub mod reader;
mod run;
mod tree;

use mzlab_core::error::Error;

/// A part of the file that is damaged or in a layout this program does not know; `detail` is for the CLI.
fn broken(detail: impl std::fmt::Display) -> Error {
    Error::new("err.file.iontofDamaged").with("detail", detail)
}

fn u32_at(b: &[u8], at: usize) -> Option<u32> {
    let end = at.checked_add(4)?;
    Some(u32::from_le_bytes(b.get(at..end)?.try_into().ok()?))
}

fn u64_at(b: &[u8], at: usize) -> Option<u64> {
    let end = at.checked_add(8)?;
    Some(u64::from_le_bytes(b.get(at..end)?.try_into().ok()?))
}

fn f64_at(b: &[u8], at: usize) -> Option<f64> {
    u64_at(b, at).map(f64::from_bits)
}
