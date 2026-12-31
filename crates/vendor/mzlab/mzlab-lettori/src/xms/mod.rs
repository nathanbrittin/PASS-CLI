//! `.xms` files (docs/agenti/varian-xms.md): the runs of the triple quadrupoles of Varian and Bruker that MS Workstation writes, and `sms`, the older `.sms` files
//! of its ion traps (docs/agenti/varian-sms.md), the same container with other scans.
//! `parts`: the directory of the file and the head of `MSData`; `scans`: the records of the scans, and which are spectra, transitions or single ions; `traces`: the
//! chromatograms; `log`: what `LogFile` says of the instrument; `reader`: the `Reader`. The layout was worked out from public files, two of them with the
//! CDF export of the maker's program; no code of another reader is used.
mod log;
mod parts;
pub mod reader;
mod scans;
mod sms;
mod traces;

use mzlab_core::error::Error;

/// A part of the file that is damaged or in a layout this program does not know; `detail` is for the CLI.
fn broken(detail: impl std::fmt::Display) -> Error {
    Error::new("err.file.xmsDamaged").with("detail", detail)
}

fn u16_at(b: &[u8], at: usize) -> u16 {
    let v = b.get(at..at + 2).and_then(|v| v.try_into().ok());
    v.map_or(0, u16::from_le_bytes)
}

fn u32_at(b: &[u8], at: usize) -> u32 {
    let v = b.get(at..at + 4).and_then(|v| v.try_into().ok());
    v.map_or(0, u32::from_le_bytes)
}

fn f64_at(b: &[u8], at: usize) -> f64 {
    let v = b.get(at..at + 8).and_then(|v| v.try_into().ok());
    v.map_or(0.0, f64::from_le_bytes)
}
