//! Isodat files (docs/agenti/isodat.md), the program of the Thermo isotope-ratio instruments (Delta, MAT 252 and 253, 253 Ultra): `.dxf` and `.cf` (continuous flow),
//! `.did` and `.caf` (dual inlet), `.scn` (scans). `parts`: the texts and numbers of the serialised objects; `flow`, `inlet`, `scan`: the traces of each kind of file;
//! `cups`: the masses of the collectors; `table`: the peak table and the results of the maker; `info`: the sample, the date, the messages; `reader`: the entry.
//! The layout was worked out on public files and checked against the values another free program gives for them; no code of it is used.
mod cups;
mod flow;
mod info;
mod inlet;
mod parts;
pub mod reader;
mod scan;
mod table;

use mzlab_core::error::Error;

/// A part of the file that is damaged or in a layout this program does not know; `detail` is for the CLI.
fn broken(detail: impl std::fmt::Display) -> Error {
    Error::new("err.file.isodatDamaged").with("detail", detail)
}
