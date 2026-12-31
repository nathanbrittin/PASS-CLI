//! `.iarc` files (docs/agenti/iarc.md), the archives of ionOS and IonVantage, the programs of the Elementar and Isoprime isotope-ratio instruments: a zip with one HDF5 file for each
//! acquisition of a gas and XML documents. `bags`: the XML and its lists of named values; `list`: the processing list (which mass each collector measures, the results of the maker);
//! `task`: one sample of the sequence; `points`: the HDF5 file of an acquisition; `reader`: the entry.
//! The layout was worked out on a public file and checked against the values another free program gives for it; no code of it is used.
mod bags;
mod list;
mod points;
pub mod reader;
mod task;

use mzlab_core::error::Error;

/// A part of the archive that is damaged or in a layout this program does not know; `detail` is for the CLI.
fn broken(detail: impl std::fmt::Display) -> Error {
    Error::new("err.file.iarcDamaged").with("detail", detail)
}
