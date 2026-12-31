//! TofDaq files (docs/agenti/tofwerk.md): the `.h5` of the TOFWERK mass analysers, alone or inside the instruments of others (PTR-TOF, ICP-TOF, aerosol, SIMS), read by `hdf5`.
//! `run`: what the file holds, the times, the law of the masses; `reader`: the `Reader`; `header`: method and mzML header. The layout was worked out from public files
//! and from public descriptions; no code of another reader is used.
mod header;
pub mod reader;
mod run;

use crate::hdf5::NOT_THIS_FORMAT;
use mzlab_core::error::Error;

/// A part of the file that is damaged or in a layout this program does not know; `detail` is for the CLI.
fn broken(detail: impl std::fmt::Display) -> Error {
    Error::new("err.file.tofwerkDamaged").with("detail", detail)
}

/// An error of the HDF5 reader said of this file.
fn own(e: Error) -> Error {
    if !e.key.starts_with("err.file.") {
        return e;
    }
    let detail = e.params.iter().find(|p| p.0 == "detail");
    broken(match detail {
        Some(p) => p.1.as_str(),
        None if e.key == NOT_THIS_FORMAT => "HDF5",
        None => e.key,
    })
}
