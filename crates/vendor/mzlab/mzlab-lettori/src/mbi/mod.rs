//! `.mbi` files (docs/agenti/mobilion-mbi.md): the runs of the MOBILion instruments (SLIM ion mobility before an Agilent Q-TOF), an HDF5 file (read by `hdf5`).
//! `frames`: the attributes of the run and of the frames, the law of the masses; `points`: the counts of a frame; `reader`: the `Reader`, a frame as one spectrum with the
//! drift time of every point; `header`: method and mzML header. The layout was worked out from public files; no code of another reader is used.
mod frames;
mod header;
mod points;
pub mod reader;

use crate::hdf5::NOT_THIS_FORMAT;
use mzlab_core::error::Error;

/// A part of the file that is damaged or in a layout this program does not know; `detail` is for the CLI.
fn broken(detail: impl std::fmt::Display) -> Error {
    Error::new("err.file.mbiDamaged").with("detail", detail)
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
