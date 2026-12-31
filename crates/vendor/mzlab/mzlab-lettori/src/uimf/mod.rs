//! `.UIMF` files (docs/agenti/uimf.md): the ion-mobility runs of the instruments built at PNNL, a SQLite database (read by `bruker::sqlite_min`).
//! `tables`: the parameters of the run and of the frames, old and new layout; `points`: the bins of one scan; `reader`: the `Reader`, a frame as one spectrum with the
//! drift time of every point; `header`: method and mzML header. Written from the public files and the description of the format; no code of another reader is used.
mod header;
mod points;
pub mod reader;
mod tables;

use mzlab_core::error::Error;

/// A part of the file that is damaged or in a layout this program does not know; `detail` is for the CLI.
fn broken(detail: impl std::fmt::Display) -> Error {
    Error::new("err.file.uimfDamaged").with("detail", detail)
}

/// An error of the SQLite reader, which names the Bruker folder it was written for, said of this file.
fn own(e: Error) -> Error {
    if e.key != "err.file.brukerDamaged" {
        return e;
    }
    let detail = e.params.iter().find(|p| p.0 == "detail");
    broken(detail.map_or("database", |p| p.1.as_str()))
}
