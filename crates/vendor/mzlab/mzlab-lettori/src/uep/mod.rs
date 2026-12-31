//! `.uep` packages (docs/agenti/waters-uep.md): the runs that Waters UNIFI and waters_connect export from their database, with the raw spectra.
//! `package`: the parts of the file and which injection each belongs to; `channels`: what the XML says of the channels and the columns of their streams;
//! `lzrw3`: the packing of the points; `curve`: position on the detector to m/z; `lock`: the lock mass correction; `run`: the scans of one injection;
//! `reader`: the `Reader`; `doc`: the method and the mzML header. The layout was worked out from a public package; no code of the maker is used.
mod channels;
mod curve;
mod doc;
mod lock;
mod lzrw3;
mod package;
pub mod reader;
mod run;

use mzlab_core::error::Error;

/// A part of the file that is damaged or in a layout this program does not know; `detail` is for the CLI.
fn broken(detail: impl std::fmt::Display) -> Error {
    Error::new("err.file.uepDamaged").with("detail", detail)
}
