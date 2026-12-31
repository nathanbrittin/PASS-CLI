//! `.t2d` files (docs/agenti/sciex-t2d.md): one spectrum each, written by the MALDI TOF/TOF instruments of AB SCIEX (4700, 4800, 5800).
//! `spectrum`: the header, the packed counts and the flight time to m/z; `reader`: the `Reader`. The layout and the calibration come from public files compared with the
//! mzXML, the text and the peak lists the maker's programs wrote of them; no code of another reader is used.
pub mod reader;
mod spectrum;

use mzlab_core::error::Error;

/// A part of the file that is damaged or in a layout this program does not know; `detail` is for the CLI.
fn broken(detail: impl std::fmt::Display) -> Error {
    Error::new("err.file.t2dDamaged").with("detail", detail)
}
