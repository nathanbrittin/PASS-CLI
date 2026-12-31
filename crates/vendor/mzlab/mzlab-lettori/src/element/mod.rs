//! `.dat` files of the Thermo ELEMENT series (docs/agenti/element-dat.md), the ICP sector field instruments: `scans` reads the numbers of each scan, `reader` is the
//! entry and makes a trace of each mass and detector. The layout was worked out on public files with the published description of it; no code of it is used.
pub mod reader;
pub mod scans;

use mzlab_core::error::Error;

/// A file that is damaged or in a layout this program does not know; `detail` is for the CLI.
fn broken(detail: impl std::fmt::Display) -> Error {
    Error::new("err.file.elementDamaged").with("detail", detail)
}
