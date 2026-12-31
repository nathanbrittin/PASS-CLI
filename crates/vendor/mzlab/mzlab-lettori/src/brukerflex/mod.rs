//! Bruker flex MALDI-TOF samples (docs/agenti/bruker-flex.md): autoflex, microflex, ultraflex, with one folder for each spectrum that holds `fid` (the counts) and `acqus` (the parameters).
//! flexImaging keeps them in `.mcf` containers instead: `container` finds the blobs of each spectrum, `blob` reads their values.
//! An FT-ICR run without its `analysis.baf` has the same containers: `icr` is its reader, `icr_blobs` its points and masses, `icr_header` what it says of the run.
//! `index`: the databases of the containers.
//! `params`: the JCAMP-like parameter file; `calib`: flight time to m/z (TOF, its high-precision correction, LIFT); `listing`: the spectra of the sample folder; `reader`: the `Reader`;
//! `header`: method and mzML header. The rules come from public files compared with the mzML and mzXML the maker's library wrote of them; no code of another reader is used.
mod blob;
mod calib;
#[cfg(test)]
#[path = "../../tests/common_flex/mod.rs"]
mod common_flex;
mod container;
mod header;
pub mod icr;
mod icr_blobs;
mod icr_header;
mod index;
mod listing;
mod params;
pub mod reader;

use mzlab_core::error::Error;

/// A part of a spectrum folder that is damaged or in a layout this program does not know; `detail` is for the CLI.
fn broken(detail: impl std::fmt::Display) -> Error {
    Error::new("err.file.brukerDamaged").with("detail", detail)
}
