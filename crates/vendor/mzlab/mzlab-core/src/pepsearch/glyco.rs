//! N-glycopeptides in the MS2 spectra of a data-dependent run (docs/agenti/glycopeptide-search.md): the peptides come from the search of `pepsearch`, the
//! glycans are compositions of `glycan`. Three questions are answered one by one, each with its own evidence: which peptide (b, y, c and z ions, error rate by
//! decoy peptides), which composition (Y ions and marker ions, error rate by decoy compositions, the compositions the spectrum does not exclude), and which
//! asparagine (ions that keep a part of the glycan). A composition is not a structure.

mod calibration;
mod composition;
mod matching;
mod route;
mod site;
pub(super) mod table;

pub use calibration::{settled, Calibration};
pub use composition::{Glycan, Glycans};
pub use matching::{GlycoHit, Rival};
pub use site::Place;

/// The rules a result was computed with.
pub const MODEL: &str = "glycopeptide-search/1";

#[cfg(test)]
#[path = "glyco/tests.rs"]
mod tests;
