//! Peptides in a data-independent run (docs/agenti/peptide-dia.md): the precursors of a spectral library, or of a FASTA file, looked for in the windows
//! of the run; one peak for each, its evidence, an error rate by competition with decoys, and an area without the interference of other peptides.
//! Everything is in a fixed order: the same input gives the same bytes, whatever the number of threads.

mod asked;
mod assay;
mod calibrate;
mod candidates;
mod choose;
mod counts;
mod first;
mod free;
mod ground;
mod judge;
mod learn;
mod library;
mod measure;
mod merged;
mod peaks;
mod proteins;
mod retention;
pub mod route;
mod run;
#[cfg(test)]
mod run_tests;
pub mod table;
mod together;
mod windows;

pub use assay::{Assay, Ion};
pub use library::Library;
pub use merged::First;
pub use proteins::{proteins, Protein};
pub use run::{Found, Params, Report};
pub use together::{together, Row, Sequence};

/// The rules a result was computed with: goes in every saved result, and changes when a rule, a default or the score changes.
pub const MODEL: &str = "peptide-dia/1";
