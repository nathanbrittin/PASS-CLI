//! Proteins from the peptides of a search (docs/agenti/proteins.md): which proteins the peptides prove, which they do not tell apart, how often a group is
//! wrong, and how much of each there is in every run, from the areas of the peptides in the survey scans.
//! `infer` and `lfq` take plain tables, so any search can use them.

mod areas;
mod choices;
mod design;
mod groups;
mod label;
pub mod lfq;
mod mixture;
mod mzid;
mod mztab;
mod out;
mod picked;
mod reporter;
mod results;
mod silac;
mod study;
pub mod table;
mod terms;

pub use areas::{Area, Wanted};
pub use groups::{infer, Evidence, Explained, Group, Inference};

pub use choices::Choices;
pub use results::Results;
pub use study::{Run, Study};

/// The rules a result was computed with: goes in every saved result, and changes when a rule or a default changes.
pub const MODEL: &str = "protein-quant/2";

#[cfg(test)]
mod groups_tests;
#[cfg(test)]
mod label_tests;
#[cfg(test)]
mod labelled_tests;
#[cfg(test)]
mod lfq_tests;
#[cfg(test)]
mod study_tests;
