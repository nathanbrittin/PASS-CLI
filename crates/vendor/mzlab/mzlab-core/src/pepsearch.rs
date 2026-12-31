//! Peptides of a FASTA file searched in MS2 spectra (docs/agenti/peptide-search.md): digestion, a decoy for each peptide, the match of each spectrum,
//! the error rate of spectra and peptides by target-decoy competition, and the probability of each modification site.
//! The masses are those of `peptide`. Everything is in a fixed order and the scores are sums of integers: the same input gives the same bytes.

pub(crate) mod asked;
mod database;
mod digest;
mod fasta;
mod fdr;
#[cfg(feature = "ms2annot")]
pub mod glyco;
mod locate;
mod masses;
mod matching;
mod place;
pub mod route;
mod settings;
mod spectra;
pub mod table;

pub(crate) use asked::Asked;
pub(crate) use database::{shuffled, Candidate, SHUFFLES};
pub use database::{Database, Left};
pub use digest::Enzyme;
pub use fasta::{Fasta, Protein};
pub(crate) use fdr::q_values;
pub use fdr::{confidence, Confidence, PeptideRow};
pub use locate::SiteChance;
pub(crate) use masses::Masses;
pub(crate) use matching::{fragment_charge, ions, ln_factorials, ln_tail};
pub use matching::{Hit, Spectrum};
pub(crate) use place::placements;
pub use place::Spot;
pub use settings::{ModRule, Motif, Settings, Tolerance};

/// The rules a result was computed with: goes in every saved result, and changes when a rule, a default or the score changes.
pub const MODEL: &str = "peptide-search/1";

#[cfg(test)]
mod digest_tests;
#[cfg(test)]
mod route_tests;
#[cfg(test)]
mod search_tests;
