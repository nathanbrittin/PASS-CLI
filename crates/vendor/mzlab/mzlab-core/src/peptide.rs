//! Peptides and their modifications (docs/agenti/peptide.md): the text of PSI ProForma 2.1 read into a model, the model written back, every form an
//! ambiguous text stands for, and for each form the composition, the mass, the isotopes and the expected fragments.
//! What the reader does not cover is an error that names the feature (`err.peptide.unsupported`), never a mass that leaves something out.

mod atoms;
mod bracket;
mod forms;
mod fragments;
mod mods;
mod read;
mod residues;
pub mod route;
mod write;

pub use atoms::Atoms;
pub use forms::{Form, Spot, MAX_FORMS};
pub use fragments::{Fragment, FragmentOpts, Series};
pub use mods::{Known, Modification, KNOWN};
pub use read::MAX_RESIDUES;

/// The rules and tables a result was computed with: goes in every saved result, and changes when a mass, a site or a rule changes.
pub const MODEL: &str = "peptide-model/1";
/// The notation the reader follows.
pub const NOTATION: &str = "ProForma 2.1";

/// Where one modification sits.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Site {
    NTerm,
    /// Position in `Peptide::residues`, from 0.
    Residue(usize),
    CTerm,
}

/// What a rule or a position list names: `K`, `N-term`, `C-term:G`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Target {
    Residue(u8),
    NTerm(Option<u8>),
    CTerm(Option<u8>),
}

/// A modification on every residue its targets name (`<[Carbamidomethyl]@C>`).
#[derive(Debug, Clone, PartialEq)]
pub struct Rule {
    pub modification: Modification,
    pub targets: Vec<Target>,
}

/// One possible site of a group, with the localisation score as it was written.
#[derive(Debug, Clone, PartialEq)]
pub struct Choice {
    pub site: Site,
    pub score: Option<String>,
}

#[derive(Debug, Clone, PartialEq)]
pub enum Place {
    Fixed(Site),
    /// One of the listed sites (`#g1`); `preferred` = the choice that carries the name, none when the name stands before the sequence.
    Group {
        label: String,
        choices: Vec<Choice>,
        preferred: Option<usize>,
    },
    /// Anywhere on the peptide (`[Phospho]?`).
    Unknown,
    /// On one residue of `start..end` (`(ESFR)[+19.05]`).
    Range(usize, usize),
    /// Lost before the backbone breaks (`{Hex}`): in the precursor, in no fragment.
    Labile,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Placed {
    pub modification: Modification,
    pub place: Place,
    /// More than 1 only for `Unknown` and `Range`: copies nobody can tell apart.
    pub count: usize,
}

/// One linear peptide, with everything its text says and nothing decided for the reader.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Peptide {
    /// One-letter codes in capitals, the ambiguous B, J, X and Z included.
    pub residues: Vec<u8>,
    /// Isotopes that replace an element everywhere (`13C`, `2H`).
    pub isotopes: Vec<String>,
    pub rules: Vec<Rule>,
    pub placed: Vec<Placed>,
    /// `start..end` of the parts whose residues have no known order (`(?DQ)`).
    pub unordered: Vec<(usize, usize)>,
    /// Protons of the ion, when the text gives them.
    pub charge: Option<i32>,
}

#[cfg(test)]
mod fragments_tests;
#[cfg(test)]
mod route_tests;
#[cfg(test)]
mod tests;
