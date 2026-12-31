//! What a search asks for.

use super::digest::Enzyme;
use crate::error::{Error, Result};
use crate::peptide::{Modification, Peptide, Series, Site, Target};

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Tolerance {
    Ppm(f64),
    Da(f64),
}

impl Tolerance {
    pub(crate) fn at(self, mass: f64) -> f64 {
        match self {
            Tolerance::Ppm(p) => mass * p * 1e-6,
            Tolerance::Da(d) => d,
        }
    }

    fn value(self) -> f64 {
        match self {
            Tolerance::Ppm(v) | Tolerance::Da(v) => v,
        }
    }
}

/// A modification and the residues or ends it goes on.
#[derive(Debug, Clone, PartialEq)]
pub struct ModRule {
    pub modification: Modification,
    pub targets: Vec<Target>,
    /// Only on peptides that hold the free end of the protein (`Acetyl@protein:N-term`).
    pub protein_start: bool,
}

impl ModRule {
    /// `Oxidation@M`, `Phospho@S,T,Y`, `+42.0106@protein:N-term`: the names and the sites of the peptide notation.
    pub fn parse(text: &str) -> Result<ModRule> {
        let bad = || Error::new("err.pepsearch.modRule").with("text", text);
        let (name, sites) = text.trim().rsplit_once('@').ok_or_else(bad)?;
        let inner = sites.trim().strip_prefix("protein:");
        let sites = inner.unwrap_or(sites.trim());
        // the reader of the peptides knows the names: a rule in front of any residue gives the modification back
        let peptide = Peptide::parse(&format!("<[{}]@{sites}>G", name.trim()))?;
        let rule = peptide.rules.into_iter().next().ok_or_else(bad)?;
        let at_start = |t: &Target| matches!(t, Target::NTerm(_));
        if rule.modification.is_note() || (inner.is_some() && !rule.targets.iter().all(at_start)) {
            return Err(bad());
        }
        Ok(ModRule {
            modification: rule.modification,
            targets: rule.targets,
            protein_start: inner.is_some(),
        })
    }

    pub(super) fn fits(&self, site: Site, residues: &[u8], protein_start: bool) -> bool {
        (protein_start || !self.protein_start)
            && self.targets.iter().any(|t| match (*t, site) {
                (Target::NTerm(None), Site::NTerm) | (Target::CTerm(None), Site::CTerm) => true,
                (Target::Residue(r), Site::Residue(i)) => residues[i] == r,
                (Target::NTerm(Some(r)), Site::Residue(i)) => i == 0 && residues[i] == r,
                (Target::CTerm(Some(r)), Site::Residue(i)) => {
                    i + 1 == residues.len() && residues[i] == r
                }
                _ => false,
            })
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct Settings {
    pub enzyme: Enzyme,
    /// Cuts the enzyme may have missed.
    pub missed: usize,
    /// Shortest and longest peptide, residues.
    pub length: (usize, usize),
    pub fixed: Vec<ModRule>,
    pub variable: Vec<ModRule>,
    /// The heavy residues of each labelled form a peptide is looked for in, beside the plain one (SILAC): a peptide has all of one form, never a mixture.
    pub labels: Vec<Vec<ModRule>>,
    /// Variable modifications on one peptide.
    pub max_variable: usize,
    pub precursor: Tolerance,
    pub fragment: Tolerance,
    /// The selected peak may be this many 13C above the first one: 0 to this.
    pub isotopes: u8,
    /// Tried when the file does not give the charge.
    pub charges: (i32, i32),
    pub series: Vec<Series>,
    /// Peaks of each 100 m/z that are used, the tallest ones.
    pub depth: usize,
    /// Ions a match needs.
    pub min_ions: usize,
    /// Only the peptides with an asparagine that can hold a glycan (`glyco`); none = all the peptides.
    pub motif: Option<Motif>,
}

/// Which asparagines can hold an N-glycan.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Motif {
    /// N-X-S or N-X-T, X not proline.
    Sequon,
    /// N-X-C too.
    SequonC,
    /// Every asparagine: a control of the sites, or a protein that breaks the rule.
    Any,
}

impl Motif {
    pub const ALL: [(&'static str, Motif); 3] = [
        ("NXS/T", Motif::Sequon),
        ("NXS/T/C", Motif::SequonC),
        ("N", Motif::Any),
    ];

    pub fn name(self) -> &'static str {
        Motif::ALL.iter().find(|m| m.1 == self).map_or("", |m| m.0)
    }

    /// Whether the first residue of `chain` holds one. What follows the peptide in the protein counts.
    pub(super) fn starts(self, chain: &[u8]) -> bool {
        let third = |c: &u8| match self {
            Motif::Sequon => matches!(c, b'S' | b'T'),
            Motif::SequonC => matches!(c, b'S' | b'T' | b'C'),
            Motif::Any => true,
        };
        let free = self == Motif::Any
            || chain.get(1).is_some_and(|x| !matches!(x, b'P' | b'*'))
                && chain.get(2).is_some_and(third);
        chain.first() == Some(&b'N') && free
    }
}

/// More variable modifications on one peptide would be tried on more sites than a spectrum can tell apart.
pub(super) const MAX_VARIABLE: usize = 4;
const MAX_LENGTH: usize = 100;

impl Settings {
    /// Trypsin, carbamidomethylated cysteine, oxidised methionine, b and y ions at high resolution.
    pub fn standard() -> Result<Settings> {
        Ok(Settings {
            enzyme: Enzyme::Trypsin,
            missed: 2,
            length: (7, 50),
            fixed: vec![ModRule::parse("Carbamidomethyl@C")?],
            variable: vec![
                ModRule::parse("Oxidation@M")?,
                ModRule::parse("Acetyl@protein:N-term")?,
            ],
            labels: vec![],
            max_variable: 2,
            precursor: Tolerance::Ppm(10.0),
            fragment: Tolerance::Ppm(20.0),
            isotopes: 2,
            charges: (2, 4),
            series: vec![Series::B, Series::Y],
            depth: 8,
            min_ions: 4,
            motif: None,
        })
    }

    pub(crate) fn check(&self) -> Result<()> {
        let good = |t: Tolerance| t.value().is_finite() && t.value() > 0.0;
        // a heavy residue changes the atoms a, c, x and z ions share across the bond (docs/agenti/peptide.md): only b and y keep the simple sum
        let label = |r: &ModRule| {
            let known = r.modification.known;
            known.is_some_and(|k| k.name.starts_with("Label:"))
        };
        let plain = |s: &Series| matches!(s, Series::B | Series::Y);
        let labelled =
            !self.labels.is_empty() || self.fixed.iter().chain(&self.variable).any(label);
        let wrong = [
            ("length", self.length.0 < 5 || self.length.1 < self.length.0),
            ("length", self.length.1 > MAX_LENGTH),
            ("missed", self.missed > 10),
            ("max_variable", self.max_variable > MAX_VARIABLE),
            ("variable", self.variable.len() > 20),
            ("labels", self.labels.len() > 4),
            ("precursor", !good(self.precursor)),
            ("fragment", !good(self.fragment)),
            ("isotopes", self.isotopes > 5),
            ("charges", self.charges.0 < 1 || self.charges.1 > 20),
            ("charges", self.charges.1 < self.charges.0),
            ("series", self.series.is_empty()),
            ("series", labelled && !self.series.iter().all(plain)),
            ("depth", self.depth == 0 || self.depth > 100),
            ("min_ions", self.min_ions == 0),
        ];
        match wrong.iter().find(|(_, w)| *w) {
            Some((name, _)) => Err(Error::new("err.pepsearch.setting").with("name", name)),
            None => Ok(()),
        }
    }
}
