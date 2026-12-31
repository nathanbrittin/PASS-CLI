//! What is looked for: a precursor and the fragments that tell it, each with the m/z it has in the decoy.

use crate::error::{Error, Result};
use crate::pepsearch::{shuffled, Masses};
use crate::peptide::{Peptide, Place, Site};

/// A fragment of a precursor.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Ion {
    pub mz: f64,
    /// The same fragment (side, number, charge) of the decoy.
    pub decoy: f64,
    /// Intensity as a share of the tallest one; 1 for all when no one knows it.
    pub share: f32,
    /// b when true, else y.
    pub first: bool,
    pub number: u8,
    pub charge: u8,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Assay {
    /// In the notation of `peptide`.
    pub peptide: String,
    pub sequence: String,
    pub charge: i32,
    pub mz: f64,
    /// On the scale of the library, whatever it is.
    pub rt: Option<f64>,
    /// Accessions, each once.
    pub proteins: Vec<String>,
    pub ions: Vec<Ion>,
}

/// The masses along one peptide, and along its decoy.
#[derive(Debug, Clone)]
pub(super) struct Chain {
    pub letters: Vec<u8>,
    first: f64,
    residues: Vec<f64>,
    last: f64,
}

impl Chain {
    /// A peptide with every modification on a known site.
    pub fn read(text: &str, masses: &Masses) -> Result<Chain> {
        let p = Peptide::parse(text)?;
        let odd = || Error::new("err.pepdia.peptide").with("peptide", text);
        if !p.rules.is_empty() || !p.isotopes.is_empty() || !p.unordered.is_empty() {
            return Err(odd());
        }
        let residues: Option<Vec<f64>> = p.residues.iter().map(|r| masses.residue(*r)).collect();
        let mut c = Chain {
            residues: residues.ok_or_else(odd)?,
            letters: p.residues,
            first: 0.0,
            last: 0.0,
        };
        for m in &p.placed {
            let mass = m.modification.atoms.mass();
            match m.place {
                Place::Fixed(Site::NTerm) => c.first += mass,
                Place::Fixed(Site::CTerm) => c.last += mass,
                Place::Fixed(Site::Residue(i)) => c.residues[i] += mass,
                _ => return Err(odd()),
            }
        }
        Ok(c)
    }

    /// Neutral mass.
    pub fn mass(&self, masses: &Masses) -> f64 {
        self.first + self.residues.iter().sum::<f64>() + self.last + masses.water
    }

    /// The chain with its residues in another order, each with what it carries. The last one stays.
    pub fn turned(&self, shuffle: u8) -> Chain {
        let order = shuffled(&self.letters, shuffle);
        Chain {
            letters: order.iter().map(|i| self.letters[*i]).collect(),
            residues: order.iter().map(|i| self.residues[*i]).collect(),
            ..*self
        }
    }

    /// m/z of a b or y fragment.
    pub fn ion(&self, masses: &Masses, first: bool, number: usize, charge: u8) -> Option<f64> {
        let n = self.residues.len();
        if number == 0 || number >= n || charge == 0 {
            return None;
        }
        let neutral = match first {
            true => self.first + self.residues[..number].iter().sum::<f64>(),
            false => self.last + self.residues[n - number..].iter().sum::<f64>() + masses.water,
        };
        Some(neutral / f64::from(charge) + masses.proton)
    }
}
