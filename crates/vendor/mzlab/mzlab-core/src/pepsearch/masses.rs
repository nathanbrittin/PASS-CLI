//! The masses of the search as plain numbers, asked once to `peptide`: no formula and no residue mass is written here.

use super::settings::Settings;
pub(super) use crate::elements::C13_STEP as ISOTOPE;
use crate::error::Result;
use crate::peptide::{FragmentOpts, Peptide, Series};

/// What the ions of a series have beyond the residues on their side.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Ends {
    /// The side of the first residue.
    pub first: bool,
    /// Neutral mass beyond the residues.
    pub mass: f64,
    /// No ion when proline follows the bond.
    pub not_before_proline: bool,
    /// The ion keeps the glycan of its asparagine (c, z): the bonds of b and y break after the ones of the glycan.
    #[cfg_attr(not(feature = "ms2annot"), allow(dead_code))]
    pub keeps: bool,
}

#[derive(Debug, Clone)]
pub(crate) struct Masses {
    /// By letter; none for B, X, Z and what is not a residue.
    residue: [Option<f64>; 256],
    pub water: f64,
    pub proton: f64,
    pub ends: Vec<Ends>,
}

fn peptide(residues: &[u8]) -> Peptide {
    Peptide {
        residues: residues.to_vec(),
        ..Peptide::default()
    }
}

fn whole(residues: &[u8]) -> Result<f64> {
    let m = peptide(residues).molecules()?;
    Ok(m.first().map_or(0.0, |a| a.mass()))
}

/// The m/z of the only ion of `series` that two residues give.
fn ion(residues: &[u8; 2], series: Series) -> Result<Option<f64>> {
    let p = peptide(residues);
    let opts = FragmentOpts {
        series: vec![series],
        max_charge: 1,
        losses: false,
    };
    let found = p.fragments(&p.forms()?, &opts)?;
    Ok(found.first().map(|f| f.mz))
}

impl Masses {
    pub fn new(s: &Settings) -> Result<Masses> {
        let glycine = whole(b"G")?;
        let mut residue = [None; 256];
        for code in b'A'..=b'Z' {
            // B and Z are two residues each: a peptide that holds one is left out
            if !matches!(code, b'B' | b'X' | b'Z') {
                residue[usize::from(code)] = Some(whole(&[b'G', code])? - glycine);
            }
        }
        let g = residue[usize::from(b'G')].unwrap_or(0.0);
        let proton = {
            let m = &peptide(b"G").molecules()?[0];
            m.mz(1) - m.mass()
        };
        let mut ends = vec![];
        for series in &s.series {
            let mz = ion(b"GG", *series)?.unwrap_or(0.0);
            // an ion of the first side of GA holds G: the same m/z as in GG
            let first = ion(b"GA", *series)? == Some(mz);
            ends.push(Ends {
                first,
                mass: mz - proton - g,
                not_before_proline: ion(b"GP", *series)?.is_none(),
                keeps: !matches!(series, Series::A | Series::B | Series::X | Series::Y),
            });
        }
        Ok(Masses {
            residue,
            water: glycine - g,
            proton,
            ends,
        })
    }

    pub fn residue(&self, code: u8) -> Option<f64> {
        self.residue[usize::from(code)]
    }
}
