//! Which asparagine holds the glycan, by the ions that keep a part of it: b and y ions with one HexNAc, c and z ions with the whole glycan.

use super::composition::Glycans;
use super::matching::GlycoHit;
use crate::pepsearch::database::Database;
use crate::pepsearch::matching::{fragment_charge, ions, tallest, thinned, Peaks, Spectrum};

/// What the spectrum says of the site.
#[derive(Debug, Clone, PartialEq)]
pub enum Place {
    /// The peptide has one asparagine that can hold a glycan. The rule says it, not the spectrum.
    Rule(usize),
    /// Several, and the ions choose this one: how many speak for it against the closest other.
    Ions(usize, usize),
    /// The ions do not choose among these.
    Open(Vec<usize>),
}

/// Ions that must speak for a site against another.
const SEPARATING: usize = 3;

/// Whether the ion of `number` residues, from the first side or from the last, holds the residue `site` of a chain of `length`.
pub(super) fn placed(first: bool, number: usize, length: usize, site: usize) -> bool {
    match first {
        true => site < number,
        false => site >= length - number,
    }
}

impl Database {
    /// The site of a target match.
    pub fn glycan_place(&self, s: &Spectrum, h: &GlycoHit, glycans: &Glycans) -> Place {
        let sites = self.glycan_sites(h.peptide, h.decoy);
        if let [only] = sites[..] {
            return Place::Rule(only);
        }
        self.choose(s, h, glycans, &sites)
    }

    /// The site the ions choose among `sites`.
    pub(super) fn choose(
        &self,
        s: &Spectrum,
        h: &GlycoHit,
        glycans: &Glycans,
        sites: &[usize],
    ) -> Place {
        let settings = self.settings();
        let peaks = Peaks::new(thinned(&tallest(s), settings.depth), settings.fragment);
        let c = self.candidate(h.peptide);
        let (chain, letters) = c.chain(&h.spots, &self.added(), h.decoy);
        let whole = glycans.all[h.glycan].mass;
        // the part of the chain that holds the glycan, for each ion that says it: its side, its number of residues; and whether the ion has the glycan itself
        let mut met: Vec<(bool, usize, bool)> = vec![];
        let z = fragment_charge(h.charge);
        ions(&self.masses, (&chain, &letters), z, |e, number, mz| {
            if e.keeps && !s.electrons {
                return;
            }
            let more = if e.keeps { whole } else { glycans.hexnac };
            let bare: Vec<f64> = mz.collect();
            let mut each = bare.iter().enumerate();
            if each.any(|(i, mz)| peaks.find(mz + more / (i + 1) as f64).is_some()) {
                met.push((e.first, number, true));
            } else if e.keeps && bare.iter().any(|mz| peaks.find(*mz).is_some()) {
                // a c or z ion without the glycan: the rest of the chain has it. A bare b or y ion has just lost it
                met.push((!e.first, letters.len() - number, false));
            }
        });
        // ions for `a` against `b`: they hold a and not b
        let lead = |a: usize, b: usize| -> usize {
            let holds = |i: &&(bool, usize, bool), s: usize| placed(i.0, i.1, letters.len(), s);
            let pro = || met.iter().filter(|i| holds(i, a) && !holds(i, b));
            if pro().any(|i| i.2) {
                pro().count()
            } else {
                0
            }
        };
        let over = |a: usize| {
            let others = sites.iter().filter(|b| **b != a);
            let ahead = others.map(|b| (lead(a, *b), lead(*b, a)));
            ahead
                .map(|(pro, con)| if pro >= SEPARATING + con { pro } else { 0 })
                .min()
        };
        match sites
            .iter()
            .find_map(|a| over(*a).filter(|n| *n > 0).map(|n| (*a, n)))
        {
            Some((site, n)) => Place::Ions(site, n),
            // a site that another one beats is out
            None => Place::Open(
                sites
                    .iter()
                    .copied()
                    .filter(|a| {
                        !sites
                            .iter()
                            .any(|b| lead(*b, *a) >= SEPARATING + lead(*a, *b))
                    })
                    .collect(),
            ),
        }
    }
}
