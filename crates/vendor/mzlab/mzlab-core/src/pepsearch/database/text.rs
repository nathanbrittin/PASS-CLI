//! How a peptide of the database is written, with its modifications.

use super::Database;
use crate::pepsearch::matching::Hit;
use crate::pepsearch::place::Spot;
use crate::pepsearch::ModRule;
use crate::peptide::Site;

impl Database {
    /// The modifications of a target match: the site, the rule, and whether it is a fixed one.
    pub(crate) fn modifications(&self, hit: &Hit) -> Vec<(Site, &ModRule, bool)> {
        let e = &self.entries[hit.peptide];
        let sequence = self.sequence_of(e);
        let sites = std::iter::once(Site::NTerm)
            .chain((0..sequence.len()).map(Site::Residue))
            .chain(std::iter::once(Site::CTerm));
        let mut out = vec![];
        for site in sites {
            let fixed = self.fixed_of(e);
            let on = fixed.filter(|r| r.fits(site, sequence, e.protein_start));
            out.extend(on.map(|r| (site, r, true)));
            let spots = hit.spots.iter().filter(|s| s.site == site);
            out.extend(spots.map(|s| (site, &self.settings.variable[s.rule], false)));
        }
        out
    }

    /// The matched peptide in the notation of `peptide`, every modification on its site.
    pub fn text(&self, hit: &Hit) -> String {
        self.written(hit.peptide, hit.decoy, &hit.spots)
    }

    pub(in crate::pepsearch) fn written(
        &self,
        peptide: usize,
        decoy: bool,
        spots: &[Spot],
    ) -> String {
        let e = &self.entries[peptide];
        let sequence = self.sequence(peptide, decoy);
        let own = self.sequence_of(e);
        let turned = decoy.then(|| self.decoy_order(e));
        let written = |site: Site| -> String {
            // a fixed modification follows its residue in the decoy
            let from = match (site, &turned) {
                (Site::Residue(i), Some(o)) => Site::Residue(o[i]),
                _ => site,
            };
            let fixed = self.fixed_of(e);
            let fixed = fixed.filter(|r| r.fits(from, own, e.protein_start));
            let on = |s: &&Spot| s.site == site;
            let variable = spots.iter().filter(on);
            fixed
                .chain(variable.map(|s| &self.settings.variable[s.rule]))
                .map(|r| format!("[{}]", r.modification.tags.join("|")))
                .collect()
        };
        let mut out = written(Site::NTerm);
        if !out.is_empty() {
            out.push('-');
        }
        for (i, r) in sequence.chars().enumerate() {
            out.push(r);
            out.push_str(&written(Site::Residue(i)));
        }
        let last = written(Site::CTerm);
        if !last.is_empty() {
            out.push('-');
            out.push_str(&last);
        }
        out
    }
}
