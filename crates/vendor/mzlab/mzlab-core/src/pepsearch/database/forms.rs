//! The labelled forms of the peptides of a database (SILAC): each is one more entry beside the plain one.

use super::{Database, Entry};
use crate::error::Result;
use crate::pepsearch::ModRule;
use crate::peptide::{Atoms, Peptide, Site};

impl Database {
    /// The labelled forms of each peptide. One without a residue to label has the plain form alone.
    pub(super) fn label(&mut self) {
        let mut more = vec![];
        for k in 0..self.settings.labels.len() {
            for e in &self.entries {
                let added = self.label_mass(e, k + 1);
                if added > 0.0 {
                    more.push(Entry {
                        mass: e.mass + added,
                        label: k as u8 + 1,
                        ..*e
                    });
                }
            }
        }
        self.entries.extend(more);
    }

    pub(super) fn families(&mut self) {
        if self.settings.labels.is_empty() {
            return;
        }
        let first = |e: &Entry| e.places.0;
        // `places` starts are dense, so a list does the work of a hash map
        let most = self.entries.iter().map(first).max().unwrap_or(0) as usize;
        let mut plain = vec![0; most + 1];
        for (k, e) in self.entries.iter().enumerate() {
            if e.label == 0 {
                plain[first(e) as usize] = k as u32;
            }
        }
        self.plain = (self.entries.iter())
            .map(|e| plain[first(e) as usize])
            .collect();
    }

    /// What the heavy residues of form `label` add to a peptide.
    fn label_mass(&self, e: &Entry, label: usize) -> f64 {
        let Some(rules) = label
            .checked_sub(1)
            .and_then(|k| self.settings.labels.get(k))
        else {
            return 0.0;
        };
        let sequence = self.sequence_of(e);
        let on = |r: &ModRule| {
            let sites = (0..sequence.len()).map(Site::Residue);
            let n = sites.filter(|s| r.fits(*s, sequence, false)).count();
            n as f64 * r.modification.atoms.mass()
        };
        rules.iter().map(on).sum()
    }

    /// The fixed rules of an entry: the ones of the search, then the ones of its label.
    pub(super) fn fixed_of(&self, e: &Entry) -> impl Iterator<Item = &ModRule> + Clone {
        let label = usize::from(e.label).checked_sub(1);
        let label = label.and_then(|k| self.settings.labels.get(k));
        self.settings
            .fixed
            .iter()
            .chain(label.into_iter().flatten())
    }

    /// The plain form of a peptide: itself without labels.
    pub fn plain(&self, peptide: usize) -> usize {
        self.plain.get(peptide).map_or(peptide, |k| *k as usize)
    }

    /// Which form a peptide is: 0 = plain.
    pub fn form(&self, peptide: usize) -> usize {
        usize::from(self.entries[peptide].label)
    }

    /// The atoms of the plain form of a peptide with one variable modification of each rule in `rules`, and what each labelled form changes in them.
    pub(crate) fn atoms(&self, peptide: usize, rules: &[usize]) -> Result<(Atoms, Vec<Atoms>)> {
        let e = &self.entries[self.plain(peptide)];
        let sequence = self.sequence_of(e);
        let chain = Peptide {
            residues: sequence.to_vec(),
            ..Peptide::default()
        };
        let mut all = chain.molecules()?.into_iter().next().unwrap_or_default();
        let sites = std::iter::once(Site::NTerm)
            .chain((0..sequence.len()).map(Site::Residue))
            .chain(std::iter::once(Site::CTerm));
        let count = |r: &ModRule| {
            let on = sites
                .clone()
                .filter(|s| r.fits(*s, sequence, e.protein_start));
            on.count() as i64
        };
        for r in &self.settings.fixed {
            all.add(&r.modification.atoms, count(r));
        }
        for r in rules {
            all.add(&self.settings.variable[*r].modification.atoms, 1);
        }
        let forms = self.settings.labels.iter().map(|rules| {
            let mut more = Atoms::default();
            (rules.iter()).for_each(|r| more.add(&r.modification.atoms, count(r)));
            more
        });
        Ok((all, forms.collect()))
    }

    /// How much heavier each labelled form of a peptide is; none where the label finds no residue.
    pub(crate) fn shifts(&self, peptide: usize) -> Vec<Option<f64>> {
        let e = &self.entries[peptide];
        (1..=self.settings.labels.len())
            .map(|k| Some(self.label_mass(e, k)).filter(|m| *m > 0.0))
            .collect()
    }
}
