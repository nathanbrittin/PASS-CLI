//! The peptides of the proteins, each one once, by mass, with the decoy each one has.

use std::collections::HashSet;

use super::digest::{at_start, digest};
use super::fasta::{Fasta, Protein};
use super::masses::Masses;
use super::place::{loads, Load, Spot};
use super::settings::{ModRule, Settings, Tolerance};
use crate::error::{Error, Result};
use crate::peptide::Site;

mod forms;
mod text;

/// A peptide of the list. Leucine and isoleucine are one residue here: no fragment tells them apart.
#[derive(Debug, Clone, Copy)]
struct Entry {
    /// Neutral mass with the fixed modifications.
    mass: f64,
    /// Where it is in `Database::residues`, the first time.
    start: u32,
    length: u8,
    protein_start: bool,
    /// How the decoy is made: 0 = reversed, else the number of the shuffle.
    shuffle: u8,
    /// Its first place in `Database::places`; the last is before the one of the next entry in `Database::ends`.
    places: (u32, u32),
    /// 0 = plain, else the number of its labelled form in `Settings::labels`, from 1.
    label: u8,
}

/// What the digestion could not use.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Left {
    /// Peptides with a residue of unknown mass (B, X, Z).
    pub unknown: usize,
    /// Peptides no other order of the residues gives a decoy for (`AAAAAAK`): a match to one could not be judged.
    pub no_decoy: usize,
}

pub struct Database {
    settings: Settings,
    pub(crate) masses: Masses,
    pub(crate) loads: Vec<Load>,
    proteins: Vec<Protein>,
    /// All the sequences one after the other, `*` between two.
    residues: Vec<u8>,
    /// Where each protein starts in `residues`.
    starts: Vec<u32>,
    entries: Vec<Entry>,
    /// Every place in `residues` of every peptide.
    places: Vec<u32>,
    /// Of each entry, the plain form of the same peptide; empty without labels.
    plain: Vec<u32>,
    pub left: Left,
}

/// The residue as the fragments see it.
fn alike(code: u8) -> u8 {
    if matches!(code, b'I' | b'J') {
        b'L'
    } else {
        code
    }
}

/// FNV-1a: the same number on every machine.
fn hash(bytes: impl Iterator<Item = u8>) -> u64 {
    bytes.fold(0xcbf2_9ce4_8422_2325, |h, b| {
        (h ^ u64::from(b)).wrapping_mul(0x0100_0000_01b3)
    })
}

/// How many other orders are tried when the reversed peptide is a peptide of the list.
pub(crate) const SHUFFLES: u8 = 30;

/// For each residue of the decoy, the one of the peptide it is. The residue of the cut stays where it is, so a decoy looks like a product of the enzyme.
fn order(length: usize, cut_first: bool, shuffle: u8, seed: u64) -> Vec<usize> {
    let mut out: Vec<usize> = (0..length).collect();
    let (_, moved) = match cut_first {
        true => out.split_at_mut(1),
        false => {
            let (moved, last) = out.split_at_mut(length - 1);
            (last, moved)
        }
    };
    if shuffle == 0 {
        moved.reverse();
        return out;
    }
    let mut state = seed.wrapping_add(u64::from(shuffle));
    for i in (1..moved.len()).rev() {
        // splitmix64
        state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^= z >> 31;
        moved.swap(i, (z % (i as u64 + 1)) as usize);
    }
    out
}

/// The order of the residues of a decoy for a chain that ends with the residue of the cut: 0 is reversed, else the number of a shuffle.
pub(crate) fn shuffled(letters: &[u8], shuffle: u8) -> Vec<usize> {
    let seed = hash(letters.iter().map(|b| alike(*b)));
    order(letters.len(), false, shuffle, seed)
}

impl Database {
    pub fn new(fasta: Fasta, settings: &Settings) -> Result<Database> {
        settings.check()?;
        let mut db = Database {
            settings: settings.clone(),
            masses: Masses::new(settings)?,
            loads: loads(&settings.variable, settings.max_variable),
            proteins: fasta.proteins,
            residues: vec![],
            starts: vec![],
            entries: vec![],
            places: vec![],
            plain: vec![],
            left: Left::default(),
        };
        for p in &db.proteins {
            db.starts.push(db.residues.len() as u32);
            db.residues.extend(&p.sequence);
            db.residues.push(b'*');
        }
        if u32::try_from(db.residues.len()).is_err() {
            return Err(Error::memory_budget());
        }
        db.collect();
        db.pair();
        db.label();
        if db.entries.is_empty() {
            return Err(Error::new("err.pepsearch.empty"));
        }
        #[allow(clippy::disallowed_methods)] // millions of items, sorted in place
        db.entries.sort_unstable_by(|a, b| {
            a.mass
                .total_cmp(&b.mass)
                .then(a.start.cmp(&b.start))
                .then(a.length.cmp(&b.length))
                .then(a.label.cmp(&b.label))
        });
        db.families();
        Ok(db)
    }

    /// Every peptide once, with its places.
    fn collect(&mut self) {
        let s = &self.settings;
        let mut found: Vec<(u32, u8)> = vec![];
        for (p, start) in self.proteins.iter().zip(&self.starts) {
            let cut = digest(&p.sequence, s.enzyme, s.missed, s.length);
            found.extend(cut.iter().map(|r| (start + r.start as u32, r.len() as u8)));
        }
        let folded: Vec<u8> = self.residues.iter().map(|b| alike(*b)).collect();
        let text = |f: &(u32, u8)| &folded[f.0 as usize..f.0 as usize + usize::from(f.1)];
        #[allow(clippy::disallowed_methods)] // millions of items, sorted in place
        found.sort_unstable_by(|a, b| text(a).cmp(text(b)).then(a.0.cmp(&b.0)));
        for same in found.chunk_by(|a, b| text(a) == text(b)) {
            let (start, length) = same[0];
            let from = self.places.len() as u32;
            self.places.extend(same.iter().map(|f| f.0));
            let entry = Entry {
                mass: 0.0,
                start,
                length,
                protein_start: same.iter().any(|f| self.opens(f.0)),
                shuffle: 0,
                places: (from, self.places.len() as u32),
                label: 0,
            };
            if self.settings.motif.is_some() && self.motif_sites(&entry).is_empty() {
                self.places.truncate(from as usize);
                continue;
            }
            match self.parts(&entry) {
                Some(p) => self.entries.push(Entry {
                    mass: p.first + p.residues.iter().sum::<f64>() + p.last + self.masses.water,
                    ..entry
                }),
                None => {
                    self.left.unknown += 1;
                    self.places.truncate(from as usize);
                }
            }
        }
    }

    /// Give each peptide a decoy that is neither a peptide of the list nor the decoy of another one.
    fn pair(&mut self) {
        let folded =
            |e: &Entry| -> Vec<u8> { self.sequence_of(e).iter().map(|b| alike(*b)).collect() };
        let peptides: HashSet<u64> = self
            .entries
            .iter()
            .map(|e| hash(folded(e).into_iter()))
            .collect();
        let mut decoys: HashSet<u64> = HashSet::with_capacity(self.entries.len());
        let first = self.settings.enzyme.cuts_before();
        // what a way to make decoys gives, when it is free
        let free = |e: &Entry, shuffle: u8, decoys: &mut HashSet<u64>| {
            let text = folded(e);
            let seed = hash(text.iter().copied());
            let turned = order(text.len(), first, shuffle, seed);
            let h = hash(turned.iter().map(|i| text[*i]));
            !peptides.contains(&h) && decoys.insert(h)
        };
        // the reversed ones first: a shuffled one must not take the place of any of them
        let mut ways: Vec<Option<u8>> = self
            .entries
            .iter()
            .map(|e| free(e, 0, &mut decoys).then_some(0))
            .collect();
        for (e, way) in self.entries.iter().zip(&mut ways) {
            if way.is_none() {
                *way = (1..=SHUFFLES).find(|k| free(e, *k, &mut decoys));
            }
        }
        for (e, way) in self.entries.iter_mut().zip(&ways) {
            e.shuffle = way.unwrap_or(u8::MAX);
        }
        let all = self.entries.len();
        self.entries.retain(|e| e.shuffle != u8::MAX);
        self.left.no_decoy = all - self.entries.len();
    }

    /// The asparagines of a peptide that can hold a glycan in at least one of its proteins, from 0; none when no glycan is looked for.
    fn motif_sites(&self, e: &Entry) -> Vec<usize> {
        let Some(motif) = self.settings.motif else {
            return vec![];
        };
        let places = &self.places[e.places.0 as usize..e.places.1 as usize];
        let holds = |i: usize| {
            let mut at = places.iter().map(|p| *p as usize + i);
            at.any(|k| motif.starts(&self.residues[k..]))
        };
        (0..usize::from(e.length)).filter(|i| holds(*i)).collect()
    }

    /// Where a glycan can be on a peptide, or on its decoy: there each asparagine goes with its residue.
    #[cfg(feature = "ms2annot")]
    pub(super) fn glycan_sites(&self, peptide: usize, decoy: bool) -> Vec<usize> {
        let e = &self.entries[peptide];
        let own = self.motif_sites(e);
        if !decoy {
            return own;
        }
        let order = self.decoy_order(e);
        (0..order.len())
            .filter(|i| own.contains(&order[*i]))
            .collect()
    }

    fn protein_at(&self, place: u32) -> usize {
        self.starts.partition_point(|s| *s <= place) - 1
    }

    fn opens(&self, place: u32) -> bool {
        let k = self.protein_at(place);
        at_start(
            &self.proteins[k].sequence,
            (place - self.starts[k]) as usize,
        )
    }

    fn sequence_of(&self, e: &Entry) -> &[u8] {
        &self.residues[e.start as usize..e.start as usize + usize::from(e.length)]
    }

    /// The masses of the parts of a peptide, fixed modifications on; none when a residue has no mass.
    fn parts(&self, e: &Entry) -> Option<Parts> {
        let sequence = self.sequence_of(e);
        let fixed = |site: Site| -> f64 {
            let on = self.fixed_of(e);
            on.filter(|r| r.fits(site, sequence, e.protein_start))
                .map(|r| r.modification.atoms.mass())
                .sum()
        };
        let mut residues = Vec::with_capacity(sequence.len());
        for (i, code) in sequence.iter().enumerate() {
            residues.push(self.masses.residue(*code)? + fixed(Site::Residue(i)));
        }
        Some(Parts {
            first: fixed(Site::NTerm),
            residues,
            last: fixed(Site::CTerm),
        })
    }

    /// The sites a variable modification can have: the ones it names, without the ones a fixed modification has.
    fn sites(&self, e: &Entry, rule: &ModRule) -> Vec<Site> {
        let sequence = self.sequence_of(e);
        let all = std::iter::once(Site::NTerm)
            .chain((0..sequence.len()).map(Site::Residue))
            .chain(std::iter::once(Site::CTerm));
        let on = |r: &ModRule, s: Site| r.fits(s, sequence, e.protein_start);
        all.filter(|s| on(rule, *s) && !self.settings.fixed.iter().any(|f| on(f, *s)))
            .collect()
    }

    /// The peptides from one mass to another.
    pub(crate) fn between(&self, from: f64, to: f64) -> std::ops::Range<usize> {
        let a = self.entries.partition_point(|e| e.mass < from);
        a..a + self.entries[a..].partition_point(|e| e.mass <= to)
    }

    pub(crate) fn candidate(&self, peptide: usize) -> Candidate<'_> {
        let e = &self.entries[peptide];
        let sequence = self.sequence_of(e);
        Candidate {
            sequence,
            mass: e.mass,
            parts: self.parts(e).unwrap_or_default(),
            order: self.decoy_order(e),
        }
    }

    /// The sites of the rules `load` names; none when they are too few for it.
    pub(crate) fn sites_for(&self, peptide: usize, load: &Load) -> Option<Vec<Vec<Site>>> {
        let e = &self.entries[peptide];
        let mut out = vec![vec![]; self.settings.variable.len()];
        for (k, rule) in load.rules.iter().enumerate() {
            if k == 0 || load.rules[k - 1] != *rule {
                out[*rule] = self.sites(e, &self.settings.variable[*rule]);
                let copies = load.rules.iter().filter(|r| *r == rule).count();
                if out[*rule].len() < copies {
                    return None;
                }
            }
        }
        Some(out)
    }

    fn decoy_order(&self, e: &Entry) -> Vec<usize> {
        let text = self.sequence_of(e).iter().map(|b| alike(*b));
        let first = self.settings.enzyme.cuts_before();
        order(usize::from(e.length), first, e.shuffle, hash(text))
    }

    pub fn settings(&self) -> &Settings {
        &self.settings
    }

    /// Other tolerances for the next spectra: the peptides do not depend on them.
    pub fn set_tolerances(&mut self, precursor: Tolerance, fragment: Tolerance) {
        (self.settings.precursor, self.settings.fragment) = (precursor, fragment);
    }

    /// m/z of a peptide without 13C, with one variable modification of each rule in `rules`.
    pub(crate) fn ion_mz(&self, peptide: usize, rules: &[usize], charge: i32) -> f64 {
        let variable = &self.settings.variable;
        let added = rules.iter().map(|r| variable[*r].modification.atoms.mass());
        let mass = self.entries[peptide].mass + added.sum::<f64>();
        mass / f64::from(charge.max(1)) + self.masses.proton
    }

    /// All the proteins, in the order of the file.
    pub fn all_proteins(&self) -> &[Protein] {
        &self.proteins
    }

    /// The places in `all_proteins` of the proteins that hold a peptide, in order, each once.
    pub fn protein_numbers(&self, peptide: usize) -> Vec<u32> {
        let (from, to) = self.entries[peptide].places;
        let places = self.places[from as usize..to as usize].iter();
        let mut out: Vec<u32> = places.map(|p| self.protein_at(*p) as u32).collect();
        out.dedup();
        out
    }

    /// Different peptides, each with one decoy.
    pub fn len(&self) -> usize {
        self.entries.len()
    }

    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    /// The residues of a peptide as the first protein writes them, or of its decoy.
    pub fn sequence(&self, peptide: usize, decoy: bool) -> String {
        let e = &self.entries[peptide];
        let s = self.sequence_of(e);
        match decoy {
            true => self
                .decoy_order(e)
                .iter()
                .map(|i| char::from(s[*i]))
                .collect(),
            false => s.iter().map(|b| char::from(*b)).collect(),
        }
    }

    /// The proteins that hold a peptide, and where it starts in each, from 0. With leucine for isoleucine too.
    pub fn proteins(&self, peptide: usize) -> Vec<(&Protein, usize)> {
        let (from, to) = self.entries[peptide].places;
        self.places[from as usize..to as usize]
            .iter()
            .map(|place| {
                let k = self.protein_at(*place);
                (&self.proteins[k], (place - self.starts[k]) as usize)
            })
            .collect()
    }

    /// The proteins that hold a peptide by their place in `all_proteins`, and where it starts in each, from 0.
    pub(crate) fn starts(&self, peptide: usize) -> impl Iterator<Item = (u32, usize)> + '_ {
        let (from, to) = self.entries[peptide].places;
        self.places[from as usize..to as usize].iter().map(|place| {
            let k = self.protein_at(*place);
            (k as u32, (place - self.starts[k]) as usize)
        })
    }
}

/// The masses along a chain.
#[derive(Debug, Clone, Default)]
pub(crate) struct Parts {
    pub first: f64,
    pub residues: Vec<f64>,
    pub last: f64,
}

/// A peptide as the matching needs it.
pub(crate) struct Candidate<'a> {
    pub sequence: &'a [u8],
    pub mass: f64,
    pub parts: Parts,
    /// Of the decoy, as `order`.
    pub order: Vec<usize>,
}

impl Candidate<'_> {
    /// The chain with its variable modifications, and the same one as decoy: each modification follows its residue.
    pub fn chain(&self, spots: &[Spot], loads: &[f64], decoy: bool) -> (Parts, Vec<u8>) {
        let mut p = self.parts.clone();
        for s in spots {
            match s.site {
                Site::NTerm => p.first += loads[s.rule],
                Site::CTerm => p.last += loads[s.rule],
                Site::Residue(i) => p.residues[i] += loads[s.rule],
            }
        }
        if !decoy {
            return (p, self.sequence.to_vec());
        }
        let turned = Parts {
            residues: self.order.iter().map(|i| p.residues[*i]).collect(),
            ..p
        };
        let letters = self.order.iter().map(|i| self.sequence[*i]).collect();
        (turned, letters)
    }

    /// Where the modifications are in the decoy.
    pub fn turned(&self, spots: &[Spot]) -> Vec<Spot> {
        let to = |site: Site| match site {
            Site::Residue(i) => Site::Residue(self.order.iter().position(|k| *k == i).unwrap_or(i)),
            _ => site,
        };
        spots
            .iter()
            .map(|s| Spot {
                rule: s.rule,
                site: to(s.site),
            })
            .collect()
    }
}
