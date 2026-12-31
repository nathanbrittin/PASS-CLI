//! Every form an ambiguous text stands for: B and Z as each of their residues, each modification without a known site on each site it can have.
//! Two rules of the standard limit the sites: no two modifications of unknown site share one, and none goes where another modification is already
//! (the sites a group lists are taken as they are).

use super::atoms::Atoms;
use super::bracket::parse_targets;
use super::mods::Modification;
use super::{residues, Peptide, Place, Placed, Site, Target};
use crate::error::{Error, Result};

/// More forms than this are an error, never a part of them.
pub const MAX_FORMS: usize = 5000;
const MAX_STEPS: usize = 40 * MAX_FORMS;

/// Where a form puts a modification.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Spot {
    Site(Site),
    /// Inside `start..end`, a part whose residues have no known order: a site there means nothing.
    Within(usize, usize),
}

/// One reading of the text with nothing left open.
#[derive(Debug, Clone, PartialEq)]
pub struct Form {
    /// The residues, B and Z decided.
    pub residues: Vec<u8>,
    /// For each modification without a fixed site: its index in `Peptide::placed`, and where it is here.
    pub spots: Vec<(usize, Spot)>,
}

impl Peptide {
    /// Every form, in a stable order. One for a text with no ambiguity.
    pub fn forms(&self) -> Result<Vec<Form>> {
        let mut search = Search {
            peptide: self,
            spots: vec![],
            steps: 0,
            out: vec![],
        };
        for residues in self.sequences()? {
            let taken = self.taken(&residues);
            let spots = |p| self.spots(p, &taken, &residues);
            search.spots = self.placed.iter().map(spots).collect();
            let mut start = Form {
                residues,
                spots: vec![],
            };
            search.place(0, 0, &mut start)?;
        }
        if search.out.is_empty() {
            return Err(Error::new("err.peptide.noSite"));
        }
        Ok(search.out)
    }

    /// The neutral molecules the text can be: one, or one for each composition B and Z allow. Where the modifications sit does not matter here, so
    /// this answers also for a text with too many forms.
    pub fn molecules(&self) -> Result<Vec<Atoms>> {
        let mut out = vec![];
        for residues in self.sequences()? {
            let m = self.molecule(&residues)?;
            if !out.contains(&m) {
                out.push(m);
            }
        }
        Ok(out)
    }

    fn sequences(&self) -> Result<Vec<Vec<u8>>> {
        let mut out = vec![self.residues.clone()];
        for (i, code) in self.residues.iter().enumerate() {
            let choices = residues::choices(*code);
            if choices.is_empty() {
                continue;
            }
            if out.len() * choices.len() > MAX_FORMS {
                return Err(too_many());
            }
            out = out
                .iter()
                .flat_map(|s| {
                    choices.iter().map(move |c| {
                        let mut s = s.clone();
                        s[i] = *c;
                        s
                    })
                })
                .collect();
        }
        Ok(out)
    }

    /// The sites that hold a modification whatever the form.
    fn taken(&self, residues: &[u8]) -> Vec<Site> {
        let fixed = self.placed.iter().filter_map(|p| match p.place {
            Place::Fixed(s) if !p.modification.is_note() => Some(s),
            _ => None,
        });
        fixed
            .chain(self.by_rule(residues).into_iter().map(|(s, _)| s))
            .collect()
    }

    /// What the rules add: once for each site, and not where the text already writes the same modification.
    fn by_rule(&self, residues: &[u8]) -> Vec<(Site, &Modification)> {
        let mut out: Vec<(Site, &Modification)> = vec![];
        for r in &self.rules {
            let written = |s: Site| {
                self.placed.iter().any(|p| {
                    p.place == Place::Fixed(s) && p.modification.atoms == r.modification.atoms
                })
            };
            out.extend(
                every_site(residues)
                    .filter(|s| r.targets.iter().any(|t| t.is(*s, residues)) && !written(*s))
                    .map(|s| (s, &r.modification)),
            );
        }
        out
    }

    /// The sites modification `p` can have.
    fn spots(&self, p: &Placed, taken: &[Site], residues: &[u8]) -> Vec<Spot> {
        let (start, end, ends) = match &p.place {
            Place::Group { choices, .. } => {
                return choices.iter().map(|c| Spot::Site(c.site)).collect()
            }
            Place::Range(a, b) if self.unordered.contains(&(*a, *b)) => {
                return vec![Spot::Within(*a, *b)]
            }
            Place::Range(a, b) => (*a, *b, false),
            Place::Unknown => (0, residues.len(), true),
            Place::Fixed(_) | Place::Labile => return vec![],
        };
        if p.modification.is_note() {
            return vec![];
        }
        let free: Vec<Site> = every_site(residues)
            .filter(|s| match s {
                Site::Residue(i) => (start..end).contains(i) && residues[*i] != b'X',
                _ => ends,
            })
            .filter(|s| !taken.contains(s))
            .collect();
        let on = |t: &[Target]| -> Vec<Spot> {
            let named = free
                .iter()
                .filter(|s| t.iter().any(|t| t.is(**s, residues)));
            named.map(|s| Spot::Site(*s)).collect()
        };
        if let Some(asked) = &p.modification.positions {
            return on(asked);
        }
        // the usual sites, unless they are too few for what the text says is there
        match p.modification.known.and_then(|k| parse_targets(k.sites)) {
            Some(usual) if on(&usual).len() >= p.count => on(&usual),
            _ => free.into_iter().map(Spot::Site).collect(),
        }
    }

    /// Everything a form carries except what is lost before the backbone breaks, with where it is.
    pub(super) fn carried(&self, form: &Form) -> Vec<(Spot, &Modification)> {
        let fixed = self.placed.iter().filter_map(|p| match p.place {
            Place::Fixed(s) => Some((Spot::Site(s), &p.modification)),
            _ => None,
        });
        let open = form
            .spots
            .iter()
            .filter_map(|(k, spot)| Some((*spot, &self.placed.get(*k)?.modification)));
        let rules = self.by_rule(&form.residues).into_iter();
        fixed
            .chain(open)
            .chain(rules.map(|(s, m)| (Spot::Site(s), m)))
            .filter(|(_, m)| !m.is_note())
            .collect()
    }

    /// The whole neutral molecule of a form, what is lost first included, with the isotopes of the text.
    pub fn atoms(&self, form: &Form) -> Result<Atoms> {
        self.molecule(&form.residues)
    }

    fn molecule(&self, residues: &[u8]) -> Result<Atoms> {
        let mut sum = Atoms::table("H2O");
        for (i, code) in residues.iter().enumerate() {
            sum.add(self.residue(i, *code)?, 1);
        }
        for p in &self.placed {
            sum.add(&p.modification.atoms, i64::try_from(p.count).unwrap_or(0));
        }
        for (_, m) in self.by_rule(residues) {
            sum.add(&m.atoms, 1);
        }
        sum.settle(&self.isotopes)
    }

    /// The atoms of residue `i`. X stands for a gap: it has a mass only when the text gives one right there.
    pub(super) fn residue(&self, i: usize, code: u8) -> Result<&'static Atoms> {
        static GAP: Atoms = Atoms {
            counts: std::collections::BTreeMap::new(),
            gap: 0.0,
        };
        let given = |p: &Placed| {
            let m = &p.modification;
            p.place == Place::Fixed(Site::Residue(i)) && m.known.is_none() && !m.is_note()
        };
        match residues::atoms_of(code) {
            Some(a) => Ok(a),
            None if self.placed.iter().any(given) => Ok(&GAP),
            None => Err(Error::new("err.peptide.noMass")
                .with("residue", char::from(code))
                .with("at", i + 1)),
        }
    }
}

/// The search of the forms of one sequence.
struct Search<'a> {
    peptide: &'a Peptide,
    /// For each modification of `placed`, the sites it can have; none for one that has its site already.
    spots: Vec<Vec<Spot>>,
    steps: usize,
    out: Vec<Form>,
}

impl Search<'_> {
    /// Give a site to copy `copy` of modification `k`, then go on with the next; every complete form goes to `out`.
    fn place(&mut self, k: usize, copy: usize, form: &mut Form) -> Result<()> {
        self.steps += 1;
        // the steps count too: a text can ask for more modifications than there are sites, and try for hours without one form
        if self.out.len() == MAX_FORMS || self.steps > MAX_STEPS {
            return Err(too_many());
        }
        let Some(p) = self.peptide.placed.get(k) else {
            self.out.push(form.clone());
            return Ok(());
        };
        let open = !matches!(p.place, Place::Fixed(_) | Place::Labile);
        if !open || p.modification.is_note() || copy == p.count {
            return self.place(k + 1, 0, form);
        }
        for i in 0..self.spots[k].len() {
            let spot = self.spots[k][i];
            // copies nobody can tell apart: only in rising order, or each set of sites would count more than once
            let last = form.spots.last().filter(|_| copy > 0);
            let later = last.is_none_or(|(_, last)| *last < spot);
            let shared = matches!(spot, Spot::Within(..));
            if !shared && (!later || form.spots.iter().any(|(_, s)| *s == spot)) {
                continue;
            }
            form.spots.push((k, spot));
            self.place(k, copy + 1, form)?;
            form.spots.pop();
        }
        Ok(())
    }
}

impl Target {
    /// Whether the target names this site. `N-term:Q` is the residue Q when it is the first one, not the end of the chain (section 6.2.1.4).
    fn is(self, site: Site, residues: &[u8]) -> bool {
        match (self, site) {
            (Target::NTerm(None), Site::NTerm) | (Target::CTerm(None), Site::CTerm) => true,
            (Target::Residue(r), Site::Residue(i)) => residues[i] == r,
            (Target::NTerm(Some(r)), Site::Residue(i)) => i == 0 && residues[i] == r,
            (Target::CTerm(Some(r)), Site::Residue(i)) => {
                i + 1 == residues.len() && residues[i] == r
            }
            _ => false,
        }
    }
}

fn every_site(residues: &[u8]) -> impl Iterator<Item = Site> {
    std::iter::once(Site::NTerm)
        .chain((0..residues.len()).map(Site::Residue))
        .chain(std::iter::once(Site::CTerm))
}

fn too_many() -> Error {
    Error::new("err.peptide.forms").with("limit", MAX_FORMS)
}
