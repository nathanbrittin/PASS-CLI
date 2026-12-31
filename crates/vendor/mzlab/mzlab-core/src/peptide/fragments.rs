//! The fragments expected when the backbone breaks once: each one lists the forms that give it, so a fragment of some forms only is the one that
//! tells them apart. No intensities: they are not predicted.

use std::collections::BTreeMap;

use super::atoms::{element, Atoms};
use super::forms::{Form, Spot};
use super::mods::Modification;
use super::{Peptide, Site};
use crate::error::Result;

/// The bond that breaks and the side that keeps the charge. Electron capture gives `ZDot`, z with one hydrogen more, and often `ZPrime`, with two.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Series {
    A,
    B,
    C,
    X,
    Y,
    Z,
    ZDot,
    ZPrime,
}

impl Series {
    pub const ALL: [Series; 8] = [
        Series::A,
        Series::B,
        Series::C,
        Series::X,
        Series::Y,
        Series::Z,
        Series::ZDot,
        Series::ZPrime,
    ];

    pub fn name(self) -> &'static str {
        match self {
            Series::A => "a",
            Series::B => "b",
            Series::C => "c",
            Series::X => "x",
            Series::Y => "y",
            Series::Z => "z",
            Series::ZDot => "z.",
            Series::ZPrime => "z'",
        }
    }

    /// What the neutral fragment has beyond its residues; the charge is added protons.
    fn ends(self) -> &'static str {
        match self {
            Series::A => "C-1O-1",
            Series::B => "",
            Series::C => "NH3",
            Series::X => "CO2",
            Series::Y => "H2O",
            Series::Z => "ON-1H-1",
            Series::ZDot => "ON-1",
            Series::ZPrime => "OHN-1",
        }
    }

    /// The element of `ends` that comes from a residue at the bond, or goes back to it: the carbon of the CO before the bond, the nitrogen after it.
    fn shared(self) -> Option<&'static str> {
        match self {
            Series::A | Series::X => Some("C"),
            Series::C | Series::Z | Series::ZDot | Series::ZPrime => Some("N"),
            Series::B | Series::Y => None,
        }
    }

    fn first(self) -> bool {
        matches!(self, Series::A | Series::B | Series::C)
    }

    /// The N-Cα bond before a proline is part of its ring: the break leaves the two sides joined.
    fn blocked_by_proline(self) -> bool {
        matches!(self, Series::C | Series::Z | Series::ZDot | Series::ZPrime)
    }

    fn loses_water(self) -> bool {
        matches!(self, Series::A | Series::B | Series::Y)
    }
}

#[derive(Debug, Clone)]
pub struct FragmentOpts {
    pub series: Vec<Series>,
    /// Every charge from 1 to this one.
    pub max_charge: u8,
    /// One neutral loss for each fragment: water, ammonia, and what a modification of the fragment loses.
    pub losses: bool,
}

impl Default for FragmentOpts {
    fn default() -> Self {
        FragmentOpts {
            series: vec![Series::B, Series::Y],
            max_charge: 1,
            losses: false,
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct Fragment {
    pub series: Series,
    /// Residues in the fragment, counted from its own end.
    pub number: usize,
    pub charge: u8,
    /// The formula lost.
    pub loss: Option<&'static str>,
    pub mz: f64,
    /// The forms that give it, as indices in `Peptide::forms`.
    pub forms: Vec<usize>,
}

/// Two masses this near are the same atoms added in another order.
const SAME: f64 = 1e-7;
/// Ordinary losses, and the residues that give them while they carry no modification.
const COMMON: [(&str, &str); 2] = [("STED", "H2O"), ("RKNQ", "NH3")];

type Key = (Series, usize, u8, Option<&'static str>);
type Found = BTreeMap<Key, Vec<(f64, Vec<usize>)>>;

/// The part of a form on one side of a broken bond.
struct Side<'a> {
    form: &'a Form,
    carried: &'a [(Spot, &'a Modification)],
    /// The bond is after this many residues.
    cut: usize,
    first: bool,
}

impl Side<'_> {
    fn holds(&self, spot: Spot) -> bool {
        match spot {
            Spot::Site(Site::NTerm) => self.first,
            Spot::Site(Site::CTerm) => !self.first,
            Spot::Site(Site::Residue(i)) | Spot::Within(i, _) => (i < self.cut) == self.first,
        }
    }

    fn losses(&self, common: bool) -> Vec<&'static str> {
        let mut out: Vec<&'static str> = vec![];
        let mut add = |f: &'static str| {
            if !out.contains(&f) {
                out.push(f);
            }
        };
        let at = |i: usize| {
            self.carried
                .iter()
                .any(|(s, _)| *s == Spot::Site(Site::Residue(i)))
        };
        // the free acid at the end of a y ion gives its water whatever the residues are
        let ended = |s: &Spot| *s == Spot::Site(Site::CTerm);
        if common && !self.first && !self.carried.iter().any(|(s, _)| ended(s)) {
            add("H2O");
        }
        for (i, r) in self.form.residues.iter().enumerate() {
            if !common || !self.holds(Spot::Site(Site::Residue(i))) || at(i) {
                continue;
            }
            for (residues, formula) in COMMON {
                if residues.contains(char::from(*r)) {
                    add(formula);
                }
            }
        }
        for (spot, m) in self.carried.iter().filter(|(s, _)| self.holds(*s)) {
            let Spot::Site(Site::Residue(i)) = spot else {
                continue;
            };
            for (residues, formula) in m.known.map_or(&[][..], |k| k.losses) {
                if residues.contains(char::from(self.form.residues[*i])) {
                    add(formula);
                }
            }
        }
        out
    }
}

impl Peptide {
    /// The expected fragments of all the forms, by series, number, charge and loss.
    pub fn fragments(&self, forms: &[Form], o: &FragmentOpts) -> Result<Vec<Fragment>> {
        let mut found = Found::new();
        for (k, form) in forms.iter().enumerate() {
            self.fragments_of(k, form, o, &mut found)?;
        }
        Ok(found
            .into_iter()
            .flat_map(|((series, number, charge, loss), list)| {
                list.into_iter().map(move |(mz, forms)| Fragment {
                    series,
                    number,
                    charge,
                    loss,
                    mz,
                    forms,
                })
            })
            .collect())
    }

    fn fragments_of(
        &self,
        k: usize,
        form: &Form,
        o: &FragmentOpts,
        found: &mut Found,
    ) -> Result<()> {
        let carried = self.carried(form);
        let n = form.residues.len();
        let mut sides = [Atoms::default(), Atoms::default()];
        for (spot, m) in &carried {
            match spot {
                Spot::Site(Site::NTerm) => sides[0].add(&m.atoms, 1),
                _ => sides[1].add(&m.atoms, 1),
            }
        }
        for (i, code) in form.residues.iter().enumerate() {
            sides[1].add(self.residue(i, *code)?, 1);
        }
        for cut in 1..n {
            // the residue before the bond, with what it carries, goes from the second side to the first
            let i = cut - 1;
            let mut moved = self.residue(i, form.residues[i])?.clone();
            for (spot, m) in &carried {
                if matches!(spot, Spot::Site(Site::Residue(x)) | Spot::Within(x, _) if *x == i) {
                    moved.add(&m.atoms, 1);
                }
            }
            sides[0].add(&moved, 1);
            sides[1].add(&moved, -1);
            // inside a part without an order nobody knows what is on each side
            if self.unordered.iter().any(|(a, b)| *a < cut && cut < *b) {
                continue;
            }
            for series in &o.series {
                let first = series.first();
                if series.blocked_by_proline() && form.residues[cut] == b'P' {
                    continue;
                }
                let mut atoms = sides[usize::from(!first)].clone();
                atoms.add(&self.ends(form, &carried, cut, *series)?, 1);
                let side = Side {
                    form,
                    carried: &carried,
                    cut,
                    first,
                };
                let number = if first { cut } else { n - cut };
                self.ions(k, &atoms, (*series, number), &side, o, found)?;
            }
        }
        Ok(())
    }

    /// One fragment at each charge, whole and with each loss. A loss the fragment has no atoms for is left out.
    fn ions(
        &self,
        k: usize,
        atoms: &Atoms,
        (series, number): (Series, usize),
        side: &Side,
        o: &FragmentOpts,
        found: &mut Found,
    ) -> Result<()> {
        let losses = match o.losses {
            true => side.losses(series.loses_water()),
            false => vec![],
        };
        for loss in std::iter::once(None).chain(losses.into_iter().map(Some)) {
            let mut a = atoms.clone();
            if let Some(f) = loss {
                a.add(&Atoms::table(f), -1);
            }
            let a = match (a.settle(&self.isotopes), loss) {
                (Ok(a), _) => a,
                (Err(_), Some(_)) => continue,
                (Err(e), None) => return Err(e),
            };
            for z in 1..=o.max_charge {
                let mz = a.mz(i32::from(z));
                let list = found.entry((series, number, z, loss)).or_default();
                match list.iter_mut().find(|(m, _)| (m - mz).abs() < SAME) {
                    Some((_, forms)) => forms.push(k),
                    None => list.push((mz, vec![k])),
                }
            }
        }
        Ok(())
    }

    /// `Series::ends`, with the atom shared across the bond as heavy as its residue: a lysine with six 13C gives a 13CO to lose.
    fn ends(
        &self,
        form: &Form,
        carried: &[(Spot, &Modification)],
        cut: usize,
        series: Series,
    ) -> Result<Atoms> {
        let mut ends = Atoms::table(series.ends());
        let Some(el) = series.shared() else {
            return Ok(ends);
        };
        let i = if el == "C" { cut - 1 } else { cut };
        let mut residue = self.residue(i, form.residues[i])?.clone();
        let here = Spot::Site(Site::Residue(i));
        for (_, m) in carried
            .iter()
            .filter(|(s, m)| *s == here && m.atoms.only_isotopes())
        {
            residue.add(&m.atoms, 1);
        }
        // only a residue with no ordinary atom of the element left: in one with a few heavy atoms nobody knows which they are
        if residue.counts.get(el) == Some(&0) {
            let heavy = residue
                .counts
                .iter()
                .find(|(k, n)| **n > 0 && *k != el && element(k) == el);
            if let (Some((k, _)), Some(n)) = (heavy, ends.counts.remove(el)) {
                ends.counts.insert(k.clone(), n);
            }
        }
        Ok(ends)
    }
}
