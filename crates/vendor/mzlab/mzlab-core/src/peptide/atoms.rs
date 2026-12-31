//! Element counts that may be negative (a modification takes atoms away), with the mass that came without a formula kept apart.

use std::collections::BTreeMap;

use crate::elements::{mass_of, nuclide, ELECTRON};
use crate::error::{Error, Result};
use crate::isoscore::{fine_pattern_cut, Peak};
use crate::pysum::pysum;

/// A count above this is a typing error, and sums of counts stay far from overflow.
const MAX_COUNT: i64 = 1_000_000;

/// Counts by element (`C`) or isotope (`13C`), and `gap` = the mass written as a number, whose atoms are unknown.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Atoms {
    pub counts: BTreeMap<String, i64>,
    pub gap: f64,
}

impl Atoms {
    /// A ProForma formula: `C12 H20 O2`, `HN-1O2`, `[13C2]C-2`. Case matters and a zero count is refused.
    pub fn parse(text: &str) -> Result<Self> {
        let bad = || Error::new("err.formula.unreadable").with("formula", text);
        let mut out = Atoms::default();
        let mut rest = text.trim_start();
        while !rest.is_empty() {
            let (key, n, next) = match rest.strip_prefix('[') {
                Some(inner) => {
                    let (item, after) = inner.split_once(']').ok_or_else(bad)?;
                    let item = item.trim();
                    let digits = item.bytes().take_while(u8::is_ascii_digit).count();
                    let a: u16 = item[..digits].parse().map_err(|_| bad())?;
                    let (el, n, left) = pair(&item[digits..]).ok_or_else(bad)?;
                    nuclide(el, Some(a)).ok_or_else(bad)?;
                    if !left.is_empty() {
                        return Err(bad());
                    }
                    (format!("{a}{el}"), n, after)
                }
                None => {
                    let (el, n, left) = pair(rest).ok_or_else(bad)?;
                    (el.to_string(), n, left)
                }
            };
            *out.counts.entry(key).or_insert(0) += n;
            rest = next.trim_start();
        }
        if text.trim().is_empty() {
            return Err(bad());
        }
        out.counts.retain(|_, n| *n != 0);
        Ok(out)
    }

    /// Only for the formulas of the tables of this module, which a test reads one by one.
    pub(super) fn table(text: &str) -> Self {
        Atoms::parse(text).unwrap_or_default()
    }

    pub fn is_zero(&self) -> bool {
        self.gap == 0.0 && self.counts.values().all(|n| *n == 0)
    }

    /// Isotopes put in the place of ordinary atoms, and nothing else (`C-6[13C6]`).
    pub(super) fn only_isotopes(&self) -> bool {
        let net = |el: &str| -> i64 {
            let same = self.counts.iter().filter(|(k, _)| element(k) == el);
            same.map(|(_, n)| n).sum()
        };
        !self.is_zero() && self.gap == 0.0 && self.counts.keys().all(|k| net(element(k)) == 0)
    }

    pub fn add(&mut self, other: &Atoms, times: i64) {
        for (el, n) in &other.counts {
            match self.counts.get_mut(el) {
                Some(x) => *x += n * times,
                None => {
                    self.counts.insert(el.clone(), n * times);
                }
            }
        }
        self.gap += other.gap * times as f64;
    }

    /// The counts a molecule can have: an isotope written with a negative count (`[12C-2]`) is taken from its element, then every element of
    /// `isotopes` becomes that isotope; the isotopes already written stay. An element below zero is an error, unless a mass written as a number is large
    /// enough to hold what is missing (the CO an a ion loses from `X[+99.5]`).
    pub(super) fn settle(mut self, isotopes: &[String]) -> Result<Self> {
        let taken: Vec<(String, i64)> = self
            .counts
            .iter()
            .filter(|(k, n)| **n < 0 && is_monoisotopic(k))
            .map(|(k, n)| (k.clone(), *n))
            .collect();
        for (key, n) in taken {
            self.counts.remove(&key);
            *self.counts.entry(element(&key).to_string()).or_insert(0) += n;
        }
        for iso in isotopes {
            if let Some(n) = self.counts.remove(element(iso)) {
                *self.counts.entry(iso.clone()).or_insert(0) += n;
            }
        }
        self.counts.retain(|_, n| *n != 0);
        let mut missing = self.counts.iter().filter(|(_, n)| **n < 0);
        let owed: f64 = missing
            .clone()
            .map(|(el, n)| mono(el).unwrap_or(0.0) * -*n as f64)
            .sum();
        match missing.next() {
            Some((el, _)) if owed > self.gap => {
                Err(Error::new("err.peptide.negative").with("element", el))
            }
            _ => Ok(self),
        }
    }

    /// Monoisotopic mass (of the most abundant isotope of each element), Da.
    pub fn mass(&self) -> f64 {
        let known = pysum(
            self.counts
                .iter()
                .map(|(el, n)| mono(el).unwrap_or(0.0) * *n as f64),
        );
        known + self.gap
    }

    /// m/z of the ion with `z` protons more, or fewer when `z` is negative. `z` is never 0.
    pub fn mz(&self, z: i32) -> f64 {
        let proton = mono("H").unwrap_or(0.0) - ELECTRON;
        (self.mass() + f64::from(z) * proton) / f64::from(z.unsigned_abs())
    }

    /// The formula in Hill order, none when part of the mass has no formula.
    pub fn formula(&self) -> Option<String> {
        let counts: Vec<(String, i64)> = self.counts.clone().into_iter().collect();
        (self.gap == 0.0).then(|| crate::composition::format_formula(&counts))
    }

    /// The isotope peaks of the ion with `z` protons more (or fewer), down to `min_rel` % of the tallest. A mass without a formula has no pattern.
    pub fn isotopes(&self, z: i32, min_rel: f64) -> Result<Vec<Peak>> {
        if self.gap != 0.0 {
            return Err(Error::new("err.peptide.noFormula"));
        }
        if z == 0 {
            return Err(Error::new("err.peptide.charge").with("charge", z));
        }
        let mut ion = self.clone();
        *ion.counts.entry("H".to_string()).or_insert(0) += i64::from(z);
        // the hydrogens of a peptide all made 2H: the lost proton is one of them
        if ion.counts.get("H").is_some_and(|n| *n < 0) {
            let n = ion.counts.remove("H").unwrap_or(0);
            *ion.counts.entry("2H".to_string()).or_insert(0) += n;
        }
        let counts: Vec<(String, i64)> = ion.counts.into_iter().collect();
        fine_pattern_cut(&counts, z, min_rel, f64::INFINITY)
    }
}

/// `C12...` -> (`C`, 12, the rest); no number is 1. `D` and `T` are not elements here: they are written `[2H]` and `[3H]`.
fn pair(text: &str) -> Option<(&str, i64, &str)> {
    let text = text.trim_start();
    let known = |n: usize| {
        text.get(..n)
            .filter(|e| *e != "D" && *e != "T" && nuclide(e, None).is_some())
    };
    let two = text.as_bytes().get(1).is_some_and(u8::is_ascii_lowercase);
    let el = known(if two { 2 } else { 1 })?;
    let rest = &text[el.len()..];
    let after = rest.trim_start();
    let sign = usize::from(after.starts_with(['-', '+']));
    let digits = after[sign..].bytes().take_while(u8::is_ascii_digit).count();
    if digits == 0 {
        return (sign == 0).then_some((el, 1, rest));
    }
    let n: i64 = after[..sign + digits].parse().ok()?;
    (n != 0 && n.abs() <= MAX_COUNT).then_some((el, n, &after[sign + digits..]))
}

/// The element of `13C` or `C`.
pub(super) fn element(key: &str) -> &str {
    key.trim_start_matches(|c: char| c.is_ascii_digit())
}

fn is_monoisotopic(key: &str) -> bool {
    let el = element(key);
    let a = key[..key.len() - el.len()].parse::<u16>().ok();
    a.is_some() && a == nuclide(el, None).map(|n| n.0)
}

pub(super) fn mono(key: &str) -> Option<f64> {
    mass_of(key).or_else(|| nuclide(key, None).map(|n| n.1))
}
