//! Formulas with elements outside the 14 of the small mass table of `elements` (`Zn(HCOO)(CH3CN)2`): the reading of the isotope pattern and of the mass of a
//! formula, and the lenient element counts. A capitalised letter followed by a lowercase one is one element whenever the pair is in the nuclide table (`Fe`, `Co`, `Cu`, `Hg`);
//! `CO`, `CH3OH`, `HCN` and `NO` (uppercase second letters) and lower-case spellings (`co` = C + O) read as before. The strict `parse_formula` refuses an element
//! outside its table.

pub mod grammar;
mod subscript;

pub use subscript::{plain_counts, typed_formula};

use crate::elements::{mass_of, normalize_formula, nuclide, parse_with, Formula};
use crate::error::Result;

/// Lenient element counts of a formula text, for reading what other tools wrote (`C9H10N2O` and `N2OC9H10` are equal).
/// Anything that is not an element symbol (charge signs, brackets, spaces) is skipped, a missing or unreadable count (too many
/// digits for `u64`) is 1, repeated symbols add up, and symbols are not checked against the element table.
pub fn parse_formula_lenient(s: &str) -> std::collections::BTreeMap<String, u64> {
    let s = &*plain_counts(s);
    let b = s.as_bytes();
    let mut d = std::collections::BTreeMap::new();
    let mut i = 0;
    while i < b.len() {
        if !b[i].is_ascii_uppercase() {
            i += 1;
            continue;
        }
        let mut j = i + 1;
        if j < b.len() && b[j].is_ascii_lowercase() {
            j += 1;
        }
        let k = j;
        while j < b.len() && b[j].is_ascii_digit() {
            j += 1;
        }
        let n = s[k..j].parse().unwrap_or(1);
        let c = d.entry(s[i..k].to_string()).or_insert(0u64);
        *c = c.saturating_add(n);
        i = j;
    }
    d
}

/// The elements of one letter outside the small table.
const RARE: [char; 5] = ['B', 'V', 'W', 'U', 'Y'];

/// `parse_formula` that also reads every two-letter element of the nuclide table (`Zn`, `Fe`, `Co`, `Cu`, `Ni`, `Ca`, `Cd`, `Hg`...) when typed capital + lowercase,
/// the one-letter elements of `RARE` in a text that only a formula can be, and `Ac` as acetyl (`Zn(OAc)2`, `Ac2O`; actinium is `[227Ac]`).
pub fn parse_formula_any(s: &str) -> Result<Formula> {
    let rare = with_rare(&normalize_formula(s));
    parse_with(s, &|e| {
        mass_of(e).is_some() || ((rare || e.len() > 1) && nuclide(e, None).is_some())
    })
}

/// A formula with an element of `RARE` counts an atom that carbon chemistry has (`C6H7BO2`, `UO2`, `B(OH)3`); `PCB153`, `UV328`, `BP3` and `PFBS` are names and
/// stay unread.
fn with_rare(s: &str) -> bool {
    let c: Vec<char> = s.chars().collect();
    let (mut rare, mut count, mut partner, mut i) = (false, false, false, 0);
    while i < c.len() {
        let two = c.get(i + 1).is_some_and(char::is_ascii_lowercase);
        if RARE.contains(&c[i]) && !two {
            rare = true;
            i += 1;
            while c.get(i).is_some_and(char::is_ascii_digit) {
                i += 1;
            }
            continue;
        }
        count |= c[i].is_ascii_digit();
        partner |= match (c[i], two) {
            ('C' | 'H' | 'N' | 'O' | 'F' | 'S', false) => true,
            ('C', true) => c[i + 1] == 'l',
            ('B', true) => c[i + 1] == 'r',
            _ => false,
        };
        i += 1 + usize::from(two);
    }
    rare && count && partner
}

/// Mass of an element of the small table, else of the most abundant isotope of the nuclide table (`Zn` 63.9291).
pub fn mono_any(e: &str) -> Option<f64> {
    mass_of(e).or_else(|| nuclide(e, None).map(|x| x.1))
}

#[cfg(test)]
mod tests;
