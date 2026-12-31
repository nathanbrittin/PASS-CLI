//! A SMILES typed in the search box: its formula by counting atoms and implicit hydrogens (organic subset with the usual valences, aromatic atoms,
//! bracket atoms with explicit hydrogens). The rows are the ones of the formula, with a «from SMILES» row first. A text this small reader does not
//! understand (an ion, stereo-only forms it cannot count, bad rings) gives nothing, so the drawing code stays the reference for chemistry.

use super::{Answer, Req, Row};
use crate::elements::{fmt, Formula};

/// Valences tried in order for the implicit hydrogens of an organic-subset atom.
fn valences(el: &str) -> &'static [u32] {
    match el {
        "B" => &[3],
        "C" => &[4],
        "N" | "P" => &[3, 5],
        "O" => &[2],
        "S" => &[2, 4, 6],
        _ => &[1],
    }
}

fn bump(f: &mut Formula, el: &str, n: u64) {
    if n == 0 {
        return;
    }
    match f.iter_mut().find(|(e, _)| e == el) {
        Some(x) => x.1 += n,
        None => f.push((el.to_string(), n)),
    }
}

/// An open ring: its digit, the atom that opened it and the bond typed before the digit.
type Ring = (String, usize, u32);

struct Atom {
    el: String,
    aromatic: bool,
    bracket_h: Option<u32>,
    charge: i32,
    bonds: u32,
}

/// The charge that ends a bracket atom: `+`, `-`, `++`, `+2`; nothing is 0, any other text is not read.
fn charge(t: &str) -> Option<i32> {
    let Some(sign) = t.chars().next() else {
        return Some(0);
    };
    let one = match sign {
        '+' => 1,
        '-' => -1,
        _ => return None,
    };
    let more = t.trim_start_matches(sign);
    let n = (t.len() - more.len()) as i32;
    match more {
        "" => Some(one * n),
        d if n == 1 => Some(one * i32::from(d.parse::<u8>().ok()?)),
        _ => None,
    }
}

/// A bracket atom `[13CH4]`: isotope, symbol, explicit hydrogens, charge; a class is not read here.
fn bracket(inner: &str) -> Option<Atom> {
    let digits = inner.bytes().take_while(u8::is_ascii_digit).count();
    let iso = &inner[..digits];
    let rest = &inner[digits..];
    let sym_len = if rest.len() > 1
        && rest.as_bytes()[1].is_ascii_lowercase()
        && !matches!(rest.as_bytes()[0], b'c' | b'n' | b'o' | b'p' | b's')
    {
        2
    } else {
        1
    };
    let sym = rest.get(..sym_len)?;
    let aromatic = sym.chars().next()?.is_ascii_lowercase();
    let mut after = rest[sym_len..].trim_start_matches(['@', '?']);
    let mut h = 0u32;
    if let Some(r) = after.strip_prefix('H') {
        let d = r.bytes().take_while(u8::is_ascii_digit).count();
        h = if d == 0 { 1 } else { r[..d].parse().ok()? };
        after = &r[d..];
    }
    let charge = charge(after)?;
    let mut el = sym.to_string();
    el[..1].make_ascii_uppercase();
    if !iso.is_empty() {
        el = format!("[{iso}{el}]");
    }
    Some(Atom {
        el,
        aromatic,
        bracket_h: Some(h),
        charge,
        bonds: 0,
    })
}

/// The formula text of the atoms with their implicit hydrogens.
fn counted(atoms: &[Atom]) -> String {
    let mut f: Formula = Vec::new();
    for a in atoms {
        bump(&mut f, &a.el, 1);
        let h = match a.bracket_h {
            Some(h) => h,
            None => {
                // an aromatic atom has one more bond (its double bond), but not O, S nor a three-neighbour N or P (pyrrole type)
                let more = a.aromatic
                    && !matches!(a.el.as_str(), "O" | "S")
                    && !(matches!(a.el.as_str(), "N" | "P") && a.bonds >= 3);
                let used = a.bonds + u32::from(more);
                valences(&a.el)
                    .iter()
                    .find(|v| **v >= used)
                    .map_or(0, |v| v - used)
            }
        };
        bump(&mut f, "H", u64::from(h));
    }
    fmt(&f)
}

/// An organic-subset atom at `c[*i]` (`C`, `Cl`, `Br`, aromatic `c`): moves `i` onto its last letter.
fn organic(c: &[char], i: &mut usize) -> Atom {
    let ch = c[*i];
    let mut el = ch.to_string();
    if (ch == 'C' && c.get(*i + 1) == Some(&'l')) || (ch == 'B' && c.get(*i + 1) == Some(&'r')) {
        el.push(c[*i + 1]);
        *i += 1;
    }
    let aromatic = ch.is_ascii_lowercase();
    el[..1].make_ascii_uppercase();
    Atom {
        el,
        aromatic,
        bracket_h: None,
        charge: 0,
        bonds: 0,
    }
}

/// The formula of a SMILES, `None` when it is not one this reader counts. Charges that cancel out are part of a neutral molecule (a nitro group, an N-oxide);
/// an ion gives nothing.
pub(crate) fn formula_of(t: &str) -> Option<String> {
    let c: Vec<char> = t.chars().collect();
    let mut atoms: Vec<Atom> = Vec::new();
    let mut prev: Option<usize> = None;
    let mut stack: Vec<Option<usize>> = Vec::new();
    let mut rings: Vec<Ring> = Vec::new();
    let mut order = 0u32; // a bond typed before the next atom (0 = default)
    let mut i = 0;
    let link = |atoms: &mut Vec<Atom>, a: usize, b: usize, o: u32| {
        let w = if o == 0 { 1 } else { o };
        atoms[a].bonds += w;
        atoms[b].bonds += w;
    };
    while i < c.len() {
        let ch = c[i];
        let new = match ch {
            '[' => {
                let j = c[i..].iter().position(|x| *x == ']')? + i;
                let inner: String = c[i + 1..j].iter().collect();
                i = j;
                Some(bracket(&inner)?)
            }
            'B' | 'C' | 'N' | 'O' | 'P' | 'S' | 'F' | 'I' | 'b' | 'c' | 'n' | 'o' | 'p' | 's' => {
                Some(organic(&c, &mut i))
            }
            _ => None,
        };
        if let Some(a) = new {
            atoms.push(a);
            let n = atoms.len() - 1;
            if let Some(p) = prev {
                link(&mut atoms, p, n, order);
            }
            prev = Some(n);
            order = 0;
        } else {
            match ch {
                '-' | '/' | '\\' | ':' => order = 1,
                '=' => order = 2,
                '#' => order = 3,
                '(' => stack.push(Some(prev?)),
                ')' | '.' if order != 0 => return None, // a bond with no atom after it
                ')' => prev = stack.pop()?,
                '.' => prev = None,
                '0'..='9' | '%' => {
                    let key = if ch == '%' {
                        let d: String = c.get(i + 1..i + 3)?.iter().collect();
                        i += 2;
                        d
                    } else {
                        ch.to_string()
                    };
                    let p = prev?;
                    if let Some(k) = rings.iter().position(|r| r.0 == key) {
                        let (_, a, o) = rings.remove(k);
                        link(&mut atoms, a, p, if order == 0 { o } else { order });
                    } else {
                        rings.push((key, p, order));
                    }
                    order = 0;
                }
                _ => return None,
            }
        }
        i += 1;
    }
    if !rings.is_empty() || !stack.is_empty() || atoms.is_empty() || order != 0 {
        return None;
    }
    if atoms.iter().map(|a| a.charge).sum::<i32>() != 0 {
        return None;
    }
    Some(counted(&atoms))
}

/// A text that only a SMILES has the shape of: no spaces, a bond, branch or ring digit, and an atom letter beside it.
fn shaped(t: &str) -> bool {
    let t = t.trim();
    t.len() > 2
        && !t.contains(char::is_whitespace)
        && t.contains([
            '=', '#', '(', '-', '1', '2', '3', '4', '5', '6', '7', '8', '9',
        ])
        && t.contains(|c: char| c.is_ascii_alphabetic())
        && t.chars()
            .all(|c| c.is_ascii_alphanumeric() || "=#()[]@+-/\\%.:".contains(c))
}

/// The «from SMILES» row and the rows of the formula it gives.
pub(super) fn rows(q: &Req, out: &mut Answer) -> bool {
    let t = q.text.trim();
    if !shaped(t) {
        return false;
    }
    let Some(fm) = formula_of(t) else {
        return false;
    };
    let before = out.groups.len();
    super::formula::for_formula_text(q, &fm, out);
    if out.groups.len() == before {
        return false;
    }
    let row = Row::new("formula", "pal.smiles.from")
        .v("formula", &fm)
        .v("smiles", t)
        .act("", "open_tab", &super::formula::open_calc(&fm));
    out.groups
        .insert(before, ("smiles", "pal.res.smiles", vec![row]));
    true
}
