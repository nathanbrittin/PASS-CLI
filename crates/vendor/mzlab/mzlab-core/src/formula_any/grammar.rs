//! The grammar of a typed formula (FORMULA-GRAMMAR). One reader (`elements::parse_with`) takes hydrates and isotopes from here, the ion readers take the
//! charge in brackets and the free adduct notation. Every text that read before reads the same; only texts that were errors gain a reading.
//!
//! ```text
//! text      = molecule [ adduct ] | bracketed
//! molecule  = part { dot part }            dot = "·" | "." | "*"
//! part      = [ count ] group { group }    (CuSO4·5H2O: the count 5 multiplies the part)
//! group     = element [ count ] | "(" group { group } ")" [ count ] | "[" mass-number element "]" [ count ]   ([13C]6, [2H]3; D and T as elements)
//! text      = ... | molecule "x" count     (a repeat count as suffix, as the lists write it: C2H4Ox3 is C6H12O3)
//! bracketed = "[" molecule "]" charge       ([C8H11N4O2]+)
//! adduct    = "[" [ k ] "M" { label } { sign [ count ] formula } "]" [ n ] sign    ([2M+Na]+, [M+2H]2+, [M+H-H2O]+, [M]2+)
//! label     = count element mass-number    (Skyline: [M6C13+H]+ is M with six 13C)
//! ```
//! An adduct gives `m/z = (k * M + shift) / |z|`; the shift holds the atoms added or lost and the electrons of the charge (`-z * electron`).

use crate::elements::{add, mass, Formula, ELECTRON};
use crate::error::{Error, Result};
use crate::formula_any::{parse_formula_any, plain_counts};

/// A free adduct: its text, the molecules `k` of M, the signed mass it adds (electrons included) and the signed charge.
#[derive(Clone, Debug, PartialEq)]
pub struct Adduct {
    pub label: String,
    pub k: u64,
    pub shift: f64,
    pub z: i8,
}

impl Adduct {
    /// The m/z of the ion of a neutral mass `m`.
    pub fn mz(&self, m: f64) -> f64 {
        (self.k as f64 * m + self.shift) / f64::from(self.z.abs())
    }
}

/// `count` digits at the start of `s`: the value and the rest (`None` without digits or on overflow).
fn digits(s: &str) -> Option<(u64, &str)> {
    let n = s.bytes().take_while(u8::is_ascii_digit).count();
    (n > 0).then_some((s[..n].parse().ok()?, &s[n..]))
}

/// A part of a hydrate: its count (1 when none) and the formula after it.
fn part(p: &str) -> Option<(u64, &str)> {
    let d = p.len() - p.trim_start_matches(|c: char| c.is_ascii_digit()).len();
    let k = if d == 0 {
        1
    } else {
        p[..d].parse::<u64>().ok()?
    };
    Some((k, &p[d..]))
}

/// Hydrates: «CuSO4·5H2O», «CuSO4.5H2O», «CuSO4*5H2O» as the sum of their parts, each part times its count. `None` when the text has no dot
/// or a part is empty («C6H12O6.», «.H2O»): the old reading keeps its error.
pub(crate) fn hydrate(s: &str, known: &dyn Fn(&str) -> bool) -> Option<Result<Formula>> {
    let dot = |c: char| matches!(c, '·' | '.' | '*');
    if !s.contains(dot) {
        return None;
    }
    let parts: Vec<(u64, &str)> = s.split(dot).map(part).collect::<Option<_>>()?;
    if parts.iter().any(|p| p.1.is_empty()) {
        return None;
    }
    let mut out: Formula = Vec::new();
    for (k, rest) in parts {
        match crate::elements::parse_with(rest, known) {
            Ok(sub) => sub.into_iter().for_each(|(el, n)| {
                let n = n.saturating_mul(k);
                match out.iter_mut().find(|(e, _)| *e == el) {
                    Some(x) => x.1 = x.1.saturating_add(n),
                    None => out.push((el, n)),
                }
            }),
            Err(e) => return Some(Err(e)),
        }
    }
    Some(Ok(out))
}

/// A repeat count written as a suffix, as the contaminant lists do («C2H4Ox3» is C6H12O3): the formula before `x` times the digits after it. `None` when the text has
/// no such suffix or the part before it is no formula, so the old reading keeps its error (`X` is no element, nothing that read before changes).
pub(crate) fn repeat(s: &str, known: &dyn Fn(&str) -> bool) -> Option<Result<Formula>> {
    let d = s.len() - s.trim_end_matches(|c: char| c.is_ascii_digit()).len();
    let head = s[..s.len() - d].strip_suffix(['x', 'X'])?;
    if d == 0 || head.is_empty() {
        return None;
    }
    let k: u64 = s[s.len() - d..].parse().ok()?;
    let f = crate::elements::parse_with(head, known).ok()?;
    Some(Ok(f
        .into_iter()
        .map(|(e, n)| (e, n.saturating_mul(k)))
        .collect()))
}

/// An isotope in brackets at `c[*i]` («[13C]6» gives `("13C", 6)`): moves `i` past it. `None` leaves `i` where it was.
pub(crate) fn isotope_at(c: &[char], i: &mut usize) -> Option<(String, u64)> {
    let num = |j: &mut usize| {
        let (mut v, from) = (0u64, *j);
        while let Some(d) = c.get(*j).and_then(|x| x.to_digit(10)) {
            v = v.checked_mul(10)?.checked_add(u64::from(d))?; // a count beyond u64 is no isotope
            *j += 1;
        }
        (*j > from).then_some(v)
    };
    let mut j = *i + 1;
    let a = u16::try_from(num(&mut j)?).ok()?;
    let from = j;
    while c.get(j).is_some_and(char::is_ascii_alphabetic) {
        j += 1;
    }
    let el: String = c[from..j].iter().collect();
    if c.get(j) != Some(&']') || crate::elements::nuclide(&el, Some(a)).is_none() {
        return None;
    }
    j += 1;
    let n = num(&mut j).unwrap_or(1);
    *i = j;
    Some((format!("{a}{el}"), n))
}

/// The names adduct tables write for solvents and acids. Read letter by letter some give another ion with no error (`OAc` = O + actinium, `IsoProp` = I, S,
/// O, praseodymium, O, P).
const SOLVENTS: [(&str, &str); 13] = [
    ("ACN", "C2H3N"),
    ("MeCN", "C2H3N"),
    ("MeOH", "CH4O"),
    ("EtOH", "C2H6O"),
    ("IsoProp", "C3H8O"),
    ("DMSO", "C2H6OS"),
    ("FA", "CH2O2"),
    ("TFA", "C2HF3O2"),
    ("HAc", "C2H4O2"),
    ("Hac", "C2H4O2"),
    ("HOAc", "C2H4O2"),
    ("AcOH", "C2H4O2"),
    ("OAc", "C2H3O2"),
];

/// A term of an adduct: `count? formula` (`2H`, `H2O`) or a name of `SOLVENTS` (`2ACN`). `Ac` anywhere else is refused: acetyl or acetate.
fn term_mass(t: &str) -> Option<f64> {
    let (k, rest) = digits(t).unwrap_or((1, t));
    let f = SOLVENTS.iter().find(|s| s.0 == rest).map_or(rest, |s| s.1);
    (!f.contains("Ac")).then_some(())?;
    Some(k as f64 * mass(&parse_formula_any(f).ok()?))
}

/// The charge written after an adduct: `+`, `2+`, `-`, `3-`: the signed charge.
fn charge(s: &str) -> Option<i8> {
    let d = s.strip_suffix(['+', '-'])?;
    let sign = s.chars().last()?;
    let n = if d.is_empty() {
        1
    } else {
        d.parse::<i8>().ok()?
    };
    (n > 0).then_some(if sign == '+' { n } else { -n })
}

/// A free adduct written in brackets (`[2M+Na]+`, `[M+2H]2+`, `[M+H-H2O]+`, `[M6C13+H]+`, `[M]2+`), alone as the whole text.
pub fn parse_adduct(t: &str) -> Option<Adduct> {
    let body = t.strip_prefix('[')?;
    let close = body.rfind(']')?;
    let (inner, tail) = (&body[..close], &body[close + 1..]);
    let z = charge(tail)?;
    let (k, rest) = digits(inner).unwrap_or((1, inner));
    let mut rest = rest.strip_prefix('M')?;
    let mut shift = -f64::from(z) * ELECTRON;
    // Skyline labels: «6C13» = six atoms of carbon 13 in M
    while let Some((n, r)) = digits(rest) {
        if !r.starts_with(|c: char| c.is_ascii_uppercase()) {
            return None; // not an element symbol: no slicing inside a multi-byte character
        }
        let el = 1 + r.bytes().skip(1).take_while(u8::is_ascii_lowercase).count();
        let (sym, r2) = r.split_at(el);
        let (a, r3) = digits(r2)?;
        let heavy = crate::elements::nuclide(sym, Some(u16::try_from(a).ok()?))?.1;
        shift += n as f64 * (heavy - crate::elements::mass_of(sym)?);
        rest = r3;
    }
    while !rest.is_empty() {
        let sign = if rest.starts_with('+') {
            1.0
        } else if rest.starts_with('-') {
            -1.0
        } else {
            return None;
        };
        let r = &rest[1..];
        let end = r.find(['+', '-']).unwrap_or(r.len());
        shift += sign * term_mass(&r[..end])?;
        rest = &r[end..];
    }
    Some(Adduct {
        label: t.to_string(),
        k,
        shift,
        z,
    })
}

/// `formula [free adduct]` as one text without spaces: the formula and its adduct. `None` when the text holds no free adduct.
pub fn split_adduct(t: &str) -> Option<(String, Adduct)> {
    let i = t.rfind('[')?;
    let a = parse_adduct(&t[i..])?;
    let head = &t[..i];
    (!head.is_empty()).then(|| (head.to_string(), a))
}

/// «[C8H11N4O2]+»: the formula inside brackets and its signed charge; the ion has the mass of that formula minus the electrons.
pub fn bracketed(t: &str) -> Option<(String, i8)> {
    let body = t.strip_prefix('[')?;
    let close = body.rfind(']')?;
    let (inner, z) = (&body[..close], charge(&body[close + 1..])?);
    // «[13C]6H6+» is a formula with an isotope, «[M+H]+» an adduct without its formula: neither is this
    (!inner.is_empty() && parse_adduct(t).is_none() && parse_formula_any(inner).is_ok())
        .then(|| (inner.to_string(), z))
}

/// The m/z and polarity of an ion written as text with the new notations (a bracketed ion, or a formula with a free adduct): the CLI `ion mz` and `/api/formula`.
pub fn ion_mz(text: &str) -> Option<Result<(f64, i8)>> {
    let t: String = plain_counts(text)
        .split_whitespace()
        .collect::<String>()
        .replace('−', "-");
    if let Some((f, z)) = bracketed(&t) {
        return Some(parse_formula_any(&f).map(|f| (ion_of(mass(&f), z), z.signum())));
    }
    let (head, a) = split_adduct(&t)?;
    Some(parse_formula_any(&head).map(|f| (a.mz(mass(&f)), a.z.signum())))
}

/// The m/z of the neutral mass `m` carrying the charge `z` (signed, electrons only): `(m - z*e) / |z|`.
pub fn ion_of(m: f64, z: i8) -> f64 {
    (m - f64::from(z) * ELECTRON) / f64::from(z.abs())
}

/// `/api/formula` for a text with the new notations when the old reading failed: the JSON of the neutral formula, then the ion row of the text
/// (`adduct` = the free adduct or empty for a bracketed ion; `mz` as the other rows are written). `None` when the text has none of them.
pub fn formula_mz_json(text: &str, offset: Option<f64>) -> Option<Result<String>> {
    let t: String = plain_counts(text)
        .split_whitespace()
        .collect::<String>()
        .replace('−', "-");
    let (head, label, z_of): (String, String, Box<dyn Fn(f64) -> f64>) =
        if let Some((f, z)) = bracketed(&t) {
            let n = if z.abs() > 1 {
                z.abs().to_string()
            } else {
                String::new()
            };
            let label = format!("[M]{n}{}", if z > 0 { '+' } else { '-' });
            (f, label, Box::new(move |m| ion_of(m, z)))
        } else {
            let (f, a) = split_adduct(&t)?;
            (f, a.label.clone(), Box::new(move |m| a.mz(m)))
        };
    Some(build_json(&head, &label, &*z_of, offset))
}

fn build_json(
    head: &str,
    label: &str,
    z_of: &dyn Fn(f64) -> f64,
    offset: Option<f64>,
) -> Result<String> {
    use crate::elements::{formula_mz, round_half_up};
    use crate::json::{round, Out};
    let f = parse_formula_any(head)?;
    let m = mass(&f);
    let z = z_of(m) + offset.unwrap_or(0.0);
    let base = formula_mz(head, None)?;
    let nom = crate::nominal::nominal_mass(&f);
    let mut o = Out::default();
    o.raw(",\"adduct\":")
        .str(label)
        .raw(",\"mz\":")
        .num(round(z, 4))
        .raw(",\"mz5\":")
        .num(round(z, 5))
        .raw(",\"mz1\":")
        .num(round_half_up(z, 1))
        .raw(",\"nominal\":")
        .int(round_half_up(nom + (z - m), 0) as i64)
        .raw(",\"mz0\":")
        .int(round_half_up(z, 0) as i64);
    if let Some(d) = offset {
        o.raw(",\"offset_da\":").num(d);
    }
    let body = base
        .strip_suffix('}')
        .ok_or_else(|| Error::new("err.formula.unreadable").with("formula", head))?;
    Ok(format!("{body}{}}}", o.0))
}

/// `n` acetyl groups (C2H3O) in the open group: read as actinium, sodium acetate weighed 266 Da.
pub(crate) fn acetyl(stack: &mut [Formula], n: u64) {
    if let Some(f) = stack.last_mut() {
        for (e, k) in [("C", 2), ("H", 3), ("O", 1)] {
            add(f, e, n.saturating_mul(k));
        }
    }
}

#[cfg(test)]
#[path = "grammar_tests.rs"]
mod tests;
