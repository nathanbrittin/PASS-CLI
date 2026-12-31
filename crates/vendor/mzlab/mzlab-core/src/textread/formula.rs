//! The formula readings of a text: a neutral formula, a formula with one of the 20 adducts of the catalogue (`C6H12O6 [M+Na]+`, `C6H12O6+Na`, `+H-H2O`),
//! a formula with its charge sign (`C8H11N4O2+`) and a signed shift of the m/z (`C9H8O4-18`). The formula itself is read by `formula_any` (no second parser).
//! A text without capitals keeps every reading of its letters (`co` is C + O and Co), never one silent choice.

use super::{Ctx, Fail, Reading};
use crate::adduct_table::{ion_terms, names};
use crate::elements::{fmt, mass, split_offset};
use crate::formula_any::grammar::{self, ion_of as ion_of_charge, Adduct};
use crate::formula_any::{mono_any, parse_formula_any, plain_counts};
use crate::json::round;
use crate::jsonb::{int, opt, text, Obj};

/// Readings of one lower-case text kept at most (`co`, `no`, `ch3oh`...).
const MAX_ALTS: usize = 4;
/// Letters of a lower-case text whose splits are tried: `lower_alts` calls itself once a letter, and a pasted page would fill the stack.
const MAX_LOWER: usize = 200;

/// The adduct written in a text (bracket form `[M+Na]+`, `[M+Na]`, or the short tail `+Na`, `-H`, `+H-H2O`): the text without it and its catalogue name.
pub(crate) fn adduct_in(t: &str) -> (String, Option<&'static str>) {
    if let Some(i) = t.find('[') {
        let (head, tail) = (&t[..i], &t[i..]);
        let base = |n: &str| {
            n.trim_end_matches(['+', '-'])
                .trim_end_matches(|c: char| c.is_ascii_digit())
                .to_string()
        };
        let hit = names().find(|n| *n == tail).or_else(|| {
            let mut m = names().filter(|n| base(n) == tail);
            m.next().filter(|_| m.next().is_none())
        });
        if let (Some(n), false) = (hit, head.is_empty()) {
            return (head.to_string(), Some(n));
        }
    }
    let tail_of = |n: &'static str| {
        n.strip_prefix("[M")
            .and_then(|r| r.split(']').next())
            .filter(|x| !x.is_empty())
    };
    let best = names()
        .filter_map(|n| tail_of(n).map(|x| (n, x)))
        .filter(|(_, x)| t.len() > x.len() && t.ends_with(x))
        .max_by_key(|(_, x)| x.len());
    match best {
        Some((n, x)) => (t[..t.len() - x.len()].to_string(), Some(n)),
        None => (t.to_string(), None),
    }
}

/// The formulas a lower-case text may be: each letter alone, or two letters as one element of the tables; fewest two-letter elements first.
fn lower_alts(body: &str) -> Vec<String> {
    fn go(c: &[char], i: usize, cur: &mut String, merges: usize, out: &mut Vec<(usize, String)>) {
        if out.len() >= 64 {
            return;
        }
        let Some(&ch) = c.get(i) else {
            out.push((merges, cur.clone()));
            return;
        };
        if !ch.is_ascii_alphabetic() {
            cur.push(ch);
            go(c, i + 1, cur, merges, out);
            cur.pop();
            return;
        }
        let at = cur.len();
        cur.push(ch.to_ascii_uppercase());
        go(c, i + 1, cur, merges, out);
        cur.truncate(at);
        if let Some(&n) = c.get(i + 1).filter(|n| n.is_ascii_alphabetic()) {
            let pair = format!("{}{}", ch.to_ascii_uppercase(), n);
            if mono_any(&pair).is_some() {
                cur.push_str(&pair);
                go(c, i + 2, cur, merges + 1, out);
                cur.truncate(at);
            }
        }
    }
    if body.chars().count() > MAX_LOWER {
        return vec![body.to_ascii_uppercase()];
    }
    let mut out = Vec::new();
    go(
        &body.chars().collect::<Vec<_>>(),
        0,
        &mut String::new(),
        0,
        &mut out,
    );
    crate::sortc::slice_by_key(&mut out, |x| x.0);
    out.into_iter().map(|x| x.1).collect()
}

fn pol_of(z: i8) -> i64 {
    i64::from(z.signum())
}

/// What the typed text says around the formula.
struct Parts {
    adduct: Option<&'static str>,
    /// An adduct written freely (`[2M+K]+`, `[M+3H]3+`, `[M6C13+H]+`), outside the catalogue.
    free: Option<Adduct>,
    /// The signed charge of a formula that is already an ion (`C8H11N4O2+`, `[C8H12N4O2]2+`).
    charge: i8,
    offset: Option<f64>,
    guessed: bool,
}

/// The m/z of an ion of the catalogue: `(k * M + shift) / |z|`.
fn ion_of(m: f64, adduct: &str) -> Option<(f64, i64)> {
    ion_terms(adduct)
        .map(|(k, shift, z)| ((f64::from(k) * m + shift) / f64::from(z.abs()), pol_of(z)))
}

/// The elements of organic molecules: a formula of these alone takes a proton.
const ORGANIC: [&str; 13] = [
    "H", "C", "N", "O", "F", "P", "S", "Cl", "Br", "I", "Si", "B", "Se",
];

/// The adduct of a neutral formula by the polarity (0 = none): in positive mode an element beyond the organic ones (a metal) forms the ion itself.
fn default_adduct(f: &crate::elements::Formula, pol: i32) -> Option<&'static str> {
    match pol.signum() {
        1 if f.iter().any(|(e, _)| !ORGANIC.contains(&e.as_str())) => Some("[M]+"),
        1 => Some("[M+H]+"),
        -1 => Some("[M-H]-"),
        _ => None,
    }
}

/// One reading of a parsed formula; `Err` carries an m/z below 1 (no ion has it).
fn reading(
    f: &crate::elements::Formula,
    name: &str,
    p: &Parts,
    ctx: &Ctx,
    rank: usize,
) -> Result<Reading, f64> {
    let m = mass(f);
    // the ion the text itself defines: an adduct of the catalogue or a charge sign; a bare shift moves the neutral mass
    let (mz, pol) = match (p.adduct.and_then(|a| ion_of(m, a)), &p.free, p.charge) {
        (Some((z, pol)), ..) => (Some(z), pol),
        (None, Some(a), _) => (Some(a.mz(m)), pol_of(a.z)),
        (None, None, 0) => (p.offset.map(|_| m), 0),
        (None, None, c) => (Some(ion_of_charge(m, c)), pol_of(c)),
    };
    let mz = mz.map(|z| z + p.offset.unwrap_or(0.0));
    if let Some(z) = mz.filter(|z| *z < super::numeric::MZ_MIN) {
        return Err(z);
    }
    let bare = p.adduct.is_none() && p.free.is_none() && p.charge == 0;
    let dflt = default_adduct(f, ctx.pol).filter(|_| bare);
    let dmz = dflt.and_then(|a| ion_of(m, a)).map(|x| x.0);
    let bonus = if p.adduct.is_some() || p.free.is_some() {
        20
    } else if p.charge != 0 {
        15
    } else {
        0
    };
    let score = if p.guessed { 50 - 5 * rank as u32 } else { 70 } + bonus;
    let null = crate::json::Value::Null;
    let body = Obj::new()
        .put("formula", text(name))
        .n("neutral_da", round(m, 4))
        .put(
            "adduct",
            p.adduct
                .map(str::to_string)
                .or(p.free.as_ref().map(|a| a.label.clone()))
                .map_or(null.clone(), |a| text(&a)),
        )
        .put("polarity", int(pol))
        .put("mz", opt(mz.map(|z| round(z, 4))))
        .put("offset_da", opt(p.offset))
        .put("default_adduct", dflt.map_or(null, text))
        .put("default_mz", opt(dmz.map(|z| round(z, 4))))
        .b("case_guessed", p.guessed);
    Ok(Reading {
        kind: "formula",
        score,
        body,
    })
}

/// The formula of a text and what it says around it: a catalogue adduct, else a free adduct or a charge in brackets (FORMULA-GRAMMAR).
fn split_ion(core: &str) -> (String, Option<&'static str>, Option<Adduct>, Option<i8>) {
    let (mut head, adduct) = adduct_in(core);
    let (mut free, mut bracket_charge) = (None, None);
    if adduct.is_none() {
        let flat: String = core.split_whitespace().collect();
        if let Some((h, a)) = grammar::split_adduct(&flat) {
            (head, free) = (h, Some(a));
        } else if let Some((f, z)) = grammar::bracketed(&flat) {
            (head, bracket_charge) = (f, Some(z));
        }
    }
    (head, adduct, free, bracket_charge)
}

/// Pushes the readings of `typed` as a formula; a text that is formula-shaped but unreadable pushes its failure.
pub(super) fn read(typed: &str, ctx: &Ctx, out: &mut Vec<Reading>, fails: &mut Vec<Fail>) {
    let t = plain_counts(typed.trim()).replace('−', "-");
    let ok_chars = t
        .chars()
        .all(|c| c.is_ascii_alphanumeric() || c.is_whitespace() || "()[]+-.,·*".contains(c));
    if !t.starts_with(|c: char| c.is_ascii_alphabetic() || c == '(' || c == '[')
        || !ok_chars
        || t.to_ascii_lowercase().starts_with("inchi")
    {
        return;
    }
    let squeezed: String = t.split_whitespace().collect();
    let (core, offset) = match split_offset(&t) {
        Ok(x) => x,
        Err(_) if adduct_in(&squeezed).1.is_some() => (squeezed.clone(), None),
        Err(e) => return fails.push(Fail::from_error(&e, typed)),
    };
    let (head, adduct, free, bracket_charge) = split_ion(&core);
    let (body, charge) = match (adduct, head.strip_suffix('+'), head.strip_suffix('-')) {
        _ if bracket_charge.is_some() => (head.clone(), bracket_charge.unwrap_or(0)),
        _ if free.is_some() => (head.clone(), 0),
        (None, Some(b), _) => (b.to_string(), 1i8),
        (None, _, Some(b)) => (b.to_string(), -1i8),
        _ => (head.clone(), 0),
    };
    let guessed = !body.is_empty() && !body.chars().any(|c| c.is_ascii_uppercase());
    let alts = if guessed {
        lower_alts(&body)
    } else {
        vec![body.clone()]
    };
    let parts = Parts {
        adduct,
        free,
        charge,
        offset,
        guessed,
    };
    let (mut seen, mut first_err) = (Vec::<String>::new(), None);
    for alt in &alts {
        if seen.len() >= MAX_ALTS {
            break;
        }
        let f = match parse_formula_any(alt) {
            Ok(f) => f,
            Err(e) => {
                first_err.get_or_insert(e);
                continue;
            }
        };
        let name = fmt(&f);
        if seen.contains(&name) {
            continue;
        }
        match reading(&f, &name, &parts, ctx, seen.len()) {
            Ok(r) => out.push(r),
            Err(z) => {
                fails.push(
                    Fail::span("err.read.mzLow", 0, typed.chars().count()).with("mz", round(z, 4)),
                );
                continue;
            }
        }
        seen.push(name);
    }
    if seen.is_empty()
        && let Some(e) = first_err
    {
        // a plain lower-case word is not a formula that failed: it stays unreadable
        if t.chars()
            .any(|c| c.is_ascii_digit() || c.is_ascii_uppercase())
        {
            fails.push(Fail::from_error(&e, typed));
        }
    }
}
