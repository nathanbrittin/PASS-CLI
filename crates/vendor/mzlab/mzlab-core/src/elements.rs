//! Monoisotopic masses, formulas and adducts: the rules of `mzlab/chem/elements.py` (same masses, same reading of lower case, same
//! rounding). Errors carry the i18n keys that Python's `UserError` carries.

use crate::error::{Error, Result};
use crate::json::{round, Out};
use crate::nominal::nominal_mass;

mod half_up;
pub use half_up::round_half_up;

pub const MASS: [(&str, f64); 17] = [
    ("H", 1.00782503223),
    ("C", 12.0),
    ("N", 14.00307400443),
    ("O", 15.99491461957),
    ("F", 18.99840316273),
    ("P", 30.97376199842),
    ("S", 31.9720711744),
    ("Cl", 34.968852682),
    ("Br", 78.9183376),
    ("I", 126.9044719),
    ("Na", 22.989769282),
    ("K", 38.9637064),
    ("Si", 27.9769265350),
    ("Se", 79.9165218),
    // 64Zn and 55Mn (the most abundant isotopes; NIST values, within 50 ppb of the Attributio table).
    ("Zn", 63.9291422),
    ("Mn", 54.9380451),
    // Deuterium (2H), so that «+D» / «+2D» read as a delta.
    ("D", 2.01410177812),
];
pub const ELECTRON: f64 = 0.000548579909;
/// Proton mass (CODATA); the neutral-to-ion shift of `[M+H]+` is this, not H.
pub const PROTON: f64 = 1.00727646688;
/// Proton mass rounded to 6 decimals: the value the Python reference and the pinned goldens use.
pub const PROTON_6DP: f64 = 1.007276;
/// Mass step of one 13C isotopologue (13C - 12C, rounded to 6 decimals).
pub const C13_STEP: f64 = 1.003355;
const COMMON2: [&str; 16] = [
    "Cl", "Br", "Si", "Na", "Se", "Li", "Mg", "Ca", "Al", "Fe", "Zn", "Cu", "Mn", "As", "Hg", "Cd",
];

pub fn mass_of(el: &str) -> Option<f64> {
    if let Some(i) = el.find(|c: char| !c.is_ascii_digit()).filter(|i| *i > 0) {
        return isotope_mass(el[..i].parse().ok()?, &el[i..]);
    }
    MASS.iter().find(|(e, _)| *e == el).map(|(_, m)| *m)
}

/// Mass of an isotope written «13C», from the nuclide table.
fn isotope_mass(a: u32, el: &str) -> Option<f64> {
    nuclide(el, Some(u16::try_from(a).ok()?)).map(|(_, m)| m)
}

/// Ion m/z = neutral mass + shift; the order is the one of `ADDUCT_SHIFT`.
pub fn adducts() -> [(&'static str, f64); 7] {
    let (h, n, o, c) = (
        mass_of("H").unwrap(),
        mass_of("N").unwrap(),
        mass_of("O").unwrap(),
        mass_of("C").unwrap(),
    );
    [
        ("[M+H]+", h - ELECTRON),
        ("[M+NH4]+", n + 4.0 * h - ELECTRON),
        ("[M+Na]+", mass_of("Na").unwrap() - ELECTRON),
        ("[M+K]+", mass_of("K").unwrap() - ELECTRON),
        ("[M-H]-", -h + ELECTRON),
        ("[M+Cl]-", mass_of("Cl").unwrap() + ELECTRON),
        ("[M+HCOO]-", c + h + 2.0 * o + ELECTRON),
    ]
}

/// A parsed formula: element and count, in the order they were first written (the sums run in that order, as Python's dict does).
pub type Formula = Vec<(String, u64)>;

pub(crate) fn add(f: &mut Formula, el: &str, n: u64) {
    match f.iter_mut().find(|(e, _)| e == el) {
        Some(x) => x.1 = x.1.saturating_add(n),
        None => f.push((el.to_string(), n)),
    }
}

/// Two letters that are one element: `Co` is cobalt, never C + O, also where the reader then refuses cobalt.
fn is_symbol(e: &str) -> bool {
    mass_of(e).is_some() || nuclide(e, None).is_some()
}

/// Fix the capitals of a formula typed in lower case ('c9h10cl2n2o' -> 'C9H10Cl2N2O').
pub fn normalize_formula(s: &str) -> String {
    normalize_with(s, &is_symbol)
}

/// `normalize_formula` with another test for "these two letters are one element" (`formula_any`).
pub(crate) fn normalize_with(s: &str, known: &dyn Fn(&str) -> bool) -> String {
    let s = plain_counts(s);
    let c: Vec<char> = s.chars().filter(|c| !c.is_whitespace()).collect();
    let mut out = String::new();
    let mut i = 0;
    while i < c.len() {
        let (ch, nx) = (c[i], c.get(i + 1).copied());
        let pair = |a: char, b: char| format!("{a}{b}");
        if !ch.is_alphabetic() {
            out.push(ch);
            i += 1;
        } else if let (true, Some(n)) = (ch.is_uppercase(), nx) {
            if n.is_lowercase() && known(&pair(ch, n)) {
                out.push(ch);
                out.push(n);
                i += 2;
            } else {
                out.push(ch);
                i += 1;
            }
        } else if let (true, Some(n)) = (ch.is_lowercase(), nx) {
            let up: String = ch.to_uppercase().collect();
            if n.is_lowercase() && COMMON2.contains(&format!("{up}{n}").as_str()) {
                out.push_str(&up);
                out.push(n);
                i += 2;
            } else {
                out.push_str(&up);
                i += 1;
            }
        } else {
            out.extend(ch.to_uppercase());
            i += 1;
        }
    }
    out
}

fn num_at(c: &[char], i: &mut usize, formula: &str) -> Result<Option<u64>> {
    let a = *i;
    while *i < c.len() && c[*i].is_ascii_digit() {
        *i += 1;
    }
    if *i == a {
        return Ok(None);
    }
    let bad = || Error::new("err.formula.unreadable").with("formula", formula);
    let n: u64 = c[a..*i]
        .iter()
        .collect::<String>()
        .parse()
        .map_err(|_| bad())?;
    (n <= u64::MAX / 4).then_some(Some(n)).ok_or_else(bad)
}

use crate::formula_any::grammar;
pub use crate::formula_any::{parse_formula_lenient, plain_counts};

/// A term of a delta: `parse_formula`, plus «2D» -> D2 (a count before deuterium only; «2O» stays unreadable, as in the Python reference).
pub fn parse_term(s: &str) -> Result<Formula> {
    let d = s.bytes().take_while(u8::is_ascii_digit).count();
    if d == 0 || &s[d..] != "D" {
        return parse_formula(s);
    }
    let k: u64 = s[..d]
        .parse()
        .map_err(|_| Error::new("err.formula.unreadable").with("formula", s))?;
    Ok(vec![("D".to_string(), k)])
}

/// 'C15H12N2O' -> [("C",15),("H",12),("N",2),("O",1)]. Parentheses are allowed: 'C(OH)2'.
pub fn parse_formula(s: &str) -> Result<Formula> {
    parse_with(s, &|e| mass_of(e).is_some())
}

pub(crate) fn parse_with(s: &str, known: &dyn Fn(&str) -> bool) -> Result<Formula> {
    let s = normalize_with(s, &is_symbol);
    if s.is_empty() {
        return Err(Error::new("err.formula.empty"));
    }
    if let Some(r) = grammar::hydrate(&s, known).or_else(|| grammar::repeat(&s, known)) {
        return r;
    }
    let c: Vec<char> = s.chars().collect();
    let unreadable = || Error::new("err.formula.unreadable").with("formula", &s);
    let (mut stack, mut i): (Vec<Formula>, usize) = (vec![vec![]], 0);
    // a group still open at the end is closed there (`(ZnO` = ZnO, `Ca(OH` = Ca(OH)): the text is being typed
    while i < c.len() || stack.len() > 1 {
        let ch = c.get(i).copied().unwrap_or(')');
        if ch.is_ascii_uppercase() {
            let mut el = c[i].to_string();
            i += 1;
            if i < c.len() && c[i].is_ascii_lowercase() {
                el.push(c[i]);
                i += 1;
            }
            let n = num_at(&c, &mut i, &s)?.unwrap_or(1);
            if el == "Ac" && known(&el) {
                grammar::acetyl(&mut stack, n);
                continue;
            }
            if !known(&el) {
                return Err(Error::new("err.formula.element")
                    .with("element", el)
                    .with("formula", &s));
            }
            add(stack.last_mut().unwrap(), &el, n);
        } else if ch == '['
            && let Some((el, n)) = grammar::isotope_at(&c, &mut i)
        {
            add(stack.last_mut().unwrap(), &el, n);
        } else if ch == '(' {
            stack.push(vec![]);
            i += 1;
        } else if ch == ')' {
            i += 1;
            let k = num_at(&c, &mut i, &s)?.unwrap_or(1);
            if stack.len() < 2 {
                return Err(Error::new("err.formula.parens").with("formula", &s));
            }
            for (el, n) in stack.pop().unwrap() {
                let prod = n
                    .checked_mul(k)
                    .filter(|&v| v <= u64::MAX / 4)
                    .ok_or_else(unreadable)?;
                add(stack.last_mut().unwrap(), &el, prod);
            }
        } else {
            return Err(unreadable());
        }
    }
    if stack[0].is_empty() {
        return Err(unreadable());
    }
    Ok(stack.pop().unwrap())
}

pub fn mass(f: &Formula) -> f64 {
    crate::pysum::pysum(
        f.iter()
            .map(|(e, n)| crate::formula_any::mono_any(e).unwrap_or(0.0) * *n as f64),
    )
}

/// Hill order: C, H, then alphabetical.
pub fn fmt(f: &Formula) -> String {
    let get = |e: &str| f.iter().find(|(x, _)| x == e).map(|(_, n)| *n);
    let mut order: Vec<&str> = ["C", "H"]
        .into_iter()
        .filter(|e| get(e).is_some())
        .collect();
    let mut rest: Vec<&str> = f
        .iter()
        .map(|(e, _)| e.as_str())
        .filter(|e| *e != "C" && *e != "H")
        .collect();
    crate::sortc::ord(&mut rest);
    order.extend(rest);
    order
        .into_iter()
        .filter_map(|e| {
            get(e).filter(|n| *n != 0).map(|n| {
                // an isotope is written in brackets so that the text reads back («[13C]6», not «13C6»)
                let e = if e.starts_with(|c: char| c.is_ascii_digit()) {
                    format!("[{e}]")
                } else {
                    e.to_string()
                };
                if n != 1 {
                    format!("{e}{n}")
                } else {
                    e
                }
            })
        })
        .collect()
}

pub fn ion_mz(neutral: f64, adduct: &str) -> Option<f64> {
    let adduct = &*plain_counts(adduct);
    let hit = adducts().into_iter().find(|(a, _)| *a == adduct);
    hit.map(|(_, s)| neutral + s)
        .or_else(|| crate::adduct_table::bare_ion_mz(neutral, adduct))
}

/// The adduct name that asks for no adduct: the text typed is already the ion, nothing is added to it.
pub const NO_ADDUCT: &str = "none";

/// The adduct written inside the text of an ion (`C14H13F4N3O4S+H`, `C9H10Cl2N2O [M+Na]+`, `C9H8O4-H`): the formula without it and the adduct of the table, if any.
pub(crate) fn embedded_adduct(text: &str) -> (String, Option<&'static str>) {
    let t: String = plain_counts(text).split_whitespace().collect();
    let names: Vec<&'static str> = adducts().iter().map(|(a, _)| *a).collect();
    if let Some(i) = t.find("[M")
        && let Some(a) = names.iter().find(|a| t[i..] == ***a)
    {
        return (t[..i].to_string(), Some(*a));
    }
    if let Some(i) = t.rfind(['+', '-']) {
        let (head, tail) = (&t[..i], &t[i..]);
        let hit = names.iter().find(|a| {
            a.strip_prefix("[M")
                .and_then(|r| r.rfind(']').map(|j| &r[..j]))
                == Some(tail)
        });
        if let (Some(a), false) = (hit, head.is_empty()) {
            return (head.to_string(), Some(*a));
        }
    }
    (t, None)
}

/// The m/z and the polarity of an ion written as text: a neutral formula with its adduct (`C8H10N4O2+H`, `C9H10Cl2N2O [M+Na]+`) or the formula of the ion with its charge sign (`C8H11N4O2+`, `C7H5O2-`).
/// A formula with neither is refused (`err.formula.noIon`): the charge decides the mass of an electron.
pub fn ion_text_mz(text: &str) -> Result<(f64, i8)> {
    ion_text_mz_old(text).or_else(|e| crate::formula_any::grammar::ion_mz(text).unwrap_or(Err(e)))
}

fn ion_text_mz_old(text: &str) -> Result<(f64, i8)> {
    let (head, adduct) = embedded_adduct(text);
    if let Some(a) = adduct {
        let mz = ion_mz(mass(&parse_formula(&head)?), a).expect("an adduct of the table");
        return Ok((mz, if a.ends_with('-') { -1 } else { 1 }));
    }
    let t = head.trim();
    if let Some(f) = t.strip_suffix('+') {
        Ok((mass(&parse_formula(f)?) - ELECTRON, 1))
    } else if let Some(f) = t.strip_suffix('-') {
        Ok((mass(&parse_formula(f)?) + ELECTRON, -1))
    } else {
        Err(Error::new("err.formula.noIon").with("formula", t))
    }
}

/// A signed number closing the text of an ion (`288.2+16`, `C9H8O4-18`, `C9H8O4+Na+16`): the text without it and the shift in Da, a literal shift of the m/z
/// (`+16` is 16.000, not the mass of an oxygen). No shift if the text ends in a sign or in letters (`+H`, `[M+H]+`); a sign followed by a number that
/// does not read as one (`+1.2.3`, `+16x`) is `err.formula.offset`.
pub fn split_offset(text: &str) -> Result<(String, Option<f64>)> {
    let t: String = text.split_whitespace().collect();
    let Some(i) = t.rfind(['+', '-']).filter(|&i| i > 0) else {
        return Ok((t, None));
    };
    let tail = &t[i + 1..];
    if !tail.starts_with(|c: char| c.is_ascii_digit() || c == '.' || c == ',') {
        return Ok((t, None));
    }
    let bad = || Error::new("err.formula.offset").with("offset", &t[i..]);
    let digits = tail.replace(',', ".");
    let v: f64 = digits.parse().map_err(|_| bad())?;
    if !digits.chars().all(|c| c.is_ascii_digit() || c == '.') || !v.is_finite() {
        return Err(bad());
    }
    Ok((
        t[..i].to_string(),
        Some(if t[i..].starts_with('-') { -v } else { v }),
    ))
}

/// Lowest m/z a shifted text may give: below it no ion exists (H+ is 1.007), so the text was not a shift, and a lone hydrogen has no `[M-H]-`.
const MZ_MIN: f64 = 1.0;
fn real_ion(z: f64) -> Result<f64> {
    let low = || Error::new("err.formula.mzLow").with("mz", round(z, 4));
    (z >= MZ_MIN).then_some(z).ok_or_else(low)
}

/// The answer for a bare m/z with a shift (`288.2+16`): nothing to resolve, so no formula. Two numbers whose second is the larger
/// (`250.8-251.5`) are a range of m/z, lower edge first: as a shift they would give a negative m/z, so the answer is the range itself.
fn shifted_mz(text: &str, d: f64) -> Result<String> {
    let base: f64 = text
        .replace(',', ".")
        .parse()
        .map_err(|_| Error::new("err.formula.unreadable").with("formula", text))?;
    if d < 0.0 && -d > base && base >= MZ_MIN {
        let mut o = Out::default();
        o.raw("{\"schema\":\"ion_mz/1\",\"formula\":\"\",\"range\":[")
            .num(round(base, 5))
            .raw(",")
            .num(round(-d, 5))
            .raw("]}");
        return Ok(o.0);
    }
    let z = real_ion(base + d)?;
    let mut o = Out::default();
    o.raw("{\"schema\":\"ion_mz/1\",\"formula\":\"\",\"offset_da\":")
        .num(d)
        .raw(",\"adduct\":\"\",\"mz\":")
        .num(round(z, 4))
        .raw(",\"mz5\":")
        .num(round(z, 5))
        .raw(",\"mz1\":")
        .num(round_half_up(z, 1))
        .raw(",\"nominal\":")
        .int(round_half_up(z, 0) as i64)
        .raw("}");
    Ok(o.0)
}

/// `/api/formula`: neutral mass and ion m/z of every adduct, exact, at 1 decimal and nominal. With the adduct `none` the text is an ion: an adduct written in it (`+H`, `[M+H]+`) is the one used, otherwise the mass of the formula is the m/z.
/// `formula_mz`, then the new notations (`[2M+Na]+`, `[C8H11N4O2]+`) when it could not read the text. A function of its own so that the small `.wasm`
/// modules that call `formula_mz` (the search box) do not carry the grammar of the ions.
pub fn formula_mz_ext(formula: &str, adduct: Option<&str>) -> Result<String> {
    let r = formula_mz(formula, adduct);
    match (&r, adduct) {
        (Err(_), Some(NO_ADDUCT)) => {
            let (f, offset) = split_offset(formula)?;
            crate::formula_any::grammar::formula_mz_json(&f, offset).unwrap_or(r)
        }
        _ => r,
    }
}

pub fn formula_mz(formula: &str, adduct: Option<&str>) -> Result<String> {
    let (formula, offset) = split_offset(formula)?;
    let formula = formula.as_str();
    let numeric = !formula.is_empty()
        && formula
            .chars()
            .all(|c| c.is_ascii_digit() || c == '.' || c == ',');
    if let (true, Some(d)) = (numeric, offset) {
        return shifted_mz(formula, d);
    }
    let (text, inner) = if adduct == Some(NO_ADDUCT) {
        let (t, a) = embedded_adduct(formula);
        (t, a)
    } else {
        (formula.to_string(), None)
    };
    // an unreadable head keeps the text and the shift in the error: the page may read the head as a name of the contaminant lists
    let f = crate::formula_any::parse_formula_any(&text).map_err(|e| match offset {
        Some(d) => e.with("head", &text).with("offset", d),
        None => e,
    })?;
    let m = mass(&f);
    let nom = nominal_mass(&f);
    offset.map(|d| real_ion(m + d)).transpose()?;
    let mut o = Out::default();
    o.raw("{\"schema\":\"ion_mz/1\",\"formula\":")
        .str(&fmt(&f))
        .raw(",\"neutral_da\":")
        .num(round(m, 4))
        .raw(",\"nominal_neutral\":")
        .int(nom as i64)
        .raw(",\"neutral0\":")
        .int(round_half_up(m, 0) as i64)
        .raw(",\"adducts\":{");
    // `nominal` of an ion = the nominal mass plus the same shift as the exact one; `mz0` = the exact m/z rounded to an integer (the old `nominal`)
    let row = |o: &mut Out, z: f64, shift: f64| {
        o.raw("\"mz\":")
            .num(round(z, 4))
            .raw(",\"mz5\":")
            .num(round(z, 5))
            .raw(",\"mz1\":")
            .num(round_half_up(z, 1))
            .raw(",\"nominal\":")
            .int(round_half_up(nom + shift, 0) as i64)
            .raw(",\"mz0\":")
            .int(round_half_up(z, 0) as i64);
    };
    let real = adducts().into_iter().filter(|(_, s)| m + s >= MZ_MIN);
    for (i, (a, s)) in real.enumerate() {
        o.raw(if i > 0 { "," } else { "" }).str(a).raw(":{");
        row(&mut o, m + s, s);
        o.raw("}");
    }
    o.raw("}");
    if adduct == Some(NO_ADDUCT) {
        o.raw(",\"adduct\":").str(inner.unwrap_or("")).raw(",");
        let z = real_ion(inner.and_then(|a| ion_mz(m, a)).unwrap_or(m) + offset.unwrap_or(0.0))?;
        row(&mut o, z, z - m);
    } else if let Some(a) = adduct {
        let z = ion_mz(m, a).ok_or_else(|| Error::new("err.adduct.unknown").with("adduct", a))?;
        o.raw(",\"adduct\":").str(&plain_counts(a)).raw(",");
        let z = real_ion(z + offset.unwrap_or(0.0))?;
        row(&mut o, z, z - m);
    }
    if let Some(d) = offset {
        o.raw(",\"offset_da\":").num(d);
    }
    o.raw("}");
    Ok(o.0)
}

/// Mass number and exact mass of a nuclide of `el` (`None` = its monoisotopic isotope), from the generated table `nuclidi`; `D` and `T` are
/// hydrogen 2 and 3. `None` for a symbol outside the table or a mass number it does not list.
pub fn nuclide(el: &str, a: Option<u16>) -> Option<(u16, f64)> {
    let (el, a) = match el {
        "D" => ("H", Some(a.unwrap_or(2))),
        "T" => ("H", Some(a.unwrap_or(3))),
        _ => (el, a),
    };
    let (_, mono, a0, d) = crate::nuclides::NUCLIDES.iter().find(|(e, ..)| *e == el)?;
    let a = a.unwrap_or(*mono);
    let off = d.get(a.checked_sub(*a0)? as usize)?;
    Some((a, a as f64 + *off as f64 * 1e-9))
}
