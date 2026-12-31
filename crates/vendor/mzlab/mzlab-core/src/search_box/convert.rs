//! The conversions of a lab typed in the search box: concentrations between mass and molar units (the molar mass comes from a formula or from
//! a name of the catalogue, average mass, shown in the row), a dilution with its volumes (C1·V1 = C2·V2, also in steps), the linear velocity of a
//! flow in a column, and a small set of time and mass units. No general unit engine. Every row copies its value and names its rule.

use super::calc::{row, Tok};
use super::row::{fixed, short, sig};
use super::{Answer, Req};
use crate::elements::{parse_formula, Formula};
use crate::error::Result;
use crate::formula_any::{mono_any, parse_formula_any};

#[derive(Clone, Copy, PartialEq)]
enum Dim {
    Mass,
    Molar,
    Time,
    Weight,
}

/// `(unit, dimension, factor to g/L | mol/L | s | Da)`; the units are written with `u` for the micro sign. The ppm/ppb family and mg/kg
/// assume water (1 kg/L); `ppt` is ambiguous and handled apart.
const UNITS: &[(&str, Dim, f64)] = &[
    ("g/L", Dim::Mass, 1.0),
    ("mg/mL", Dim::Mass, 1.0),
    ("ug/mL", Dim::Mass, 1e-3),
    ("mg/L", Dim::Mass, 1e-3),
    ("ng/uL", Dim::Mass, 1e-3),
    ("ug/L", Dim::Mass, 1e-6),
    ("ng/mL", Dim::Mass, 1e-6),
    ("pg/uL", Dim::Mass, 1e-6),
    ("ng/L", Dim::Mass, 1e-9),
    ("pg/mL", Dim::Mass, 1e-9),
    ("ppm", Dim::Mass, 1e-3),
    ("ppb", Dim::Mass, 1e-6),
    ("mg/kg", Dim::Mass, 1e-3),
    ("ug/kg", Dim::Mass, 1e-6),
    ("ng/g", Dim::Mass, 1e-6),
    ("M", Dim::Molar, 1.0),
    ("mM", Dim::Molar, 1e-3),
    ("uM", Dim::Molar, 1e-6),
    ("nM", Dim::Molar, 1e-9),
    ("pM", Dim::Molar, 1e-12),
    ("fM", Dim::Molar, 1e-15),
    ("mol/L", Dim::Molar, 1.0),
    ("mmol/L", Dim::Molar, 1e-3),
    ("umol/L", Dim::Molar, 1e-6),
    ("nmol/L", Dim::Molar, 1e-9),
    ("pmol/L", Dim::Molar, 1e-12),
    ("pmol/uL", Dim::Molar, 1e-6),
    ("fmol/uL", Dim::Molar, 1e-9),
    ("nmol/uL", Dim::Molar, 1e-3),
    ("pmol/mL", Dim::Molar, 1e-9),
    ("nmol/mL", Dim::Molar, 1e-6),
    ("umol/mL", Dim::Molar, 1e-3),
    ("fmol/mL", Dim::Molar, 1e-12),
    ("ms", Dim::Time, 1e-3),
    ("s", Dim::Time, 1.0),
    ("min", Dim::Time, 60.0),
    ("h", Dim::Time, 3600.0),
    ("mDa", Dim::Weight, 1e-3),
    ("Da", Dim::Weight, 1.0),
    ("kDa", Dim::Weight, 1e3),
    ("ppt", Dim::Mass, 1e-9),
    ("ppt", Dim::Mass, 1.0),
    ("mol/mL", Dim::Molar, 1e3),
    ("mmol/mL", Dim::Molar, 1.0),
    ("mg/dL", Dim::Mass, 1e-2),
    ("g/dL", Dim::Mass, 10.0),
    ("ug/dL", Dim::Mass, 1e-5),
    ("g/mL", Dim::Mass, 1e3),
    ("kg/L", Dim::Mass, 1e3),
    ("ug/uL", Dim::Mass, 1.0),
    ("mg/uL", Dim::Mass, 1e3),
    ("umol/uL", Dim::Molar, 1.0),
    ("mmol/uL", Dim::Molar, 1e3),
];

/// The typed unit as the table writes it: micro signs as `u`, the liter as `L` or `mL`/`uL`.
fn norm(t: &str) -> String {
    let t = t.replace(['µ', 'μ'], "u");
    match t.split_once('/') {
        Some((a, b)) => {
            let b = match b {
                "l" => "L",
                "ml" => "mL",
                "ul" => "uL",
                "dl" => "dL",
                x => x,
            };
            format!("{a}/{b}")
        }
        None => t,
    }
}

/// The readings of a unit (`ppt` has two: parts per trillion and per thousand).
fn readings(t: &str) -> Vec<(Dim, f64)> {
    let n = norm(t);
    UNITS
        .iter()
        .filter(|u| u.0 == n)
        .map(|u| (u.1, u.2))
        .collect()
}

/// Water is assumed for the parts-per and per-weight units.
fn water(t: &str) -> bool {
    ["ppm", "ppb", "ppt", "mg/kg", "ug/kg", "ng/g"].contains(&norm(t).as_str())
}

/// The average molar mass of a formula (abundance-weighted mean of the isotopes; the monoisotopic mass for an element without a table).
fn molar_mass(f: &Formula) -> f64 {
    f.iter()
        .map(|(el, n)| {
            let avg = crate::isoscore::isotopes_of(el).and_then(|iso| {
                let tot: f64 = iso.iter().map(|x| x.1).sum();
                (tot > 0.0).then(|| iso.iter().map(|x| x.0 * x.1).sum::<f64>() / tot)
            });
            avg.or_else(|| mono_any(el)).unwrap_or(0.0) * *n as f64
        })
        .sum()
}

/// The rows of the catalogue CSV (`;` separated) as `[name, synonyms joined by |, molecular_formula, adducts joined by |]`, until `each` answers
/// true. A small reader of its own: the full molecule reader would grow the module of the search box.
pub(super) fn catalogue_rows<'a>(csv: &'a str, each: &mut dyn FnMut([&'a str; 4]) -> bool) {
    let mut lines = csv.lines();
    let head = lines.next().unwrap_or("").trim_start_matches('\u{feff}');
    let at = ["name", "synonyms", "molecular_formula", "adducts"]
        .map(|n| head.split(';').position(|h| h.trim() == n));
    for l in lines {
        let c: Vec<&str> = l.split(';').collect();
        if each(at.map(|i| i.and_then(|i| c.get(i)).map_or("", |x| x.trim()))) {
            return;
        }
    }
}

/// The formula of a name of the catalogue: name or synonym, accents and case ignored.
fn catalogue_formula(csv: &str, key: &str) -> Option<String> {
    let mut found = None;
    catalogue_rows(csv, &mut |[name, synonyms, formula, _]| {
        let is = |x: &str| crate::molecules::fold(x) == key;
        let hit = is(name) || synonyms.split('|').any(is);
        if hit && !formula.is_empty() {
            found = Some(formula.to_string());
        }
        hit
    });
    found
}

/// The formula a person typed. Metals are read only in a text spelled as a formula: «Diclofenac» is a name, not Di + Cl + O + Fe + Na + C.
pub(super) fn typed_formula(text: &str) -> Option<Formula> {
    if !text.starts_with(|c: char| c.is_ascii_uppercase()) {
        return None;
    }
    let word = (text.as_bytes().windows(2)).any(|w| w.iter().all(u8::is_ascii_lowercase));
    match parse_formula(text) {
        Err(_) if !word => parse_formula_any(text).ok(),
        f => f.ok(),
    }
}

/// The compound of the text: a formula, or a name of the catalogue. `None` = not found.
fn compound(q: &Req, text: &str) -> Option<(String, f64)> {
    if let Some(f) = typed_formula(text) {
        return Some((text.to_string(), molar_mass(&f)));
    }
    let fm = catalogue_formula(q.catalogue?, &crate::molecules::fold(text))?;
    let f = parse_formula_any(&fm).ok()?;
    Some((fm, molar_mass(&f)))
}

/// The rule key of a conversion: with or without a molar mass, with or without the water assumption, or the reading of `ppt`.
fn rule_key(mw: bool, water: bool, ppt: Option<bool>) -> String {
    let k = match (mw, ppt, water) {
        (true, Some(true), _) => "pal.calc.conv.mt",
        (true, Some(false), _) => "pal.calc.conv.mk",
        (true, None, true) => "pal.calc.conv.mw",
        (true, None, false) => "pal.calc.conv.m",
        (false, Some(true), _) => "pal.calc.conv.rt",
        (false, Some(false), _) => "pal.calc.conv.rk",
        (false, None, true) => "pal.calc.conv.rw",
        (false, None, false) => "pal.calc.conv.r",
    };
    k.to_string()
}

#[inline(never)]
/// The compound name between the two units, cut from the text: «1,3,7-trimethylxanthine» holds numbers.
fn cut_name(text: &str, from: &str, sep: &str, to: &str) -> String {
    let head = text.trim().strip_suffix(to).map_or("", str::trim_end);
    let head = head.strip_suffix(sep).map_or("", str::trim_end);
    head.find(from)
        .map_or("", |i| head[i + from.len()..].trim())
        .to_string()
}

/// One conversion row; the copy text is the value with its target unit.
fn conv_row(v: f64, from: &str, to: &str, val: &str, mw: &str, what: &str, key: &str) -> String {
    let copy = format!("{val} {to}");
    row(
        "pal.calc.conv",
        &[
            ("v", &short(v)),
            ("from", from),
            ("r", val),
            ("to", to),
            ("mw", mw),
            ("what", what),
        ],
        key,
        &copy,
    )
}

fn conversion(q: &Req, t: &[Tok], out: &mut Answer) -> Result<bool> {
    use Tok::{Num, Word};
    let [Num(v, _), Word(from), mid @ .., Word(sep), Word(to)] = t else {
        return Ok(false);
    };
    if !["in", "to"].contains(&sep.to_ascii_lowercase().as_str()) {
        return Ok(false);
    }
    let (fr, tr) = (readings(from), readings(to));
    if fr.is_empty() || tr.is_empty() {
        return Ok(false);
    }
    let name = if mid.is_empty() {
        String::new()
    } else {
        cut_name(&q.text, from, sep, to)
    };
    let mut rows = Vec::new();
    for (i, &(fd, ff)) in fr.iter().enumerate() {
        for (j, &(td, tf)) in tr.iter().enumerate() {
            if fd != td
                && (fd == Dim::Time || fd == Dim::Weight || td == Dim::Time || td == Dim::Weight)
            {
                continue;
            }
            let ppt = |n: usize, w: &str| (norm(w) == "ppt").then_some(n == 0);
            let ppt_r = ppt(i, from).or(ppt(j, to));
            let r = if fd == td {
                v * ff / tf
            } else {
                if name.is_empty() {
                    continue;
                }
                if typed_formula(&name).is_none() && q.catalogue.is_none() {
                    out.needs.push("catalogue");
                    return Ok(true);
                }
                let Some((fm, mw)) = compound(q, &name) else {
                    let r = row(
                        "pal.calc.noname",
                        &[("name", &name)],
                        "pal.calc.noname.rule",
                        &name,
                    );
                    out.groups.push(("calc", "pal.res.calc", vec![r]));
                    return Ok(true);
                };
                let c = if fd == Dim::Mass {
                    v * ff / mw / tf
                } else {
                    v * ff * mw / tf
                };
                let (val, mws) = (sig(c, 3), sig(mw, 5));
                let key = rule_key(true, water(from) || water(to), ppt_r);
                rows.push(conv_row(*v, from, to, &val, &mws, &fm, &key));
                continue;
            };
            let val = sig(r, 3);
            let key = rule_key(false, water(from) || water(to), ppt_r);
            rows.push(conv_row(*v, from, to, &val, "", "", &key));
        }
    }
    if rows.is_empty() {
        return Ok(false);
    }
    out.groups.push(("calc", "pal.res.calc", rows));
    Ok(true)
}

/// The text of a volume in L, with the largest unit in which it rounds to 1 or more.
fn vol(l: f64) -> String {
    const UNITS: [(&str, f64); 4] = [("L", 1.0), ("mL", 1e3), ("µL", 1e6), ("nL", 1e9)];
    let (u, k) = UNITS
        .iter()
        .find(|(_, k)| (l * k).abs() >= 0.9995)
        .unwrap_or(&UNITS[3]);
    format!("{} {u}", sig(l * k, 3))
}

fn volume_l(v: f64, u: &str) -> Option<f64> {
    Some(
        v * match norm(u).as_str() {
            "L" | "l" => 1.0,
            "mL" | "ml" => 1e-3,
            "uL" | "ul" => 1e-6,
            "nL" | "nl" => 1e-9,
            _ => return None,
        },
    )
}

/// The `n`-th root of `x` > 1 by Newton's method (no `powf`: it would grow the `.wasm` of the search box).
fn root(x: f64, n: u32) -> f64 {
    let k = f64::from(n);
    let mut r = x;
    for _ in 0..200 {
        r = ((k - 1.0) * r + x / crate::powint::pow_int(r, n - 1)) / k;
    }
    r
}

/// «dilute 1 mg/mL to 10 ng/mL in 1 mL» (and «in 3 steps»): the volumes of stock and solvent.
#[inline(never)]
fn dilution(t: &[Tok], out: &mut Answer) -> bool {
    use Tok::{Num, Word};
    let [Word(d), Num(c1, _), Word(u1), Word(to), Num(c2, _), Word(u2), Word(inn), Num(v, _), Word(vu), rest @ ..] =
        t
    else {
        return false;
    };
    if !d.eq_ignore_ascii_case("dilute")
        || !to.eq_ignore_ascii_case("to")
        || !inn.eq_ignore_ascii_case("in")
    {
        return false;
    }
    let steps = match rest {
        [] => 1,
        [Word(i), Num(n, _), Word(s)]
            if i.eq_ignore_ascii_case("in")
                && s.to_ascii_lowercase().starts_with("step")
                && (2.0..=12.0).contains(n)
                && n.fract() == 0.0 =>
        {
            *n as u32
        }
        _ => return false,
    };
    let (a, b) = (readings(u1), readings(u2));
    let (Some(&(da, fa)), Some(&(db, fb)), Some(vl)) = (a.first(), b.first(), volume_l(*v, vu))
    else {
        return false;
    };
    if da != db || !matches!(da, Dim::Mass | Dim::Molar) || *c1 <= 0.0 || *c2 <= 0.0 {
        return false;
    }
    let f = c1 * fa / (c2 * fb);
    if f <= 1.0 {
        return false;
    }
    let (vs, vd, fs) = (vl / f, vl - vl / f, root(f, steps));
    let (stock, solv, fin) = (vol(vs), vol(vd), vol(vl));
    let fx = sig(f, 4);
    let mut rows = vec![row(
        "pal.calc.dil",
        &[
            ("stock", &stock),
            ("solvent", &solv),
            ("final", &fin),
            ("f", &fx),
        ],
        "pal.calc.dil.rule",
        &format!("{stock} + {solv}"),
    )];
    if steps > 1 {
        let (tt, dd, ff) = (vol(vl / fs), vol(vl - vl / fs), sig(fs, 4));
        rows.push(row(
            "pal.calc.serial",
            &[
                ("n", &steps.to_string()),
                ("f", &ff),
                ("take", &tt),
                ("solvent", &dd),
                ("final", &fin),
            ],
            "pal.calc.serial.rule",
            &format!("{tt} + {dd}"),
        ));
    }
    out.groups.push(("calc", "pal.res.calc", rows));
    true
}

/// «5 µL/min 2.1 mm»: the linear velocity of the flow in a tube of that inner diameter (an empty tube).
#[inline(never)]
fn velocity(t: &[Tok], out: &mut Answer) -> bool {
    use Tok::{Num, Word};
    let [Num(fl, _), Word(u), Num(id, _), Word(mm)] = t else {
        return false;
    };
    let Some((vu, per)) = norm(u)
        .split_once('/')
        .map(|(a, b)| (a.to_string(), b.to_string()))
    else {
        return false;
    };
    let Some(lit) = volume_l(*fl, &vu) else {
        return false;
    };
    if per != "min" || mm != "mm" || *id <= 0.0 || *fl <= 0.0 {
        return false;
    }
    let mm3 = lit * 1e6;
    let v = mm3 / (std::f64::consts::PI * (id / 2.0).powi(2));
    let (a, b) = (sig(v, 3), sig(v / 60.0, 3));
    out.groups.push((
        "calc",
        "pal.res.calc",
        vec![row(
            "pal.calc.vel",
            &[("v", &a), ("vs", &b), ("id", &fixed(*id, 2))],
            "pal.calc.vel.rule",
            &format!("{a} mm/min"),
        )],
    ));
    true
}

/// A conversion, a dilution or a velocity; `true` when the text was one.
#[inline(never)]
pub(super) fn answer(q: &Req, t: &[Tok], out: &mut Answer) -> Result<bool> {
    // «min to s» is a conversion of one unit
    let one;
    let t = match t {
        [Tok::Word(_), Tok::Word(_), Tok::Word(_)] => {
            one = [
                Tok::Num(1.0, 0),
                Tok::Word(word(&t[0])),
                Tok::Word(word(&t[1])),
                Tok::Word(word(&t[2])),
            ];
            &one[..]
        }
        _ => t,
    };
    if dilution(t, out) || velocity(t, out) {
        return Ok(true);
    }
    conversion(q, t, out)
}

fn word(t: &Tok) -> String {
    match t {
        Tok::Word(w) => w.clone(),
        Tok::Num(n, _) => short(*n),
    }
}

/// The values of a catalogue-free check of units by tests.
#[cfg(test)]
pub(super) fn molar_mass_of(f: &str) -> f64 {
    molar_mass(&parse_formula_any(f).unwrap())
}
