//! Elemental composition of an ion from its exact m/z (`mzlab/chem/composition.py`): the formulas that fit, with the limits the student
//! chose. Candidates, never a verdict. This port answers the requests WITHOUT observed isotope peaks (`obs`) or MS2 peaks (`frags`):
//! those need `isoscore` and the caller leaves them to Python (`Opts::scored`).
//!
//! The candidates are the ones numpy builds: for every combination of the elements other than C and H and every number of carbons, the
//! hydrogens that close the mass (rounded value -1, 0, +1), then the same filters in the same order; ties are broken as `np.lexsort` does
//! on the rows sorted as `np.unique(axis=0)` sorts them.

use crate::elements::{mass_of, parse_formula, Formula, ELECTRON};
use crate::error::{Error, Result};
use crate::json::Out;

#[cfg(feature = "ms2annot")]
pub mod annot;
#[cfg(feature = "ms2annot")]
pub mod annot_route;
mod grid;
mod ratios;
mod score;
mod search;
mod write;

pub use ratios::isotope_ratios;

pub type Counts = Vec<(String, i64)>;

const ISOTOPES: [(&str, f64, &str); 7] = [
    ("2H", 2.01410177812, "H"),
    ("13C", 13.00335483507, "C"),
    ("15N", 15.00010889888, "N"),
    ("18O", 17.99915961286, "O"),
    ("34S", 33.96786701, "S"),
    ("37Cl", 36.96590260, "Cl"),
    ("81Br", 80.9162897, "Br"),
];
const DBEQ: [(&str, f64); 16] = [
    ("C", 1.0),
    ("H", -0.5),
    ("N", 0.5),
    ("O", 0.0),
    ("S", 0.0),
    ("P", 0.5),
    ("F", -0.5),
    ("Cl", -0.5),
    ("Br", -0.5),
    ("I", -0.5),
    ("Si", 1.0),
    ("Na", -0.5),
    ("K", -0.5),
    ("Se", 0.0),
    ("Zn", 0.0),
    ("Mn", 0.0),
];
const VALENCE: [(&str, i64); 16] = [
    ("C", 4),
    ("H", 1),
    ("N", 3),
    ("O", 2),
    ("S", 2),
    ("P", 3),
    ("F", 1),
    ("Cl", 1),
    ("Br", 1),
    ("I", 1),
    ("Si", 4),
    ("Na", 1),
    ("K", 1),
    ("Se", 2),
    ("Zn", 2),
    ("Mn", 2),
];
pub(crate) const DEFAULT_ELEMENTS: [(&str, i64, i64); 9] = [
    ("C", 0, 100),
    ("H", 0, 200),
    ("N", 0, 10),
    ("O", 0, 15),
    ("S", 0, 3),
    ("P", 0, 3),
    ("F", 0, 6),
    ("Cl", 0, 3),
    ("Br", 0, 2),
];
const ATOMIC_NUMBER: [(&str, i64); 16] = [
    ("H", 1),
    ("C", 6),
    ("N", 7),
    ("O", 8),
    ("F", 9),
    ("Na", 11),
    ("Si", 14),
    ("P", 15),
    ("S", 16),
    ("Cl", 17),
    ("K", 19),
    ("Br", 35),
    ("I", 53),
    ("Se", 34),
    ("Zn", 30),
    ("Mn", 25),
];
type Adduct = (&'static str, &'static [(&'static str, i64)], i32);
const ADDUCT_ATOMS: [Adduct; 13] = [
    ("[M+H]+", &[("H", 1)], 1),
    ("[M+NH4]+", &[("N", 1), ("H", 4)], 1),
    ("[M+Na]+", &[("Na", 1)], 1),
    ("[M+K]+", &[("K", 1)], 1),
    ("[M-H]-", &[("H", -1)], -1),
    ("[M+Cl]-", &[("Cl", 1)], -1),
    ("[M+HCOO]-", &[("C", 1), ("H", 1), ("O", 2)], -1),
    ("[M+CH3COO]-", &[("C", 2), ("H", 3), ("O", 2)], -1),
    ("[M+H-H2O]+", &[("H", -1), ("O", -1)], 1),
    ("M+.", &[], 1),
    ("M-.", &[], -1),
    ("[M]+", &[], 1),
    ("[M]-", &[], -1),
];
/// The atoms an adduct of the table adds to M (negative: it takes them away) and the sign of its charge.
pub fn adduct_atoms(name: &str) -> Option<(&'static [(&'static str, i64)], i32)> {
    ADDUCT_ATOMS
        .iter()
        .find(|(n, _, _)| *n == name)
        .map(|&(_, a, z)| (a, z))
}
const RATIO_RULES: [(&str, &str, f64, f64); 8] = [
    ("HC", "H", 0.2, 3.1),
    ("NC", "N", 0.0, 1.3),
    ("OC", "O", 0.0, 1.2),
    ("PC", "P", 0.0, 0.3),
    ("SC", "S", 0.0, 0.8),
    ("FC", "F", 0.0, 1.5),
    ("ClC", "Cl", 0.0, 0.8),
    ("BrC", "Br", 0.0, 0.8),
];
pub(crate) const RULES: [&str; 10] = [
    "HC", "NC", "OC", "PC", "SC", "FC", "ClC", "BrC", "LEWIS", "SENIOR",
];
const MAX_GRID: u64 = 3_000_000;

fn lookup<T: Copy>(t: &[(&str, T)], k: &str) -> Option<T> {
    t.iter().find(|(e, _)| *e == k).map(|(_, v)| *v)
}
fn iso_info(sym: &str) -> Option<(f64, &'static str)> {
    ISOTOPES
        .iter()
        .find(|(s, _, _)| *s == sym)
        .map(|(_, m, b)| (*m, *b))
}
fn sym_mass(sym: &str) -> f64 {
    iso_info(sym)
        .map(|(m, _)| m)
        .or_else(|| mass_of(sym))
        .unwrap_or(0.0)
}
fn base_of(sym: &str) -> &str {
    match sym {
        "D" => "H", // the other name of 2H
        _ => iso_info(sym).map_or(sym, |(_, b)| b),
    }
}

/// Element ranges in the order they were written: 'C:0-13,H:0-25,N:0-4,13C:0-2'. A single number means that exact count.
pub type Ranges = Vec<(String, (i64, i64))>;

pub fn parse_elements(text: &str) -> Result<Ranges> {
    let mut out: Ranges = vec![];
    for part in text.split([',', ';']) {
        let part = part.trim();
        if part.is_empty() {
            continue;
        }
        let bad = || Error::new("err.comp.element").with("part", part);
        let c: Vec<char> = part.chars().collect();
        let mut i = 0;
        while i < c.len() && c[i].is_ascii_digit() {
            i += 1;
        }
        if !(i < c.len() && c[i].is_ascii_uppercase()) {
            return Err(bad());
        }
        i += 1;
        if i < c.len() && c[i].is_ascii_lowercase() {
            i += 1;
        }
        let sym: String = c[..i].iter().collect();
        let skip = |i: &mut usize| {
            while *i < c.len() && c[*i].is_whitespace() {
                *i += 1;
            }
        };
        skip(&mut i);
        if !(i < c.len() && c[i] == ':') {
            return Err(bad());
        }
        i += 1;
        skip(&mut i);
        let num = |i: &mut usize| -> Result<Option<i64>> {
            let a = *i;
            while *i < c.len() && c[*i].is_ascii_digit() {
                *i += 1;
            }
            if *i == a {
                return Ok(None);
            }
            let n: i64 = c[a..*i]
                .iter()
                .collect::<String>()
                .parse()
                .map_err(|_| bad())?;
            (n <= i64::MAX / 4).then_some(Some(n)).ok_or_else(bad)
        };
        let lo = num(&mut i)?.ok_or_else(bad)?;
        let mut hi = lo;
        let save = i;
        skip(&mut i);
        if i < c.len() && c[i] == '-' {
            i += 1;
            skip(&mut i);
            hi = num(&mut i)?.ok_or_else(bad)?;
        } else {
            i = save;
        }
        if i != c.len() {
            return Err(bad());
        }
        if mass_of(&sym).is_none() && iso_info(&sym).is_none() {
            return Err(Error::new("err.comp.unknown").with("symbol", sym));
        }
        if hi < lo {
            return Err(Error::new("err.comp.range").with("symbol", sym));
        }
        match out.iter_mut().find(|(s, _)| *s == sym) {
            Some(x) => x.1 = (lo, hi),
            None => out.push((sym, (lo, hi))),
        }
    }
    Ok(out)
}

/// Hill order (C, H, then alphabetical); isotopes last and in brackets («[13C]2», «[2H]3»), so that the text reads back.
pub fn format_formula(counts: &[(String, i64)]) -> String {
    let items: Vec<&(String, i64)> = counts.iter().filter(|(_, v)| *v != 0).collect();
    let has = |k: &str| items.iter().any(|(s, _)| s == k);
    let mut order: Vec<&str> = vec![];
    if has("C") {
        order.push("C");
    }
    if has("H") {
        order.push("H");
    }
    let mut plain: Vec<&str> = items
        .iter()
        .map(|(s, _)| s.as_str())
        .filter(|s| *s != "C" && *s != "H" && iso_info(s).is_none())
        .collect();
    crate::sortc::ord(&mut plain);
    let mut iso: Vec<&str> = items
        .iter()
        .map(|(s, _)| s.as_str())
        .filter(|s| iso_info(s).is_some())
        .collect();
    crate::sortc::ord(&mut iso);
    order.extend(plain);
    order.extend(iso);
    order
        .iter()
        .map(|k| {
            let v = items.iter().find(|(s, _)| s == k).unwrap().1;
            let k = match iso_info(k) {
                Some(_) => format!("[{k}]"),
                None => k.to_string(),
            };
            if v != 1 {
                format!("{k}{v}")
            } else {
                k
            }
        })
        .collect()
}

pub fn ion_mass(counts: &[(String, i64)], z: i32) -> f64 {
    let s = crate::pysum::pysum(counts.iter().map(|(k, v)| sym_mass(k) * *v as f64));
    (s - z as f64 * ELECTRON) / (z.abs() as f64)
}

pub struct Opts<'a> {
    /// Candidates whose combined score is under this percent are dropped after the truncation (0 = keep all).
    pub min_fit: f64,
    pub elements: Option<Ranges>,
    pub ion: &'a str,
    pub z: Option<i32>,
    pub tol: f64,
    pub unit: &'a str,
    pub rdb: (f64, f64),
    pub nitrogen: &'a str,
    pub rules: Vec<String>,
    pub max_results: usize,
    pub parent: Option<&'a str>,
    pub m1: Option<f64>,
    pub m2: Option<f64>,
    pub iso_tol: f64,
    /// Observed isotope peaks (m/z, intensity) and MS2 peaks of the precursor: they switch the combined score on.
    pub obs: Vec<(f64, f64)>,
    pub frags: Vec<(f64, f64)>,
    pub r200: f64,
    pub sigma_ppm: f64,
    pub sigma_int: f64,
    pub weights: (f64, f64, f64),
    pub pool: usize,
    pub iso_min_rel: f64,
    pub iso_noise_rel: f64,
    pub frag_ppm: Option<f64>,
    pub norm: &'a str,
    /// Test only: no cut of the ranges to the ion mass and a test of every grid row and carbon count, to prove the cuts lose nothing.
    #[doc(hidden)]
    pub uncut: bool,
}

impl Default for Opts<'_> {
    fn default() -> Self {
        Opts {
            min_fit: 0.0,
            elements: None,
            ion: "[M+H]+",
            z: None,
            tol: 5.0,
            unit: "ppm",
            rdb: (-1.0, 100.0),
            nitrogen: "none",
            rules: vec![],
            max_results: 10,
            parent: None,
            m1: None,
            m2: None,
            iso_tol: 0.20,
            obs: vec![],
            frags: vec![],
            r200: 70000.0,
            sigma_ppm: 3.0,
            sigma_int: 0.10,
            weights: (1.0, 2.0, 1.0),
            pool: 100,
            iso_min_rel: 1.0,
            iso_noise_rel: 1.0,
            frag_ppm: None,
            norm: "fit",
            uncut: false,
        }
    }
}

impl Opts<'_> {
    /// Observed isotope or MS2 peaks were given: the results get the combined score.
    fn scored(&self) -> bool {
        !self.obs.is_empty() || !self.frags.is_empty()
    }
}

/// The ion of a request: its charge, the atoms the adduct adds to M (times the charge), its mass and the tolerance in Da.
struct Ion {
    z: i32,
    add: Vec<(&'static str, i64)>,
    t: f64,
    tol_da: f64,
}

impl Ion {
    fn of(mz: f64, o: &Opts) -> Result<Ion> {
        if !mz.is_finite() || mz <= 0.0 {
            return Err(Error::new("err.comp.mz"));
        }
        if !o.tol.is_finite() || o.tol < 0.0 {
            return Err(Error::new("err.comp.query"));
        }
        let Some(&(_, add, ch)) = ADDUCT_ATOMS.iter().find(|(n, _, _)| *n == o.ion) else {
            return Err(Error::new("err.comp.ion").with("ion", o.ion));
        };
        let z = match o.z {
            Some(i32::MIN) => return Err(Error::new("err.comp.charge")),
            Some(z) if z != 0 => z.abs() * if ch > 0 { 1 } else { -1 },
            _ => ch,
        };
        if (z > 0) != (ch > 0) {
            return Err(Error::new("err.comp.charge"));
        }
        if o.unit != "ppm" && o.unit != "mda" {
            return Err(Error::new("err.comp.unit"));
        }
        // a charge above 1 holds that many times the adduct: [M+H]+ at z 2 is [M+2H]2+
        let add: Vec<(&'static str, i64)> = add
            .iter()
            .map(|&(e, n)| (e, n * i64::from(z.abs())))
            .collect();
        let zf = z as f64;
        let tol = if o.unit == "ppm" {
            mz * o.tol * 1e-6
        } else {
            o.tol / 1000.0
        };
        let t = mz * zf.abs() + zf * ELECTRON;
        let tol_da = tol * zf.abs();
        // keep t and tol_da safely inside exact f64 integers so atom upper bounds never overflow i64
        if !t.is_finite()
            || !tol_da.is_finite()
            || t >= (1i64 << 52) as f64
            || tol_da >= (1i64 << 52) as f64
        {
            return Err(Error::new("err.comp.query"));
        }
        Ok(Ion { z, add, t, tol_da })
    }
}

/// The element ranges of a request. An atom the ion lost gets a range too, or the neutral would miss it: O of [M+H-H2O]+ when the ranges have no O.
fn ranges_of(o: &Opts, add: &[(&str, i64)]) -> Ranges {
    let mut els: Ranges = match &o.elements {
        Some(e) if !e.is_empty() => e.clone(),
        _ => DEFAULT_ELEMENTS
            .iter()
            .map(|(s, a, b)| (s.to_string(), (*a, *b)))
            .collect(),
    };
    for &(sym, n) in add {
        let n = n.max(0);
        match els.iter_mut().find(|(s, _)| s == sym) {
            Some(x) => x.1 = (x.1 .0.max(n), x.1 .1.max(n)),
            None if n > 0 || sym != "H" => els.push((sym.to_string(), (n, n))),
            None => {}
        }
    }
    els
}

/// Formulas of the ion at `mz`, as the JSON of `/api/composition` (without the isotope-peak and fragment scores).
pub fn compose(mz: f64, o: &Opts) -> Result<String> {
    let ion = Ion::of(mz, o)?;
    let mut els = ranges_of(o, &ion.add);
    let par: Option<Formula> = match o.parent {
        Some(p) if !p.is_empty() => Some(parse_formula(p)?),
        _ => None,
    };
    grid::narrow(
        &mut els,
        par.as_ref(),
        (!o.uncut).then_some(ion.t + ion.tol_da),
    )?;
    let found = search::find(o, &ion, &els, par.as_ref());
    let n_candidates = found.cands.len();
    let mut out = Out::default();
    write::head(&mut out, mz, ion.z, o, n_candidates);
    if n_candidates == 0 {
        out.raw(",\"results\":[]}");
        return Ok(out.0);
    }
    let scored = o.scored();
    let take = if scored {
        o.max_results.max(o.pool)
    } else {
        o.max_results
    };
    let best = found.cands.iter().take(take);
    let mut res = best
        .map(|c| score::result(mz, o, &ion, &found, c))
        .collect::<Result<Vec<_>>>()?;
    let dropped = if scored {
        score::rank(&mut res, o, ion.z)?
    } else {
        0
    };
    // only the `take` closest masses get an isotope or fragment fit: say so when that left some out, never a silent cut
    if scored && n_candidates > take {
        out.raw(",\"scored\":").int(take as i64);
    }
    out.raw(",\"results\":[");
    for (i, r) in res.iter().enumerate() {
        out.raw(if i > 0 { "," } else { "" });
        write::result(&mut out, r, scored);
    }
    out.raw("]");
    if o.min_fit > 0.0 {
        out.raw(",\"n_dropped_minfit\":").int(dropped as i64);
    }
    out.raw("}");
    Ok(out.0)
}
