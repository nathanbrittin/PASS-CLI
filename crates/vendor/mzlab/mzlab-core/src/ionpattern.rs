//! Unit-resolution isotope pattern of an ion (`api/ion_pattern`): the isotopologues of a formula plus an adduct of the catalogue, grouped by
//! nominal mass offset (M, M+1, M+2...), each group with its total probability and probability-weighted m/z. Used by the spectrum view
//! (simulated pattern) of the page, the app and `mzlab-cli ion pattern`; the fine structure of high resolution is `isoscore::fine_pattern`.
//! With a total mass (`mass`) the formula is only the known part of the ion: the rest is filled with an average organic composition (`fill`).

use crate::adduct_table::composition;
use crate::elements::ELECTRON;
use crate::error::{Error, Result};
use crate::formula_any::parse_formula_any;
use crate::isoscore::isotopes_of;
use crate::json::Out;
use std::collections::BTreeMap;

const PRUNE: f64 = 1e-9;
/// Far above any pattern a mass spectrometer sees (the pruning ends it first): Sn8 peaks 60 units above its lightest ion, a 65 kDa protein 40.
const MAX_OFFSET: i32 = 2000;
const MIN_REL: f64 = 0.05;

/// offset -> (probability, probability x mass), kept sorted by offset so convolution matches BTreeMap order without its WASM code size.
type Dist = Vec<(i32, (f64, f64))>;

fn dist_slot(d: &mut Dist, o: i32) -> &mut (f64, f64) {
    let i = d.partition_point(|e| e.0 < o);
    if d.get(i).is_none_or(|e| e.0 != o) {
        d.insert(i, (o, (0.0, 0.0)));
    }
    &mut d[i].1
}

fn conv(a: &Dist, b: &Dist) -> Dist {
    let mut out = Dist::new();
    for &(oa, (pa, ma)) in a {
        for &(ob, (pb, mb)) in b {
            let (o, p) = (oa + ob, pa * pb);
            if o > MAX_OFFSET || p < PRUNE {
                continue;
            }
            let cur = dist_slot(&mut out, o);
            cur.0 += p;
            cur.1 += ma * pb + mb * pa;
        }
    }
    out
}

/// Distribution of one element, offsets counted from its lightest isotope.
fn element_dist(el: &str) -> Result<Dist> {
    let iso = isotopes_of(el).ok_or_else(|| Error::new("err.iso.element").with("symbol", el))?;
    let a0 = iso.iter().map(|i| i.0.round() as i32).min().unwrap_or(0);
    let mut out = Dist::new();
    for &(m, p) in iso.iter().filter(|i| i.1 > 0.0) {
        *dist_slot(&mut out, m.round() as i32 - a0) = (p, m * p);
    }
    Ok(out)
}

/// The pattern of no atom: one line at 0 (no std sort, #7045).
fn unit() -> Dist {
    vec![(0, (1.0, 0.0))]
}

fn power(d: Dist, mut n: i64) -> Dist {
    let (mut res, mut base) = (unit(), d);
    while n > 0 {
        if n & 1 == 1 {
            res = conv(&res, &base);
        }
        n >>= 1;
        if n > 0 {
            base = conv(&base, &base);
        }
    }
    res
}

/// One group of the pattern: nominal offset, m/z, % of the most intense group.
pub struct UnitPeak {
    pub off: i32,
    pub mz: f64,
    pub rel: f64,
}

/// Pattern of an ion given as element counts (the adduct already included) and its charge `z`; sorted by m/z.
pub fn unit_pattern(counts: &BTreeMap<String, i64>, z: i32) -> Result<Vec<UnitPeak>> {
    let mut dist = unit();
    for (el, &k) in counts {
        if k > 0 {
            dist = conv(&dist, &power(element_dist(el)?, k));
        }
    }
    let top = dist.iter().map(|&(_, (p, _))| p).fold(f64::MIN, f64::max);
    let mut out: Vec<UnitPeak> = dist
        .iter()
        .map(|&(off, (p, mp))| UnitPeak {
            off,
            mz: (mp / p - f64::from(z) * ELECTRON) / f64::from(z.abs()),
            rel: 100.0 * p / top,
        })
        .filter(|r| r.rel >= MIN_REL)
        .collect();
    crate::sortc::slice_by(&mut out, |a, b| a.mz.total_cmp(&b.mz));
    Ok(out)
}

fn add_formula(n: &mut BTreeMap<String, i64>, text: &str, times: i64) -> Result<()> {
    if !text.is_empty() {
        for (el, k) in parse_formula_any(text)? {
            *n.entry(el).or_insert(0) += times * k as i64;
        }
    }
    Ok(())
}

/// Element counts and charge of the ion `formula` + `adduct` (a name of the catalogue).
pub fn ion_counts(formula: &str, adduct: &str) -> Result<(BTreeMap<String, i64>, i32)> {
    let (k, add, sub, z) = composition(adduct)
        .ok_or_else(|| Error::new("err.adduct.unknown").with("adduct", adduct))?;
    let mut n = BTreeMap::new();
    add_formula(&mut n, formula, i64::from(k))?;
    add_formula(&mut n, add, 1)?;
    add_formula(&mut n, sub, -1)?;
    if n.values().any(|&k| k < 0) {
        return Err(Error::new("err.iso.adductTooMany"));
    }
    Ok((n, i32::from(z)))
}

/// Averagine (Senko, Beu and McLafferty 1995, J. Am. Soc. Mass Spectrom. 6, 229): atoms per unit, the composition `mzlab-feat::isotopes` groups with.
const AVERAGINE: [(&str, f64); 5] = [
    ("C", 4.9384),
    ("H", 7.7583),
    ("N", 1.3577),
    ("O", 1.4773),
    ("S", 0.0417),
];

/// Mass of the most abundant isotope of an element, from the table the pattern is computed with.
fn main_mass(el: &str) -> Result<f64> {
    let iso = isotopes_of(el).ok_or_else(|| Error::new("err.iso.element").with("symbol", el))?;
    Ok(iso
        .iter()
        .fold((0.0, 0.0), |a, &i| if i.1 > a.1 { i } else { a })
        .0)
}

/// Monoisotopic m/z of an ion given as element counts.
fn mono_mz(n: &BTreeMap<String, i64>, z: i32) -> Result<f64> {
    let mut m = 0.0;
    for (el, &k) in n {
        m += k as f64 * main_mass(el)?;
    }
    Ok((m - f64::from(z) * ELECTRON) / f64::from(z.abs()))
}

/// The formula is the known part of an ion whose monoisotopic m/z is `target`: the atoms of the unknown rest are added to `n` in averagine
/// proportions (N, O and S rounded, then C with its share of H, the hydrogens closing the mass up to a saturated count). Returns the rest
/// (elements in alphabetical order, none at zero) and the m/z shift that puts the monoisotopic stick on `target`.
fn fill(
    n: &mut BTreeMap<String, i64>,
    z: i32,
    target: f64,
) -> Result<(Vec<(&'static str, i64)>, f64)> {
    let known = mono_mz(n, z)?;
    let room = (target - known) * f64::from(z.abs());
    if room < -0.5 {
        return Err(Error::new("err.iso.massLow").with("mz", format!("{known:.4}")));
    }
    let mut unit = 0.0;
    for (el, x) in AVERAGINE {
        unit += x * main_mass(el)?;
    }
    let (mut rest, mut left, mut bonds) = (vec![("C", 0), ("H", 0)], room, 3);
    for (el, x) in &AVERAGINE[2..] {
        let k = (x * room / unit).round() as i64;
        left -= k as f64 * main_mass(el)?;
        bonds += if *el == "N" { k } else { 0 };
        rest.push((*el, k));
    }
    let (c, h) = (main_mass("C")?, main_mass("H")?);
    let carbons = (left / (c + AVERAGINE[1].1 / AVERAGINE[0].1 * h))
        .round()
        .max(0.0) as i64;
    let hydrogens = ((left - carbons as f64 * c) / h).round() as i64;
    rest[0].1 = carbons;
    rest[1].1 = hydrogens.clamp(0, 2 * carbons + bonds);
    rest.retain(|r| r.1 > 0);
    // through the reading of a formula, like the atoms of the adduct
    let text: String = rest.iter().map(|(el, k)| format!("{el}{k}")).collect();
    add_formula(n, &text, 1)?;
    Ok((rest, target - mono_mz(n, z)?))
}

fn counts_json(o: &mut Out, n: &BTreeMap<String, i64>) {
    o.raw("{");
    for (i, (el, k)) in n.iter().enumerate() {
        o.raw(if i > 0 { "," } else { "" }).str(el).raw(":").int(*k);
    }
    o.raw("}");
}

/// `api/ion_pattern`: `{"schema","n":{element:count},"z":charge,"peaks":[{"off","mz","abundance_pct"}]}` for a formula and an adduct name.
pub fn route(formula: &str, adduct: &str) -> Result<String> {
    route_mass(formula, adduct, "")
}

/// `route` with the monoisotopic m/z of the whole ion (`mass`, empty = the formula is the whole ion): the answer gains `"mass"` and the `"rest"`
/// that was filled in, `n` counts the rest too and the sticks are shifted onto the mass asked (four decimals: the rest is an estimate).
pub fn route_mass(formula: &str, adduct: &str, mass: &str) -> Result<String> {
    let (mut n, z) = ion_counts(formula, adduct)?;
    let mut filled = None;
    if !mass.trim().is_empty() {
        let target = mass
            .trim()
            .parse::<f64>()
            .ok()
            .filter(|m| m.is_finite() && *m > 0.0);
        let target = target.ok_or_else(|| Error::new("err.iso.mass").with("mass", mass.trim()))?;
        let (rest, shift) = fill(&mut n, z, target)?;
        filled = Some((target, rest, shift));
    }
    let peaks = unit_pattern(&n, z)?;
    let mut o = Out::default();
    o.raw("{\"schema\":\"ion_pattern/1\",\"n\":");
    counts_json(&mut o, &n);
    o.raw(",\"z\":").int(i64::from(z));
    let shift = filled.as_ref().map_or(0.0, |f| f.2);
    if let Some((target, rest, _)) = &filled {
        o.raw(",\"mass\":").num(*target).raw(",\"rest\":{");
        for (i, (el, k)) in rest.iter().enumerate() {
            o.raw(if i > 0 { "," } else { "" }).str(el).raw(":").int(*k);
        }
        o.raw("}");
    }
    o.raw(",\"peaks\":[");
    for (i, p) in peaks.iter().enumerate() {
        o.raw(if i > 0 { "," } else { "" })
            .raw("{\"off\":")
            .int(i64::from(p.off));
        o.raw(",\"mz\":")
            .num(if filled.is_some() {
                ((p.mz + shift) * 1e4).round() / 1e4
            } else {
                p.mz
            })
            .raw(",\"abundance_pct\":")
            .num(p.rel)
            .raw("}");
    }
    o.raw("]}");
    Ok(o.0)
}

#[cfg(test)]
#[path = "ionpattern_tests.rs"]
mod tests;
