//! The `glycan/1` document: candidates sorted by evidence, each with a confidence for the composition and, apart, what stays open in the structure.

use super::fragments::{evidence, explain, marked, sure, Evidence, Match, Metals, Peaks};
use super::request::{bad, limits_text, read_adducts, Request};
use super::residues::{
    add, name, text, Chem, Counts, Deriv, DERIVS, DHEX, HEX, HEXNAC, N, NEUAC, NEUGC, RESIDUES,
};
use super::search::{find, Found};
use super::wurcs;
use crate::error::Result;
use crate::formula_any::grammar::Adduct;
use crate::json::{round, Out};

/// Compositions whose MS2 evidence is worked out; beyond it the ones with the smallest mass error are kept and the answer is `truncated`.
const JUDGED: usize = 400;
/// Fragments listed for each candidate, the most intense first.
const LISTED: usize = 40;
/// A candidate within this part of the best explained intensity is not told apart from the best.
const NEAR: f64 = 0.9;
/// So is one behind by less than this part of all the intensity: a few weak peaks decide nothing.
const CLOSE: f64 = 0.03;
/// Intensity a composition must explain to be called `fragments`: below it a wrong one of the same mass finds three peaks by chance.
const EXPLAINED: f64 = 0.2;

/// How far the data support the numbers of residues.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum Level {
    Contradicted,
    MassOnly,
    Partial,
    Fragments,
}

impl Level {
    fn text(self) -> &'static str {
        match self {
            Level::Contradicted => "contradicted",
            Level::MassOnly => "mass_only",
            Level::Partial => "partial",
            Level::Fragments => "fragments",
        }
    }
}

struct Cand {
    f: Found,
    e: Evidence,
    level: Level,
    formula: String,
}

fn kinds(c: &Counts) -> usize {
    c.iter().filter(|n| **n > 0).count()
}

fn level(c: &Counts, e: &Evidence, nominal: bool) -> Level {
    if !e.against.is_empty() && !nominal {
        Level::Contradicted
    } else if e.shown.is_empty() {
        Level::MassOnly
    } else if e.shown.len() == kinds(c) && e.matches.len() >= 3 && e.share >= EXPLAINED && !nominal
    {
        Level::Fragments
    } else {
        Level::Partial
    }
}

/// The peaks that count: over the noise cut, not the precursor (nor its isotope peaks), sorted by m/z.
fn peaks(r: &Request, z: i32) -> (Peaks, usize) {
    let top = r.peaks.iter().map(|p| p.1).fold(0.0, f64::max);
    let step = 1.00336 / f64::from(z.abs());
    let near = |m: f64| (0..4).any(|i| (m - r.mz - f64::from(i) * step).abs() <= 0.02);
    let mut at: Vec<(f64, f64)> = r
        .peaks
        .iter()
        .filter(|p| p.1 > 0.0 && p.1 >= top * r.minrel / 100.0 && !near(p.0))
        .copied()
        .collect();
    crate::sortc::slice_by(&mut at, |a, b| a.0.total_cmp(&b.0));
    let total = at.iter().map(|p| p.1).sum();
    let n = at.len();
    (
        Peaks {
            at,
            total,
            tol: r.ms2_tol.0,
            ppm: r.ms2_tol.1,
        },
        n,
    )
}

// One copy of each writer: inlined at every key they cost the `.wasm` several kB.
#[inline(never)]
fn put(j: &mut Out, text: &str) {
    j.raw(text);
}

/// `,"key":"value"`.
#[inline(never)]
fn word(j: &mut Out, key: &str, v: &str) {
    j.raw(",\"").raw(key).raw("\":").str(v);
}

/// `,"key":number`.
#[inline(never)]
fn num(j: &mut Out, key: &str, v: f64) {
    j.raw(",\"").raw(key).raw("\":").num(v);
}

#[inline(never)]
fn int(j: &mut Out, key: &str, v: usize) {
    j.raw(",\"").raw(key).raw("\":").int(v as i64);
}

#[inline(never)]
fn flag(j: &mut Out, key: &str, v: bool) {
    j.raw(",\"")
        .raw(key)
        .raw(if v { "\":true" } else { "\":false" });
}

/// The comma between the items of a list.
fn comma(j: &mut Out, i: usize) {
    put(j, if i > 0 { "," } else { "" });
}

#[inline(never)]
fn names(j: &mut Out, key: &str, v: &[&str]) {
    j.raw(",\"").raw(key).raw("\":[");
    for (i, n) in v.iter().enumerate() {
        comma(j, i);
        j.str(n);
    }
    put(j, "]");
}

fn residues(v: &[usize]) -> Vec<&'static str> {
    v.iter().map(|&k| RESIDUES[k].name).collect()
}

/// What a composition and its fragments make possible, never proven: a class is a hint with its basis.
fn classes(j: &mut Out, c: &Counts, e: &Evidence) {
    let seen = |k: usize| e.shown.contains(&k);
    let core = c[HEXNAC] >= 2 && c[HEX] >= 3;
    let mannose = core && c[HEXNAC] == 2 && c[HEX] >= 5 && c[2..].iter().all(|n| *n == 0);
    let acid = (c[NEUAC] > 0 && seen(NEUAC)) || (c[NEUGC] > 0 && seen(NEUGC));
    let all = [
        (core, "n_glycan_core", e.core >= 3),
        (mannose, "high_mannose", false),
        (core && c[DHEX] > 0 && e.core_fucose, "core_fucose", true),
        (c[NEUAC] + c[NEUGC] > 0, "sialylated", acid),
    ];
    put(j, ",\"class_hints\":[");
    for (i, (_, name, fragments)) in all.iter().filter(|x| x.0).enumerate() {
        comma(j, i);
        put(j, "{\"class\":");
        j.str(name);
        word(
            j,
            "basis",
            if *fragments {
                "fragments"
            } else {
                "composition"
            },
        );
        put(j, "}");
    }
    put(j, "]");
}

fn fragment(j: &mut Out, m: &Match, p: &Peaks) {
    let (mz, y) = p.at[m.peak];
    put(j, "{\"mz\":");
    j.num(mz);
    num(j, "y", y);
    word(j, "ion", m.ion);
    word(j, "part", &name(&m.part, false));
    word(j, "loss", m.loss);
    num(j, "charge", f64::from(m.z));
    num(j, "calc", round(m.mz, 5));
    num(j, "err_ppm", round(m.err_ppm, 2));
    int(j, "others", m.others);
    put(j, "}");
}

struct Ctx<'a> {
    chem: &'a Chem,
    adducts: &'a [Adduct],
    peaks: &'a Peaks,
    all: &'a [Cand],
    lead: usize,
}

/// The other compositions with the atoms of candidate `i` and its adduct: no mass accuracy separates them.
fn twins(i: usize, x: &Ctx) -> Vec<String> {
    let c = &x.all[i];
    let mut v = Vec::new();
    for (k, o) in x.all.iter().enumerate() {
        if k != i && v.len() < LISTED && o.f.adduct == c.f.adduct && o.formula == c.formula {
            v.push(name(&o.f.counts, false));
        }
    }
    v
}

fn write_cand(j: &mut Out, i: usize, x: &Ctx) {
    let c = &x.all[i];
    let n = &c.f.counts;
    put(j, "{\"name\":");
    j.str(&name(n, false));
    word(j, "byonic", &name(n, true));
    put(j, ",\"counts\":{");
    let mut at = 0;
    for (v, r) in n.iter().zip(&RESIDUES) {
        if *v > 0 {
            comma(j, at);
            j.str(r.name).raw(":").int(i64::from(*v));
            at += 1;
        }
    }
    put(j, "}");
    word(j, "formula", &c.formula);
    num(j, "neutral", round(c.f.neutral, 5));
    word(j, "adduct", &x.adducts[c.f.adduct].label);
    num(j, "mz", round(c.f.mz, 5));
    num(j, "err_ppm", round(c.f.err_ppm, 3));
    put(j, ",\"composition\":{\"confidence\":");
    j.str(c.level.text());
    flag(j, "leading", i < x.lead);
    let same = twins(i, x);
    names(
        j,
        "same_formula",
        &same.iter().map(String::as_str).collect::<Vec<_>>(),
    );
    names(j, "shown", &residues(&c.e.shown));
    let open: Vec<usize> = (0..N)
        .filter(|k| n[*k] > 0 && !c.e.shown.contains(k))
        .collect();
    names(j, "not_shown", &residues(&open));
    put(j, ",\"against\":[");
    for (k, (r, mz)) in c.e.against.iter().enumerate() {
        comma(j, k);
        put(j, "{\"residue\":");
        j.str(RESIDUES[*r].name);
        num(j, "mz", *mz);
        put(j, "}");
    }
    put(j, "]");
    int(j, "explained_peaks", c.e.matches.len());
    num(j, "explained_share", round(c.e.share, 4));
    put(j, "},\"structure\":{\"confidence\":\"unresolved\",\"open\":[\"monosaccharide\",\"sequence\",\"branching\",\"linkage\",\"anomer\"]");
    classes(j, n, &c.e);
    // the generic codes describe a free native glycan
    match (x.chem.end.name == "free").then(|| wurcs::of(n)).flatten() {
        Some(w) => word(j, "wurcs", &w),
        None => put(j, ",\"wurcs\":null"),
    }
    put(j, "},\"fragments\":[");
    for (k, m) in c.e.matches.iter().take(LISTED).enumerate() {
        comma(j, k);
        fragment(j, m, x.peaks);
    }
    put(j, "]}");
}

fn write_settings(j: &mut Out, r: &Request, adducts: &[Adduct]) {
    let u = |ppm: bool| if ppm { "ppm" } else { "mda" };
    put(j, ",\"settings\":{\"mz\":");
    j.num(r.mz);
    let a: Vec<&str> = adducts.iter().map(|a| a.label.as_str()).collect();
    names(j, "adducts", &a);
    word(
        j,
        "deriv",
        DERIVS.iter().find(|d| d.1 == r.deriv).map_or("", |d| d.0),
    );
    word(j, "end", r.end.name);
    word(j, "residues", &limits_text(&r.residues));
    num(j, "tol", r.tol.0);
    word(j, "unit", u(r.tol.1));
    num(j, "ms2_tol", r.ms2_tol.0);
    word(j, "ms2_unit", u(r.ms2_tol.1));
    num(j, "minrel", r.minrel);
    int(j, "max", r.max);
    put(j, "}");
}

/// What the data cannot settle with these settings, as keys.
fn assumptions(r: &Request, nominal: bool, judged: bool) -> Vec<&'static str> {
    let native = r.deriv == Deriv::Native;
    let mut v = vec!["residues_inside_limits"];
    v.push(if native {
        "underivatized"
    } else {
        "derivatization_complete"
    });
    if r.end.name == "free" && native && judged {
        v.push("fragment_end_unknown");
    }
    if nominal && judged {
        v.push("nominal_ms2");
    }
    v
}

/// Sorts the candidates by evidence and counts those that share the lead (not contradicted, and about as much intensity explained as the first).
fn order(all: &mut [Cand]) -> (usize, &'static str) {
    crate::sortc::slice_by(all, |a, b| {
        (b.level != Level::Contradicted)
            .cmp(&(a.level != Level::Contradicted))
            .then_with(|| b.e.share.total_cmp(&a.e.share))
            .then_with(|| b.level.cmp(&a.level))
            .then_with(|| a.f.err_ppm.abs().total_cmp(&b.f.err_ppm.abs()))
            .then_with(|| a.f.counts.cmp(&b.f.counts))
    });
    let best = all.first().map_or(0.0, |c| c.e.share);
    let near = |share: f64| share >= best * NEAR || best - share < CLOSE;
    let lead = all
        .iter()
        .take_while(|c| c.level != Level::Contradicted && near(c.e.share))
        .count();
    let status = match (all.len(), lead) {
        (0, _) => "none",
        (_, 0) => "contradicted",
        (_, 1) => "single",
        _ => "ambiguous",
    };
    (lead, status)
}

pub fn run(r: &Request) -> Result<String> {
    let chem = r.chem()?;
    let adducts = read_adducts(&r.adducts)?;
    let z = adducts.first().map(|a| i32::from(a.z)).ok_or_else(bad)?;
    let tol = |mz: f64| {
        if r.tol.1 {
            mz * r.tol.0 * 1e-6
        } else {
            r.tol.0 * 1e-3
        }
    };
    let (mut found, mut cut) = find(&chem, &r.residues, &adducts, r.mz, tol);
    let n_found = found.len();
    crate::sortc::slice_by(&mut found, |a, b| {
        a.err_ppm
            .abs()
            .total_cmp(&b.err_ppm.abs())
            .then_with(|| a.counts.cmp(&b.counts))
    });
    cut |= found.len() > JUDGED;
    found.truncate(JUDGED);
    let (p, used) = peaks(r, z);
    let marks = marked(&chem, z.signum(), &p);
    let parts: Vec<Vec<Match>> = adducts
        .iter()
        .enumerate()
        .map(|(i, a)| {
            let of: Vec<&Counts> = found
                .iter()
                .filter(|f| f.adduct == i)
                .map(|f| &f.counts)
                .collect();
            explain(&chem, &of, i32::from(a.z), Metals::of(&a.label), &p)
        })
        .collect();
    let mut all: Vec<Cand> = found
        .into_iter()
        .map(|f| {
            let e = evidence(&f.counts, &parts[f.adduct], &p, &marks);
            Cand {
                level: level(&f.counts, &e, p.nominal()),
                formula: text(&add(&chem.chain(&f.counts), &chem.end_atoms, 1)),
                f,
                e,
            }
        })
        .collect();
    let (lead, status) = order(&mut all);
    let mut doc = Out::default();
    let j = &mut doc;
    put(j, "{\"schema\":\"glycan/1\",\"tag\":");
    put(j, &r.tag);
    write_settings(j, r, &adducts);
    names(j, "assumptions", &assumptions(r, p.nominal(), used > 0));
    word(j, "status", status);
    // said beside the verdict: a residue left out of the search is never proposed
    word(j, "among", "residues_searched");
    int(j, "n_found", n_found);
    int(j, "n_leading", lead);
    flag(j, "truncated", cut);
    put(j, ",\"ms2\":{\"peaks\":");
    j.int(r.peaks.len() as i64);
    int(j, "used", used);
    names(j, "markers", &residues(&sure(&marks)));
    put(j, "},\"candidates\":[");
    let ctx = Ctx {
        chem: &chem,
        adducts: &adducts,
        peaks: &p,
        all: &all,
        lead,
    };
    for i in 0..all.len().min(r.max) {
        comma(j, i);
        write_cand(j, i, &ctx);
    }
    put(j, "]}");
    Ok(doc.0)
}

/// `run` on the JSON text of a request (the entry the `.wasm`, the app and the CLI share).
pub fn route(src: &str) -> Result<String> {
    run(&Request::from_json(src)?)
}
