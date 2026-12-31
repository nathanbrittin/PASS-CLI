//! How each field of the sheet is filled from an `mzrun/2` record and the PFAS levels: one small function per field the record can answer; a field
//! without one, or whose function finds nothing, stays missing unless a note fills it.

use super::pfas_level::Levels;
use super::table::{ANNOT_PREFIX, ANNOT_RESOURCES, FIELDS, STAT_STEPS};
use crate::json::Value;

pub struct Filled {
    pub value: Option<String>,
    pub note: Option<String>,
}

impl Filled {
    pub fn status(&self) -> &'static str {
        match (&self.value, &self.note) {
            (Some(_), _) => "filled",
            (None, Some(_)) => "filled_by_note",
            _ => "missing",
        }
    }
}

/// What every filler reads: the record, its scan inputs (those with a role), its steps and resources, the PFAS levels.
struct Ctx<'a> {
    rec: &'a Value,
    inputs: &'a [Value],
    scans: Vec<&'a Value>,
    steps: Vec<(&'a str, &'a str, &'a str)>,
    res: &'a [Value],
    pfas: Option<&'a Levels>,
}

fn s<'a>(v: &'a Value, k: &str) -> Option<&'a str> {
    v.get(k).and_then(Value::str)
}

/// `a 2, b 1` from counts in key order.
fn counts<'a>(it: impl Iterator<Item = &'a str>) -> String {
    let mut m: Vec<(&str, usize)> = Vec::new();
    for k in it {
        match m.binary_search_by(|e| e.0.cmp(k)) {
            Ok(i) => m[i].1 += 1,
            Err(i) => m.insert(i, (k, 1)),
        }
    }
    m.iter()
        .map(|(k, n)| format!("{k} {n}"))
        .collect::<Vec<_>>()
        .join(", ")
}

fn some(t: String) -> Option<String> {
    (!t.is_empty()).then_some(t)
}

/// The resolved steps as `(instance, step id without version, algorithm)`, in the record's order.
fn steps(rec: &Value) -> Vec<(&str, &str, &str)> {
    rec.get("resolved")
        .map_or(&[][..], Value::entries)
        .iter()
        .map(|(inst, r)| {
            let step = s(r, "step").unwrap_or("");
            let id = step.split('@').next().unwrap_or(step);
            (inst.as_str(), id, s(r, "algorithm").unwrap_or(""))
        })
        .collect()
}

fn is_stat(step: &str) -> bool {
    STAT_STEPS.contains(&step)
}

fn is_annot(step: &str) -> bool {
    ANNOT_PREFIX.iter().any(|p| step.starts_with(p))
}

fn samples(c: &Ctx) -> Option<String> {
    if c.scans.is_empty() {
        return None;
    }
    let roles = counts(c.scans.iter().filter_map(|i| s(i, "role")));
    let mut t = format!("{} files by role: {roles}", c.scans.len());
    let series = counts(c.scans.iter().filter_map(|i| s(i, "series")));
    if !series.is_empty() {
        t += &format!("; series: {series}");
    }
    Some(t)
}

fn qc_samples(c: &Ctx) -> Option<String> {
    let qc: Vec<&&Value> = c
        .scans
        .iter()
        .filter(|i| matches!(s(i, "role"), Some("blank" | "qc")))
        .collect();
    let mut t = some(counts(qc.iter().filter_map(|i| s(i, "role"))))?;
    let kinds = counts(qc.iter().filter_map(|i| s(i, "blank_kind")));
    if !kinds.is_empty() {
        t += &format!("; blank kinds: {kinds}");
    }
    Some(t)
}

fn sequence(c: &Ctx) -> Option<String> {
    let n = c
        .scans
        .iter()
        .filter(|i| i.get("injection_order").is_some())
        .count();
    let reps = c
        .scans
        .iter()
        .filter(|i| {
            i.get("replicate")
                .and_then(Value::f64)
                .is_some_and(|r| r > 1.0)
        })
        .count();
    let all = c.scans.len();
    (n > 0).then(|| format!("injection order recorded for {n} of {all} files; {reps} replicate injection(s) beyond the first"))
}

/// The polarity the plan read from the file `i` itself (`facets.polarity` of the plan input with the same hash).
fn facet_polarity(c: &Ctx, i: &Value) -> Option<&'static str> {
    let sha = s(i, "sha256")?;
    let inputs = c.rec.get("plan")?.get("inputs")?.arr();
    let of = inputs.iter().find(|p| s(p, "sha256") == Some(sha))?;
    let signs = of.get("facets")?.get("polarity")?.arr();
    let has = |up: bool| {
        signs
            .iter()
            .filter_map(Value::f64)
            .any(|v| v != 0.0 && (v > 0.0) == up)
    };
    match (has(true), has(false)) {
        (true, true) => Some("positive and negative"),
        (true, false) => Some("positive"),
        (false, true) => Some("negative"),
        _ => None,
    }
}

/// The sample table comes first; a table that says nothing leaves the word to the data.
fn polarity(c: &Ctx) -> Option<String> {
    some(counts(c.scans.iter().filter_map(|i| {
        match s(i, "polarity") {
            Some("+") => Some("positive"),
            Some("-") => Some("negative"),
            _ => facet_polarity(c, i),
        }
    })))
}

fn conversion(c: &Ctx) -> Option<String> {
    let conv: Vec<String> = c
        .inputs
        .iter()
        .filter_map(|i| i.get("converter"))
        .map(|v| {
            format!(
                "{} {}",
                s(v, "name").unwrap_or(""),
                s(v, "version").unwrap_or("")
            )
        })
        .collect();
    let raw = c
        .inputs
        .iter()
        .filter(|i| i.get("raw_sha256").is_some())
        .count();
    let names = some(counts(conv.iter().map(String::as_str)))?;
    Some(format!(
        "{names}; vendor file SHA-256 kept for {raw} file(s)"
    ))
}

fn software(c: &Ctx) -> Option<String> {
    let e = c.rec.get("engine")?;
    let mut t = format!(
        "{} {}",
        s(e, "name").unwrap_or(""),
        s(e, "version").unwrap_or("")
    );
    for k in ["commit", "platform", "target", "rustc"] {
        if let Some(v) = s(e, k) {
            t += &format!(", {k} {v}");
        }
    }
    Some(t)
}

fn workflow(c: &Ctx) -> Option<String> {
    let v: Vec<String> = c
        .steps
        .iter()
        .map(|(i, st, a)| format!("{i}: {st} ({a})"))
        .collect();
    some(v.join("; "))
}

fn parameters(c: &Ctx) -> Option<String> {
    let n: usize = c
        .rec
        .get("resolved")
        .map_or(&[][..], Value::entries)
        .iter()
        .map(|(_, r)| r.get("params").map_or(0, |p| p.entries().len()))
        .sum();
    let seeds = c.rec.get("seeds").map_or(0, |v| v.entries().len());
    let plan = s(c.rec, "plan_sha256")?;
    Some(format!(
        "{n} parameters in the record (defaults included), {seeds} seed(s); plan SHA-256 {plan}"
    ))
}

fn resources(c: &Ctx) -> Option<String> {
    let v: Vec<String> = c
        .res
        .iter()
        .map(|r| {
            let t = format!(
                "{} {} {}",
                s(r, "kind").unwrap_or(""),
                s(r, "id").unwrap_or(""),
                s(r, "version").unwrap_or("")
            );
            t.trim_end().to_string()
        })
        .collect();
    some(v.join("; "))
}

fn decisions(c: &Ctx) -> Option<String> {
    let d = c.rec.get("decisions")?.arr();
    if d.is_empty() {
        return Some("none recorded".to_string());
    }
    Some(format!(
        "{} recorded: {}",
        d.len(),
        counts(d.iter().filter_map(|x| s(x, "kind")))
    ))
}

fn statistics(c: &Ctx) -> Option<String> {
    let v: Vec<String> = c
        .steps
        .iter()
        .filter(|t| is_stat(t.1))
        .map(|(i, st, _)| format!("{i}: {st}"))
        .collect();
    some(v.join("; "))
}

fn annotation(c: &Ctx) -> Option<String> {
    let mut v: Vec<String> = c
        .steps
        .iter()
        .filter(|t| is_annot(t.1))
        .map(|(i, st, _)| format!("{i}: {st}"))
        .collect();
    for r in c.res {
        if s(r, "kind").is_some_and(|k| ANNOT_RESOURCES.contains(&k)) {
            v.push(format!(
                "{} {}",
                s(r, "kind").unwrap_or(""),
                s(r, "id").unwrap_or("")
            ));
        }
    }
    if c.pfas.is_some() {
        v.push("PFAS evidence (pfas/1)".to_string());
    }
    some(v.join("; "))
}

fn confidence_scale(c: &Ctx) -> Option<String> {
    if c.pfas.is_some() {
        return Some("Schymanski et al. 2014; PFAS: Charbonnet et al. 2022".to_string());
    }
    c.steps
        .iter()
        .any(|t| is_annot(t.1))
        .then(|| "Schymanski et al. 2014".to_string())
}

fn entities<'a>(c: &Ctx<'a>) -> &'a [(String, Value)] {
    c.rec
        .get("results")
        .and_then(|r| r.get("entities"))
        .map_or(&[][..], Value::entries)
}

fn stat_outputs(c: &Ctx) -> Option<String> {
    let inst: Vec<&str> = c
        .steps
        .iter()
        .filter(|t| is_stat(t.1))
        .map(|t| t.0)
        .collect();
    let v: Vec<&str> = entities(c)
        .iter()
        .map(|(k, _)| k.as_str())
        .filter(|k| inst.iter().any(|i| k.split('.').next() == Some(i)))
        .collect();
    some(v.join(", "))
}

fn identifications(c: &Ctx) -> Option<String> {
    c.pfas.map(|l| format!("PFAS levels: {}", l.line()))
}

fn reproducibility(c: &Ctx) -> Option<String> {
    let digest = c.rec.get("results").and_then(|r| s(r, "results_digest"))?;
    let me = s(c.rec, "self_sha256")?;
    let n = entities(c).len();
    Some(format!("record SHA-256 {me}; results digest {digest} over {n} result(s); check with `mzlab-cli flow verify`"))
}

fn limits(c: &Ctx) -> Option<String> {
    let l = c.rec.get("limits")?.arr();
    if l.is_empty() {
        return Some("none declared".to_string());
    }
    let v: Vec<String> = l
        .iter()
        .map(|x| {
            format!(
                "{}: {}",
                s(x, "code").unwrap_or(""),
                s(x, "detail").unwrap_or("")
            )
        })
        .collect();
    Some(v.join("; "))
}

type Filler = fn(&Ctx) -> Option<String>;

/// The fields the record can answer, by id; the others (objectives, sample_prep, qc_spikes, chromatography, instrument, acquisition_qaqc) only a note fills.
const FILLERS: &[(&str, Filler)] = &[
    ("samples", samples),
    ("qc_samples", qc_samples),
    ("sequence", sequence),
    ("polarity", polarity),
    ("conversion", conversion),
    ("software", software),
    ("workflow", workflow),
    ("parameters", parameters),
    ("resources", resources),
    ("decisions", decisions),
    ("statistics", statistics),
    ("annotation", annotation),
    ("confidence_scale", confidence_scale),
    ("stat_outputs", stat_outputs),
    ("identifications", identifications),
    ("reproducibility", reproducibility),
    ("limits", limits),
];

/// The value of every field (in `FIELDS` order) from the record, the PFAS levels and the notes.
pub fn fill(rec: &Value, pfas: Option<&Levels>, notes: &[(String, String)]) -> Vec<Filled> {
    let inputs = rec.get("inputs").map_or(&[][..], Value::arr);
    let c = Ctx {
        rec,
        inputs,
        scans: inputs.iter().filter(|i| s(i, "role").is_some()).collect(),
        steps: steps(rec),
        res: rec.get("resources").map_or(&[][..], Value::arr),
        pfas,
    };
    FIELDS
        .iter()
        .map(|fd| Filled {
            value: FILLERS
                .iter()
                .find(|(id, _)| *id == fd.id)
                .and_then(|(_, f)| f(&c)),
            note: notes
                .iter()
                .find(|(k, _)| k == fd.id)
                .map(|(_, v)| v.clone()),
        })
        .collect()
}
