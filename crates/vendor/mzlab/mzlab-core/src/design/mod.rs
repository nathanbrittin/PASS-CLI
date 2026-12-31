//! The experimental design, `design/1` (`docs/schemi/design-1.json`): conditions, reference, comparisons, factors and batches as data of the plan.
//! `propose` reads a `samples/1` and proposes; the user confirms. `validate` gives stable codes (the pages put the words). No statistics here.

mod json;
mod problems;

pub use json::{digest, from_json, read, to_json};
pub use problems::{problems, Problem};

use crate::error::{Error, Result};
use crate::samples::{injections, Injection, Sample, Warning};

pub const SCHEMA: &str = "design/1";
/// The batch given to every file when the user says nothing.
pub const DEFAULT_BATCH: &str = "1";
/// Fewer replicates than this per time point give `fewReplicates`.
pub const MIN_REPLICATES: u32 = 3;

/// One condition: the files of one `series`, in the order of injection.
#[derive(Debug, Clone, PartialEq)]
pub struct Condition {
    /// A `series` of `samples/1` ("" = the only series).
    pub name: String,
    /// The fewest sample files over the time points of the condition (derived, 0 when it has none).
    pub replicates: u32,
    /// Level of each factor (factor, value), sorted by factor.
    pub levels: Vec<(String, String)>,
}

/// One comparison: two conditions, or every condition against the reference.
#[derive(Debug, Clone, PartialEq)]
pub enum DesignComparison {
    Pair(String, String),
    VsReference,
}

/// A factor and the values it takes.
#[derive(Debug, Clone, PartialEq)]
pub struct Factor {
    pub name: String,
    pub values: Vec<String>,
}

/// The batch of one file (the key is the SHA-256 when known, else the name).
#[derive(Debug, Clone, PartialEq)]
pub struct Batch {
    pub file: String,
    pub sha256: String,
    pub batch: String,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Design {
    pub conditions: Vec<Condition>,
    pub reference: Option<String>,
    pub comparisons: Vec<DesignComparison>,
    pub factors: Vec<Factor>,
    pub batches: Vec<Batch>,
}

impl Design {
    /// Sorts what has no meaningful order, so that equal designs give equal bytes.
    fn normalize(&mut self) {
        for c in &mut self.conditions {
            crate::sortc::slice_ord(&mut c.levels);
        }
        crate::sortc::slice_by(&mut self.factors, |a, b| a.name.cmp(&b.name));
        crate::sortc::slice_by(&mut self.batches, |a, b| {
            (&a.sha256, &a.file, &a.batch).cmp(&(&b.sha256, &b.file, &b.batch))
        });
    }
}

/// The sample files of a condition, one per sample (`samples::injections`).
fn samples<'a>(cs: &'a [Sample], name: &str) -> Vec<&'a Sample> {
    let of: Vec<&Sample> = cs
        .iter()
        .filter(|c| c.role() == "sample" && c.series == name)
        .collect();
    let keys: Vec<_> = of
        .iter()
        .map(|c| {
            let id = c.sample_id.as_str();
            (c.reinjection, Some(id).filter(|k| !k.is_empty()))
        })
        .collect();
    let own = injections(&keys);
    of.into_iter()
        .zip(own)
        .filter(|(_, i)| *i == Injection::Own)
        .map(|(c, _)| c)
        .collect()
}

/// The fewest samples over the time points of a condition (a re-injection is not a replicate; an unknown time is a point of its own).
fn replicates(cs: &[Sample], name: &str) -> u32 {
    let times: Vec<Option<f64>> = samples(cs, name).iter().map(|c| c.time_min).collect();
    times
        .iter()
        .map(|t| times.iter().filter(|u| *u == t).count() as u32)
        .min()
        .unwrap_or(0)
}

/// The codes `reference_rule` can give, in the order of its rules.
pub const REFERENCE_RULES: [&str; 4] = [
    "prefixRef",
    "containsReference",
    "containsControl",
    "containsNoGas",
];

/// Why `name` is likely the reference: the code of the first rule it meets (`prefixRef`, `containsReference`, `containsControl`,
/// `containsNoGas`), None when no rule does. The texts are `err.design.why.<code>` in `lang/en`.
pub fn reference_rule(name: &str) -> Option<&'static str> {
    let l = name.to_lowercase();
    if l.starts_with("ref") {
        Some("prefixRef")
    } else if l.contains("reference") {
        Some("containsReference")
    } else if l.contains("control") {
        Some("containsControl")
    } else if l.replace(['_', '-', ' '], "").contains("nogas") {
        Some("containsNoGas")
    } else {
        None
    }
}

/// The condition that is likely the reference: the first one a `reference_rule` accepts.
pub fn guess_reference(names: &[String]) -> Option<String> {
    names.iter().find(|n| reference_rule(n).is_some()).cloned()
}

/// The design the names suggest: conditions from `series` in order of injection, the likely reference with "all against the reference", one batch.
pub fn propose(cs: &[Sample]) -> Design {
    let mut ordered: Vec<&Sample> = samples_all(cs);
    crate::sortc::slice_by(&mut ordered, |a, b| {
        (a.order, &a.file).cmp(&(b.order, &b.file))
    });
    let mut names: Vec<String> = Vec::new();
    for c in ordered.iter().filter(|c| !c.series.is_empty()) {
        if !names.contains(&c.series) {
            names.push(c.series.clone());
        }
    }
    if names.is_empty() && !ordered.is_empty() {
        names.push(String::new());
    }
    let reference = guess_reference(&names);
    let comparisons = if reference.is_some() && names.len() > 1 {
        vec![DesignComparison::VsReference]
    } else {
        Vec::new()
    };
    let mut d = Design {
        conditions: names
            .iter()
            .map(|n| Condition {
                name: n.clone(),
                replicates: replicates(cs, n),
                levels: Vec::new(),
            })
            .collect(),
        reference,
        comparisons,
        factors: Vec::new(),
        batches: cs
            .iter()
            .map(|c| Batch {
                file: c.file.clone(),
                sha256: c.sha256.clone(),
                batch: if c.batch.is_empty() {
                    DEFAULT_BATCH.into()
                } else {
                    c.batch.clone()
                },
            })
            .collect(),
    };
    d.normalize();
    d
}

fn samples_all(cs: &[Sample]) -> Vec<&Sample> {
    cs.iter().filter(|c| c.role() == "sample").collect()
}

fn push(out: &mut Vec<Warning>, code: &'static str, severity: &'static str, name: &str) {
    let a = Warning {
        code,
        severity,
        file: None,
        series: name.to_string(),
        column: String::new(),
        experiment: String::new(),
        reactor: String::new(),
    };
    if !out.contains(&a) {
        out.push(a);
    }
}

/// The batch of a file: the one the design says (by SHA-256 when both are known, else by name), else the default.
pub fn batch_of<'a>(d: &'a Design, file: &str, sha256: &str) -> &'a str {
    d.batches
        .iter()
        .find(|l| {
            if !l.sha256.is_empty() && !sha256.is_empty() {
                l.sha256 == sha256
            } else {
                l.file == file
            }
        })
        .map_or(DEFAULT_BATCH, |l| l.batch.as_str())
}

/// A QC before the first sample and another after the last one, in the order of injection. While that order is not known (0), only a batch with no QC at all lacks them.
fn qc_at_both_ends(files: &[&Sample]) -> bool {
    let is_sample = |c: &&Sample| matches!(c.role(), "sample" | "t0");
    let (Some(first), Some(last)) = (
        files.iter().position(is_sample),
        files.iter().rposition(is_sample),
    ) else {
        return true;
    };
    if files.iter().any(|c| c.order == 0) {
        return files.iter().any(|c| c.kind == "qc");
    }
    files[..first].iter().any(|c| c.kind == "qc")
        && files[last + 1..].iter().any(|c| c.kind == "qc")
}

/// What the design lacks, as codes: `fewReplicates` (warning, per condition), `batchNoQc` (warning, per batch), `emptyComparison` (error, per
/// condition without sample files used by a comparison) and `refMissing` (error, "all against the reference" without a known reference).
pub fn validate(d: &Design, cs: &[Sample]) -> Vec<Warning> {
    let mut out = Vec::new();
    for c in &d.conditions {
        let n = replicates(cs, &c.name);
        if n > 0 && n < MIN_REPLICATES {
            push(&mut out, "fewReplicates", "warning", &c.name);
        }
    }
    let mut names: Vec<&str> = Vec::new();
    for c in cs {
        let b = batch_of(d, &c.file, &c.sha256);
        if !names.contains(&b) {
            names.push(b);
        }
    }
    for b in names {
        let mut files: Vec<&Sample> = cs
            .iter()
            .filter(|c| batch_of(d, &c.file, &c.sha256) == b)
            .collect();
        crate::sortc::slice_by(&mut files, |x, y| {
            (x.order, &x.file).cmp(&(y.order, &y.file))
        });
        if !qc_at_both_ends(&files) {
            push(&mut out, "batchNoQc", "warning", b);
        }
    }
    let empty = |name: &str| samples(cs, name).is_empty();
    for cmp in &d.comparisons {
        match cmp {
            DesignComparison::Pair(a, b) => {
                for n in [a, b] {
                    if empty(n) {
                        push(&mut out, "emptyComparison", "error", n);
                    }
                }
            }
            DesignComparison::VsReference => match &d.reference {
                None => push(&mut out, "refMissing", "error", ""),
                Some(r) => {
                    for n in std::iter::once(r).chain(d.conditions.iter().map(|c| &c.name)) {
                        if empty(n) {
                            push(&mut out, "emptyComparison", "error", n);
                        }
                    }
                }
            },
        }
    }
    out
}

/// The bindings: `op` is `propose` (a `samples/1`), `validate` (`{"design","samples"}`), `canonical` or `digest` (a `design/1`); JSON in, JSON out.
pub fn route(op: &str, input: &str) -> Result<String> {
    match op {
        "propose" => Ok(to_json(&propose(&crate::samples::from_json(
            input.as_bytes(),
        )?))),
        "validate" => {
            let v = crate::json::parse(input.as_bytes())?;
            let bad = || Error::new("error.badDesign");
            let d = json::read(v.get("design").ok_or_else(bad)?)?;
            let cs = crate::samples::from_value(v.get("samples").ok_or_else(bad)?)?;
            Ok(crate::samples::validate_json(&validate(&d, &cs)))
        }
        "canonical" => Ok(to_json(&from_json(input.as_bytes())?)),
        "digest" => Ok(digest(&from_json(input.as_bytes())?)),
        _ => Err(Error::new("error.badDesign").with("op", op)),
    }
}
