//! What a request asks of an extraction. With a library only the tolerances and the error rate; with a FASTA file the digestion and the modifications too.

use super::run::Params;
use crate::error::{Error, Result};
use crate::pepsearch::asked::{range, rules, whole};
use crate::pepsearch::{Enzyme, ModRule, Settings};
use crate::proteins::Choices;
use crate::routes::Query;

#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Shape {
    Json,
    /// A table of the answer (`table`).
    Csv(&'static str),
}

/// What the peptides of a FASTA file are like.
pub(super) struct Digestion {
    pub settings: Settings,
    /// The rules as they were written, fixed and variable.
    pub rules: [Vec<String>; 2],
}

pub(super) struct Asked {
    pub params: Params,
    /// What the list of the proteins is like.
    pub choices: Choices,
    pub digestion: Option<Digestion>,
    pub shape: Shape,
}

/// Members that only a FASTA file has a use for.
const OF_FASTA: [&str; 7] = [
    "enzyme", "missed", "length", "fixed", "variable", "maxvar", "charges",
];

fn bad(name: &str, value: impl ToString) -> Error {
    Error::new("err.request.badValue")
        .with("name", name)
        .with("value", value)
}

/// `20ppm` or `20`.
fn ppm(q: &Query, name: &str, standard: f64) -> Result<f64> {
    let Some(text) = q.some(name) else {
        return Ok(standard);
    };
    let low = text.trim().to_ascii_lowercase();
    let value = low.strip_suffix("ppm").unwrap_or(&low).trim().parse();
    match value {
        Ok(v) if (1.0..=100.0).contains(&v) => Ok(v),
        _ => Err(bad(name, text)),
    }
}

fn digestion(q: &Query) -> Result<Digestion> {
    let mut s = Settings::standard()?;
    if let Some(name) = q.some("enzyme") {
        s.enzyme = Enzyme::named(name).ok_or_else(|| bad("enzyme", name))?;
    }
    s.missed = whole(q, "missed")?.unwrap_or(1);
    s.length = range(q, "length")?.unwrap_or((7, 30));
    let fixed = rules(q, "fixed", &["Carbamidomethyl@C"]);
    let variable = rules(q, "variable", &["Oxidation@M", "Acetyl@protein:N-term"]);
    let read = |v: &[String]| v.iter().map(|t| ModRule::parse(t)).collect::<Result<_>>();
    (s.fixed, s.variable) = (read(&fixed)?, read(&variable)?);
    s.max_variable = whole(q, "maxvar")?.unwrap_or(1);
    let (a, b) = range(q, "charges")?.unwrap_or((2, 3));
    s.charges = (a as i32, b as i32);
    s.check()?;
    Ok(Digestion {
        settings: s,
        rules: [fixed, variable],
    })
}

impl Asked {
    pub fn of(q: &Query, fasta: bool, threads: usize) -> Result<Asked> {
        if !fasta && let Some(name) = OF_FASTA.iter().find(|n| q.some(n).is_some()) {
            // a library says all of this itself
            return Err(bad(name, q.some(name).unwrap_or("")));
        }
        let standard = Params::default();
        let rate = q.num("q")?.unwrap_or(standard.q);
        if !(rate > 0.0 && rate <= 0.1) {
            return Err(bad("q", rate));
        }
        let shape = match (q.some("format"), q.some("table")) {
            (None | Some("json"), None) => Shape::Json,
            (Some("csv"), None | Some("precursors")) => Shape::Csv("precursors"),
            (Some("csv"), Some("proteins")) => Shape::Csv("proteins"),
            (Some("csv"), Some("runs")) => Shape::Csv("runs"),
            (Some("csv"), Some("library")) => Shape::Csv("library"),
            (Some("csv" | "json") | None, Some(t)) => return Err(bad("table", t)),
            (Some(f), _) => return Err(bad("format", f)),
        };
        Ok(Asked {
            params: Params {
                fragment: ppm(q, "frag", standard.fragment)?,
                survey: ppm(q, "prec", standard.survey)?,
                q: rate,
                threads,
                ..standard
            },
            choices: Choices::of(q, None)?,
            digestion: fasta.then(|| digestion(q)).transpose()?,
            shape,
        })
    }
}
