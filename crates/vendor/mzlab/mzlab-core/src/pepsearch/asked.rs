//! What a request asks: the settings of the search and the shape of the answer. A value that is not given is the one of `Settings::standard`; the
//! tolerances that are not given follow the resolution of the run.

use super::digest::Enzyme;
use super::settings::{ModRule, Settings, Tolerance};
use crate::error::{Error, Result};
use crate::peptide::Series;
use crate::routes::Query;

/// Tolerances of a run at unit resolution: the half width mzLab reads its m/z with (`iteminfo`).
const LOW: Tolerance = Tolerance::Da(0.5);

#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Shape {
    Json,
    /// One line for each spectrum, or for each peptide.
    Spectra,
    Peptides,
}

pub(crate) struct Asked {
    pub settings: Settings,
    /// The rules as they were written, fixed and variable.
    pub rules: [Vec<String>; 2],
    /// Which tolerances the run chose: precursor, fragment.
    pub chosen: [bool; 2],
    /// The highest error rate listed.
    pub q: f64,
    /// Decoys are listed too.
    pub decoys: bool,
    pub shape: Shape,
}

fn bad(name: &str, value: impl ToString) -> Error {
    Error::new("err.request.badValue")
        .with("name", name)
        .with("value", value)
}

pub(crate) fn whole(q: &Query, name: &str) -> Result<Option<usize>> {
    match q.num(name)? {
        None => Ok(None),
        Some(v) if v.fract() == 0.0 && (0.0..=1000.0).contains(&v) => Ok(Some(v as usize)),
        Some(v) => Err(bad(name, v)),
    }
}

/// `7-50`, or one number for both ends.
pub(crate) fn range(q: &Query, name: &str) -> Result<Option<(usize, usize)>> {
    let Some(text) = q.some(name) else {
        return Ok(None);
    };
    let (a, b) = text.split_once('-').unwrap_or((text, text));
    match (a.trim().parse(), b.trim().parse()) {
        (Ok(a), Ok(b)) if a <= 1000 && b <= 1000 => Ok(Some((a, b))),
        _ => Err(bad(name, text)),
    }
}

/// `10ppm`, `0.5Da`.
fn tolerance(q: &Query, name: &str) -> Result<Option<Tolerance>> {
    let Some(text) = q.some(name) else {
        return Ok(None);
    };
    let low = text.trim().to_ascii_lowercase();
    let read = |unit: &str| low.strip_suffix(unit)?.trim().parse::<f64>().ok();
    let ppm = read("ppm").map(Tolerance::Ppm);
    match ppm.or_else(|| read("da").map(Tolerance::Da)) {
        Some(t) => Ok(Some(t)),
        None => Err(bad(name, text)),
    }
}

/// Rules with `;` between them; `none` or an empty text is no rule.
pub(crate) fn rules(q: &Query, name: &str, standard: &[&str]) -> Vec<String> {
    match q.get(name).map(str::trim) {
        None => standard.iter().map(ToString::to_string).collect(),
        Some("none") => vec![],
        Some(text) => {
            let each = text.split(';').map(str::trim);
            each.filter(|t| !t.is_empty()).map(String::from).collect()
        }
    }
}

fn series(q: &Query) -> Result<Option<Vec<Series>>> {
    let Some(text) = q.some("series") else {
        return Ok(None);
    };
    let asked: Vec<&str> = text.split(',').map(str::trim).collect();
    let known = |a: &str| Series::ALL.iter().any(|s| s.name() == a);
    match asked.iter().find(|a| !known(a)) {
        Some(odd) => Err(bad("series", *odd)),
        None => Ok(Some(
            Series::ALL
                .into_iter()
                .filter(|s| asked.contains(&s.name()))
                .collect(),
        )),
    }
}

impl Asked {
    /// `sharp`: whether the survey and the product-ion scans of the run are high resolution.
    pub fn of(q: &Query, sharp: (bool, bool)) -> Result<Asked> {
        Asked::from(q, sharp, (Settings::standard()?, "peptides"))
    }

    #[cfg(feature = "ms2annot")]
    /// Of a search of glycopeptides: heavier ions with more charges on shorter chains.
    pub fn glyco(q: &Query, sharp: (bool, bool)) -> Result<Asked> {
        let name = q.some("motif").unwrap_or("NXS/T");
        let known = super::Motif::ALL
            .iter()
            .find(|m| m.0.eq_ignore_ascii_case(name));
        let s = Settings {
            motif: Some(known.ok_or_else(|| bad("motif", name))?.1),
            length: (6, 40),
            charges: (2, 6),
            isotopes: 3,
            depth: 12,
            series: vec![Series::B, Series::C, Series::Y, Series::ZDot],
            ..Settings::standard()?
        };
        Asked::from(q, sharp, (s, "glycopeptides"))
    }

    /// `standard`: what holds when nothing is asked, and the name of the second table.
    fn from(q: &Query, sharp: (bool, bool), standard: (Settings, &str)) -> Result<Asked> {
        let (mut s, second) = standard;
        if let Some(name) = q.some("enzyme") {
            s.enzyme = Enzyme::named(name).ok_or_else(|| bad("enzyme", name))?;
        }
        s.missed = whole(q, "missed")?.unwrap_or(s.missed);
        s.length = range(q, "length")?.unwrap_or(s.length);
        let fixed = rules(q, "fixed", &["Carbamidomethyl@C"]);
        let variable = rules(q, "variable", &["Oxidation@M", "Acetyl@protein:N-term"]);
        let read = |v: &[String]| v.iter().map(|t| ModRule::parse(t)).collect::<Result<_>>();
        (s.fixed, s.variable) = (read(&fixed)?, read(&variable)?);
        s.max_variable = whole(q, "maxvar")?.unwrap_or(s.max_variable);
        let given = [tolerance(q, "prec")?, tolerance(q, "frag")?];
        s.precursor = given[0].unwrap_or(if sharp.0 { s.precursor } else { LOW });
        s.fragment = given[1].unwrap_or(if sharp.1 { s.fragment } else { LOW });
        if let Some(n) = whole(q, "isotopes")? {
            s.isotopes = u8::try_from(n).unwrap_or(u8::MAX);
        }
        if let Some((a, b)) = range(q, "charges")? {
            s.charges = (a as i32, b as i32);
        }
        s.series = series(q)?.unwrap_or(s.series);
        s.depth = whole(q, "depth")?.unwrap_or(s.depth);
        s.min_ions = whole(q, "minions")?.unwrap_or(s.min_ions);
        s.check()?;
        let rate = q.num("q")?.unwrap_or(0.01);
        if !(rate > 0.0 && rate <= 1.0) {
            return Err(bad("q", rate));
        }
        let shape = match (q.some("format"), q.some("table")) {
            (None | Some("json"), None) => Shape::Json,
            (Some("csv"), None | Some("spectra")) => Shape::Spectra,
            (Some("csv"), Some(t)) if t == second => Shape::Peptides,
            (Some("csv" | "json") | None, Some(t)) => return Err(bad("table", t)),
            (Some(f), _) => return Err(bad("format", f)),
        };
        Ok(Asked {
            settings: s,
            rules: [fixed, variable],
            chosen: [given[0].is_none(), given[1].is_none()],
            q: rate,
            decoys: q.some("decoys").is_some_and(|v| v != "0"),
            shape,
        })
    }
}
