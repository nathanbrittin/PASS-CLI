//! Read-only audit of handwritten assignments. The report uses source lines and
//! retains the original cells alongside calculated fields and stable finding codes.

use crate::adduct_table::{ion_terms, names};
use crate::elements::{fmt, mass, Formula};
use crate::error::{Error, Result};
use crate::formula_any::{parse_formula_any, plain_counts};
use crate::ionpattern::ion_counts;
use crate::json::{round, Out, Value};
use crate::search_box::smiles::formula_of;
use std::collections::HashMap;

fn number(text: &str) -> Option<f64> {
    text.replace(',', ".")
        .parse::<f64>()
        .ok()
        .filter(|n| n.is_finite())
}

fn ion(text: &str) -> Option<&'static str> {
    let compact: String = plain_counts(text).split_whitespace().collect();
    let s = compact.replace(['−', '–', '⁻'], "-").replace('⁺', "+");
    names().find(|name| {
        let (body, charge) = name[1..].split_once(']').unwrap();
        s.eq_ignore_ascii_case(name)
            || s.eq_ignore_ascii_case(&format!("{body}{charge}"))
            || (body != "M"
                && (s.eq_ignore_ascii_case(body)
                    || s.eq_ignore_ascii_case(&format!("[{body}]"))
                    || body
                        .strip_prefix('M')
                        .is_some_and(|b| s.eq_ignore_ascii_case(b))))
    })
}

fn mz(m: f64, adduct: &str) -> f64 {
    let (n, shift, z) = ion_terms(adduct).unwrap();
    (m * f64::from(n) + shift) / f64::from(z.abs())
}

fn error_ppm(observed: f64, expected: f64) -> f64 {
    (observed - expected) / expected * 1e6
}

fn hint(f: &str, m: f64, observed: f64, ppm: f64) -> Option<&'static str> {
    std::iter::once(("neutral", m))
        .chain(names().map(|a| (a, mz(m, a))))
        .filter(|(a, v)| {
            *v > 0.
                && error_ppm(observed, *v).abs() <= ppm
                && (*a == "neutral" || ion_counts(f, a).is_ok())
        })
        .min_by(|(_, a), (_, b)| (observed - a).abs().total_cmp(&(observed - b).abs()))
        .map(|(a, _)| a)
}

fn formula(s: &str) -> Option<Formula> {
    let f = parse_formula_any(s).ok()?;
    // Leave room for dimers and adduct atoms in ion_counts' signed counts.
    f.iter()
        .all(|(_, n)| (1..=i64::MAX as u64 / 3).contains(n))
        .then_some(f)
}

#[derive(Default)]
struct Check {
    formula: String,
    drawn: Option<String>,
    ion: Option<&'static str>,
    calculated: Option<f64>,
    ppm: Option<f64>,
    hint: Option<&'static str>,
    unexplained: Vec<String>,
    duplicate: Option<usize>,
    findings: Vec<&'static str>,
}

impl Check {
    fn examine<'a>(&mut self, cell: impl Fn(&str) -> &'a str, tolerance: f64) {
        if cell("name").is_empty() {
            self.findings.push("missing_name");
        }
        let smiles = cell("smiles");
        self.drawn = formula_of(smiles);
        if !smiles.is_empty() && self.drawn.is_none() {
            self.findings.push("invalid_smiles");
        }
        let measured = number(cell("mz")).filter(|v| *v > 0.);
        if measured.is_none() {
            self.findings.push("invalid_mz");
        }
        self.ion = ion(cell("ion"));
        if self.ion.is_none() {
            self.findings.push("invalid_ion");
        }
        let written = cell("formula");
        let source = if written.is_empty() {
            self.drawn.as_deref().unwrap_or("")
        } else {
            written
        };
        let Some(f) = formula(source) else {
            self.findings.push("invalid_formula");
            return;
        };
        self.formula = fmt(&f);
        if self.drawn.as_ref().is_some_and(|s| s != &self.formula) {
            self.findings.push("formula_mismatch");
        }
        let Some(adduct) = self.ion else { return };
        let Ok((atoms, _)) = ion_counts(&self.formula, adduct) else {
            self.findings.push("impossible_ion");
            return;
        };
        let m = mass(&f);
        let expected = mz(m, adduct);
        if expected <= 0. || !atoms.values().any(|&n| n > 0) {
            self.findings.push("impossible_ion");
            return;
        }
        self.calculated = Some(expected);
        if let Some(obs) = measured {
            let ppm = error_ppm(obs, expected);
            self.ppm = ppm.is_finite().then_some(ppm);
            if ppm.abs() > tolerance {
                self.findings.push("mass_error");
                self.hint = hint(&self.formula, m, obs, tolerance);
            }
        }
        for part in cell("fragments")
            .split([',', ';', '|', ' ', '\n'])
            .filter(|s| !s.is_empty())
        {
            let possible = formula(part.trim_end_matches(['+', '-', '−'])).is_some_and(|g| {
                g.iter()
                    .all(|(e, n)| atoms.get(e).is_some_and(|&k| k >= *n as i64))
            });
            if !possible {
                self.unexplained.push(part.to_string());
            }
        }
        if !self.unexplained.is_empty() {
            self.findings.push("unexplained_fragments");
        }
    }
}

fn strings(o: &mut Out, items: &[impl AsRef<str>]) {
    o.raw("[");
    for (i, s) in items.iter().enumerate() {
        if i > 0 {
            o.raw(",");
        }
        o.str(s.as_ref());
    }
    o.raw("]");
}

fn optional(o: &mut Out, s: Option<&str>) {
    if let Some(s) = s {
        o.str(s);
    } else {
        o.raw("null");
    }
}

impl Check {
    fn write(&self, o: &mut Out, line: usize, cells: &[String]) {
        o.raw("{\"line\":").int(line as i64).raw(",\"cells\":");
        strings(o, cells);
        o.raw(",\"formula\":")
            .str(&self.formula)
            .raw(",\"smiles_formula\":");
        optional(o, self.drawn.as_deref());
        o.raw(",\"ion\":");
        optional(o, self.ion);
        o.raw(",\"calculated_mz\":")
            .opt(self.calculated.map(|x| round(x, 8)))
            .raw(",\"error_ppm\":")
            .opt(self.ppm.map(|x| round(x, 6)))
            .raw(",\"hint\":");
        optional(o, self.hint);
        o.raw(",\"unexplained_count\":")
            .int(self.unexplained.len() as i64)
            .raw(",\"unexplained\":");
        strings(o, &self.unexplained);
        o.raw(",\"duplicate_line\":")
            .opt(self.duplicate.map(|l| l as f64))
            .raw(",\"findings\":");
        strings(o, &self.findings);
        o.raw("}");
    }
}

fn header(s: &str) -> String {
    let key = s.to_ascii_lowercase().replace([' ', '/', '_', '-'], "");
    match key.as_str() {
        "measuredmz" | "observedmz" => "mz".into(),
        "adduct" => "ion".into(),
        "retentiontime" | "rt(min)" => "rt".into(),
        "molecularformula" => "formula".into(),
        _ => key,
    }
}

pub(super) fn report(v: &Value) -> Result<String> {
    let tolerance = match v.get("ppm") {
        None => 5.,
        Some(x) => x
            .f64()
            .filter(|t| (0.0..=100.).contains(t))
            .ok_or_else(|| Error::new("err.subxic.ppm"))?,
    };
    let csv = v
        .get("csv")
        .and_then(Value::str)
        .ok_or_else(|| Error::new("error.molecules.badJson"))?;
    let mut rows = super::table(csv).into_iter();
    let missing = || Error::new("error.molecules.noColumn");
    let (_, head) = rows.next().ok_or_else(missing)?;
    let mut columns = HashMap::new();
    for (i, h) in head.iter().enumerate() {
        let key = header(h);
        if matches!(
            key.as_str(),
            "name" | "formula" | "smiles" | "ion" | "mz" | "rt" | "fragments"
        ) && columns.insert(key, i).is_some()
        {
            return Err(Error::new("error.molecules.badColumn"));
        }
    }
    if !["name", "ion", "mz"]
        .iter()
        .all(|s| columns.contains_key(*s))
        || !(columns.contains_key("formula") || columns.contains_key("smiles"))
    {
        return Err(missing());
    }
    let mut out = Out::default();
    out.raw("{\"tolerance_ppm\":")
        .num(tolerance)
        .raw(",\"header\":");
    strings(&mut out, &head);
    out.raw(",\"rows\":[");
    let mut first = HashMap::new();
    for (i, (line, cells)) in rows.enumerate() {
        let cell = |s: &str| {
            columns
                .get(s)
                .and_then(|&j| cells.get(j))
                .map_or("", String::as_str)
        };
        let mut check = Check::default();
        if cells.len() != head.len() {
            check.findings.push("column_count");
        }
        check.examine(cell, tolerance);
        if !cell("rt").is_empty() {
            match number(cell("rt")).filter(|x| *x >= 0.) {
                None => check.findings.push("invalid_rt"),
                Some(rt) if check.calculated.is_some() => {
                    let key = (check.formula.clone(), check.ion, rt.abs().to_bits());
                    let prior = *first.entry(key).or_insert(line);
                    if prior != line {
                        check.duplicate = Some(prior);
                        check.findings.push("duplicate_ion_rt");
                    }
                }
                _ => {}
            }
        }
        if i > 0 {
            out.raw(",");
        }
        check.write(&mut out, line, &cells);
    }
    out.raw("]}");
    Ok(out.0)
}
