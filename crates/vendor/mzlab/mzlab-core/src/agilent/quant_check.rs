//! An Agilent method folder `*.m` against the `.D` run that is open (`method/1` of both): the rows of the check table of the Method window, as `methodcheck` writes them.
//! A `.m` is a data-analysis method (it holds no acquisition settings), so the only link to a run is the method file name the run records and the ions the method
//! looks for. The ions are compared only where the names allow: the run names a method file with the stem of the folder. Otherwise one `na` row says why.

use crate::error::Result;
use crate::json::{self, fmt_g, Out, Value};
use crate::methodcheck::{write_rows, Cell, Param, Row};

/// Two m/z are the same ion when they differ by less than this (unit mass resolution of a single quadrupole).
const ION_TOL: f64 = 0.5;

/// `a/b/Method X.M` -> `method x`: the stem of a folder or file name, lower case.
fn stem(name: &str) -> String {
    let base = name
        .rsplit(['/', '\\'])
        .find(|p| !p.is_empty())
        .unwrap_or(name);
    let cut = base
        .rfind('.')
        .filter(|&i| i > 0)
        .map_or(base, |i| &base[..i]);
    cut.to_lowercase()
}

fn msg(key: &'static str, ps: Vec<(&'static str, Param)>) -> Cell {
    Cell::M(key, ps)
}

fn list(v: &[f64]) -> String {
    v.iter().map(|x| fmt_g(*x)).collect::<Vec<_>>().join(", ")
}

/// The m/z the run was set to record: the SIM ions of every group, or the mass range of a scan run.
enum Run {
    Sim(Vec<f64>),
    Range(f64, f64),
}

fn run_of(doc: &Value) -> Option<Run> {
    let exps = doc
        .get("ms")?
        .get("periods")?
        .arr()
        .first()?
        .get("experiments")?
        .arr()
        .to_vec();
    let mut ions = Vec::new();
    for e in &exps {
        for p in e.get("parameters").map(Value::arr).unwrap_or_default() {
            let id = p.get("id").and_then(Value::str).unwrap_or("");
            if id.starts_with("ion") {
                ions.extend(p.get("value").and_then(Value::f64));
            }
        }
    }
    if !ions.is_empty() {
        return Some(Run::Sim(ions));
    }
    let r = exps.iter().find_map(|e| e.get("mz")).map(Value::arr)?;
    Some(Run::Range(r.first()?.f64()?, r.get(1)?.f64()?))
}

/// The ions of a compound: its target m/z (when the method sets one) and its qualifier ions, each once.
fn ions_of(c: &Value) -> Vec<f64> {
    let mut v: Vec<f64> = c
        .get("mz")
        .and_then(Value::f64)
        .filter(|x| *x > 0.0)
        .into_iter()
        .collect();
    for i in c.get("ions").map(Value::arr).unwrap_or_default() {
        if let Some(x) = i.get("mz").and_then(Value::f64).filter(|x| *x > 0.0)
            && !v.iter().any(|y| (y - x).abs() < 1e-9)
        {
            v.push(x);
        }
    }
    v
}

/// The rows for the method folder `m_name` (`m_doc`, from `metodo_m`) against `run_doc`, the `method/1` of the run.
pub fn check_run(m_name: &str, m_doc: &Value, run_doc: &Value) -> Vec<Row> {
    let file = run_doc
        .get("sample")
        .and_then(|s| s.get("method_file"))
        .and_then(Value::str)
        .filter(|t| !t.trim().is_empty());
    let same = file.is_some_and(|f| stem(f) == stem(m_name));
    let mut rows = vec![Row {
        what: msg("chk.mFile", vec![]),
        method: Cell::S(m_name.to_string()),
        data: file.map_or_else(
            || msg("chk.absentFile", vec![]),
            |f| Cell::S(f.rsplit(['/', '\\']).next().unwrap_or(f).to_string()),
        ),
        status: if same { "ok" } else { "na" },
    }];
    if !same {
        return rows;
    }
    let Some(run) = run_of(run_doc) else {
        rows.push(Row {
            what: msg("chk.mIons", vec![]),
            method: msg("chk.present", vec![]),
            data: msg("chk.notDecodable", vec![]),
            status: "na",
        });
        return rows;
    };
    let comps = m_doc
        .get("quantification")
        .and_then(|q| q.get("compounds"))
        .map(Value::arr)
        .unwrap_or_default();
    for c in comps {
        let ions = ions_of(c);
        if ions.is_empty() {
            continue;
        }
        let miss: Vec<f64> = ions
            .iter()
            .copied()
            .filter(|x| match &run {
                Run::Sim(s) => !s.iter().any(|y| (y - x).abs() <= ION_TOL),
                Run::Range(lo, hi) => *x < lo - ION_TOL || *x > hi + ION_TOL,
            })
            .collect();
        let data = match (&run, miss.is_empty()) {
            (Run::Sim(_), true) => msg("chk.mInSim", vec![]),
            (Run::Sim(_), false) => msg("chk.mNotInSim", vec![("ions", Param::S(list(&miss)))]),
            (Run::Range(lo, hi), true) => msg(
                "chk.mInRange",
                vec![("lo", Param::S(fmt_g(*lo))), ("hi", Param::S(fmt_g(*hi)))],
            ),
            (Run::Range(lo, hi), false) => msg(
                "chk.mOutRange",
                vec![
                    ("lo", Param::S(fmt_g(*lo))),
                    ("hi", Param::S(fmt_g(*hi))),
                    ("ions", Param::S(list(&miss))),
                ],
            ),
        };
        let name = c.get("name").and_then(Value::str).unwrap_or("?");
        rows.push(Row {
            what: Cell::S(name.to_string()),
            method: Cell::S(list(&ions)),
            data,
            status: if miss.is_empty() { "ok" } else { "diff" },
        });
    }
    rows
}

/// The rows as JSON (`[{what, method, data, status}]`, the bytes of `check_against`) from the two documents as text.
pub fn check_json(m_name: &str, m_doc: &str, run_doc: &str) -> Result<String> {
    let rows = check_run(
        m_name,
        &json::parse(m_doc.as_bytes())?,
        &json::parse(run_doc.as_bytes())?,
    );
    let mut o = Out::default();
    write_rows(&rows, &mut o);
    Ok(o.0)
}

#[cfg(test)]
#[path = "quant_check_tests.rs"]
mod tests;
