//! The request of `/api/msn_grafo` and the one function that answers it: the query becomes the options of the graph and the grouping of the
//! tree, the scans and their spectra become the `msn-graph/1`. Used by the `.wasm` module of the page and by the command line, so both
//! write the same bytes.

use super::{
    build, json, read, with_adduct, with_rules, Expectation, Graph, Input, Kept, Options,
    RuleParams,
};
use crate::error::{Error, Result};
use crate::idxread::Scan;
use crate::json::parse;
use crate::msntree_build::{Grouping, Tol, Tree};
use crate::source::Scansioni;

fn number(get: &dyn Fn(&str) -> Option<String>, k: &str, por: f64) -> Result<f64> {
    match get(k).filter(|v| !v.is_empty()) {
        None => Ok(por),
        Some(v) => v
            .parse::<f64>()
            .ok()
            .filter(|x| x.is_finite() && *x >= 0.0)
            .ok_or_else(|| Error::new("err.request.badNumber").with("name", k)),
    }
}

/// `nom` (or absent), `0.01` (Da) or `10ppm`, as `msn_tree` reads `tol`. A copy of `msnroute::tol_of`: sharing it moves the code of the engine,
/// whose `.wasm` has no room to spare.
fn tol_di(v: Option<&str>) -> Result<Tol> {
    let Some(t) = v.filter(|t| !t.is_empty() && *t != "nom") else {
        return Ok(Tol::Nominale);
    };
    let (num, ppm) = match t.strip_suffix("ppm") {
        Some(n) => (n, true),
        None => (t, false),
    };
    match num.trim().parse::<f64>() {
        Ok(x) if x > 0.0 && x.is_finite() && ppm => Ok(Tol::Ppm(x)),
        Ok(x) if x > 0.0 && x.is_finite() => Ok(Tol::Da(x)),
        _ => Err(Error::new("err.msn.tol").with("tol", t)),
    }
}

/// `[{"mz": 195.0877, "formula": "C10H11N4O2+"}, ...]`: the formulas the user chose among the candidates.
fn choices(text: &str) -> Result<Vec<(f64, String)>> {
    let bad = || Error::new("err.request.badNumber").with("name", "choices");
    let v = parse(text.as_bytes()).map_err(|_| bad())?;
    v.arr()
        .iter()
        .map(|s| {
            let mz = s.get("mz").and_then(|x| x.f64()).ok_or_else(bad)?;
            let f = s.get("formula").and_then(|x| x.str()).ok_or_else(bad)?;
            Ok((mz, f.to_string()))
        })
        .collect()
}

/// `[["loss_h2o","H2O",0], ...]`: the expectations of the structure (`Expectation`: rule, formula, 1 = ion), computed by the `.wasm` `msngrafo`.
fn attese(text: &str) -> Result<Vec<Expectation>> {
    let bad = || Error::new("err.request.badNumber").with("name", "expected");
    let v = parse(text.as_bytes()).map_err(|_| bad())?;
    v.arr()
        .iter()
        .map(|a| {
            let field = |i: usize| a.at(i).and_then(|x| x.str()).map(String::from);
            Ok(Expectation {
                rule: field(0).ok_or_else(bad)?,
                formula: field(1).ok_or_else(bad)?,
                ione: a.at(2).and_then(|x| x.f64()).ok_or_else(bad)? != 0.0,
            })
        })
        .collect()
}

/// The options and the grouping of a request; `get(name)` is the value of a parameter, the defaults are those of `Opzioni::default()`.
pub fn from_request(get: &dyn Fn(&str) -> Option<String>) -> Result<(Options, Grouping)> {
    let d = Options::default();
    let text = |k: &str| get(k).filter(|v| !v.is_empty());
    let o = Options {
        ppm_formula: number(get, "ppm_formula", d.ppm_formula)?,
        mz_low: number(get, "low_mz", d.mz_low)?,
        ppm_low: number(get, "low_ppm", d.ppm_low)?,
        evidence_min: number(get, "min_evidence", d.evidence_min as f64)? as usize,
        isotopi: get("isotopes").as_deref() == Some("1"),
        retain_source: get("loss_groups").as_deref() == Some("1"),
        activation: text("activation"),
        formula: text("formula").map(|f| with_adduct(&f, &text("adduct").unwrap_or_default())),
        smiles: text("smiles"),
        molfile: text("molfile"),
        choices: text("choices").map_or(Ok(vec![]), |t| choices(&t))?,
        attese: text("expected").map_or(Ok(vec![]), |t| attese(&t))?,
        regole: if get("rules").as_deref() == Some("1") {
            let r = RuleParams::default();
            Some(RuleParams {
                cutoff_q: number(get, "cutoff_q", r.cutoff_q)?,
                toll_mda: number(get, "loss_tol_mda", r.toll_mda)?,
            })
        } else {
            None
        },
        ..d
    };
    let r = Grouping {
        tol: tol_di(text("tol").as_deref())?,
        energies: get("ce").as_deref() != Some("0"),
    };
    Ok((o, r))
}

/// The graph of the scans of a file and its `msn-graph/1`; `name` and `sha` (SHA-256 of its `.mzidx`) go in the `source`.
pub fn graph_json<M: Scansioni + ?Sized>(
    scans: &[Scan],
    m: &mut M,
    (name, sha): (&str, &str),
    (o, r): (&Options, &Grouping),
) -> Result<(Graph, String)> {
    let (mut graph, json, tree) = graph_json_with_tree(scans, m, (name, sha), (o, r))?;
    if o.retain_source {
        graph.kept = Some(Box::new(Kept {
            tree,
            scans: scans.iter().map(Into::into).collect(),
            sha256_idx: sha.to_string(),
        }));
    }
    Ok((graph, json))
}

/// Keep the acquisition tree behind the graph's measurements for scan-path checks.
/// The tree moves out of the same read that populated the graph and stays out of the JSON.
pub fn graph_json_with_tree<M: Scansioni + ?Sized>(
    scans: &[Scan],
    m: &mut M,
    (name, sha): (&str, &str),
    (o, r): (&Options, &Grouping),
) -> Result<(Graph, String, Tree)> {
    let l = read(scans, m, r, o.budget)?;
    let g = build(
        &Input {
            tree: &l.tree,
            ms1: l.ms1.as_ref(),
            spettri: &l.spettri,
            widths: &l.larghezze,
            polarita: l.polarita,
        },
        o,
    );
    let j = json(&g, o, Some((name, sha)));
    let j = match &o.regole {
        Some(p) => with_rules(&j, &g, o, p),
        None => j,
    };
    Ok((g, j, l.tree))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn con(q: &'static str) -> Result<(Options, Grouping)> {
        let q = crate::routes::Query::parse(q);
        from_request(&|k| q.get(k).map(String::from))
    }

    #[test]
    fn an_empty_request_has_the_defaults() {
        let (o, r) = con("").unwrap();
        assert_eq!(o, Options::default());
        assert_eq!(r, Grouping::default());
    }

    #[test]
    fn the_parameters_of_the_page_are_read() {
        let q = "formula=C8H11N4O2%2B&ppm_formula=5&min_evidence=2&isotopes=1&activation=hcd&tol=10ppm&ce=0\
                 &choices=%5B%7B%22mz%22%3A195.0877%2C%22formula%22%3A%22C8H11N4O2%2B%22%7D%5D";
        let (o, r) = con(q).unwrap();
        assert_eq!(o.formula.as_deref(), Some("C8H11N4O2+"));
        assert_eq!((o.ppm_formula, o.evidence_min, o.isotopi), (5.0, 2, true));
        assert_eq!(o.activation.as_deref(), Some("hcd"));
        assert_eq!(o.choices, [(195.0877, "C8H11N4O2+".to_string())]);
        assert_eq!((r.tol, r.energies), (Tol::Ppm(10.0), false));
    }

    #[test]
    fn a_neutral_formula_takes_the_adduct_of_the_request() {
        let formula = |q| con(q).unwrap().0.formula;
        let neutral = formula("formula=C8H10N4O2&adduct=%5BM%2BNa%5D%2B");
        assert_eq!(neutral.as_deref(), Some("C8H10N4O2 [M+Na]+"));
        let ion = formula("formula=C8H11N4O2%2B&adduct=%5BM%2BNa%5D%2B");
        assert_eq!(ion.as_deref(), Some("C8H11N4O2+"));
        assert_eq!(formula("adduct=%5BM%2BNa%5D%2B"), None);
    }

    #[test]
    fn a_bad_number_or_choice_is_a_keyed_error() {
        for q in [
            "ppm_formula=abc",
            "low_mz=-1",
            "choices=%5B%7B%22mz%22%3A1%7D%5D",
            "choices=x",
            "tol=zz",
        ] {
            assert!(con(q).is_err(), "{q}");
        }
        assert_eq!(
            con("ppm_formula=x").err().unwrap().key,
            "err.request.badNumber"
        );
    }
}

#[cfg(test)]
#[test]
fn retained_tree_matches_the_request_and_preserves_graph_bytes() {
    use std::fs::File;
    let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/golden/ref/msntree_rotta");
    let file = File::open(dir.join("msn.mzidx")).unwrap();
    let size = file.metadata().unwrap().len();
    let scans = crate::idxread::Index::open(file, size).unwrap().scans;
    let source = ("msn.mzML", "synthetic");
    let open = || File::open(dir.join(source.0)).unwrap();
    let options = Options::default();
    for energies in [true, false] {
        let grouping = Grouping {
            energies,
            ..Grouping::default()
        };
        let args = (&options, &grouping);
        let (_, expected) = graph_json(&scans, &mut open(), source, args).unwrap();
        let (graph, bytes, tree) = graph_json_with_tree(&scans, &mut open(), source, args).unwrap();
        assert_eq!(bytes, expected);
        // With energy grouping off, the tree uses NaN for every omitted energy.
        let comparable = |mut t: Tree| {
            for node in &mut t.nodes {
                for (_, _, energy) in &mut node.key {
                    if !energies {
                        assert!(energy.is_nan());
                        *energy = 0.0;
                    }
                }
            }
            t
        };
        assert_eq!(
            comparable(tree.clone()),
            comparable(crate::msntree_build::tree(&scans, &grouping))
        );
        let mut linked = false;
        for measurement in graph.edges.iter().flat_map(|edge| &edge.misure) {
            let node = tree
                .nodes
                .iter()
                .find(|node| node.id == measurement.tree)
                .unwrap();
            assert_eq!(node.scans.len(), measurement.n_scans);
            linked |= node.level == 3 && node.parent.is_some();
        }
        assert!(linked);
    }
}
