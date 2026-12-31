//! `spectra.match@1` with the `tree` algorithm: the graph `msn-graph/1` against the library `msn-lib/1` by [`cerca`], from the parameters of the step. The one
//! implementation of `flow run` and of the page (`api/msnlib/search`). The output is the `msn-search/1` text, or with `tree_output=candidates` or a name filter the
//! `candidates/1` of the other algorithms (the three scores and the proofs stay in a `tree` block).

use super::search::{bad, cerca, Options};
use crate::error::{Error, Result};
use crate::json::{parse, round, Out, Value};

/// Window of the peaks (Da) when the plan leaves `tol_da` at 0: the one its help names, as for the other algorithms (`flowmatch::resolution::HR_FRAG_DA`).
pub const STEP_TOL_DA: f64 = 0.02;

/// The m/z of the root of the graph (its precursor), else the theoretical m/z of its ion.
fn root_mz(g: &Value) -> Option<f64> {
    let root = g.get("roots")?.at(0)?.str()?;
    let node = g
        .get("nodes")?
        .arr()
        .iter()
        .find(|n| n.get("id").and_then(Value::str) == Some(root));
    node.and_then(|n| n.get("mz")?.f64())
        .or_else(|| g.get("ion")?.get("theoretical_mz")?.f64())
}

/// The candidates of `library` for `graph`; `param` gives the value of a parameter of the step (the caller has put the defaults in), `step` its id.
pub fn step_search<'a>(
    param: &dyn Fn(&str) -> Option<&'a Value>,
    step: &str,
    graph: &str,
    library: &str,
) -> Result<String> {
    let num = |k: &str| param(k).and_then(Value::f64).unwrap_or(0.0);
    let text = |k: &str| param(k).and_then(Value::str).unwrap_or("");
    if text("decoys") == "spectrum" {
        return Err(Error::new("err.flow.match.decoysAlgorithm"));
    }
    let g = parse(graph.as_bytes()).map_err(|_| bad())?;
    let da = num("precursor_da");
    // a window in Da is the same window in ppm of the precursor of the graph
    let ppm_prec = match root_mz(&g).filter(|mz| da > 0.0 && *mz > 0.0) {
        Some(mz) => da / mz * 1e6,
        None => num("precursor_ppm"),
    };
    let tol = num("tol_da");
    let o = Options {
        ppm_prec,
        tol_mz: if tol > 0.0 { tol } else { STEP_TOL_DA },
        min_evidence: num("min_evidence").max(0.0) as usize,
        top: num("top_n").max(1.0) as usize,
        ..Options::default()
    };
    let found = cerca(library, graph, &o)?;
    let name = text("name_contains").to_lowercase();
    if text("tree_output") != "candidates" && name.is_empty() {
        return Ok(found);
    }
    let lib = parse(library.as_bytes()).map_err(|_| bad())?;
    let hits = parse(found.as_bytes()).map_err(|_| bad())?;
    let qid = g
        .get("roots")
        .and_then(|r| r.at(0))
        .and_then(Value::str)
        .unwrap_or("q0");
    candidates(step, &lib, &hits, qid, &name)
}

/// The entry of the library with this id and ion formula (an entry is one ion in one condition).
fn entry<'a>(lib: &'a Value, id: &str, ion: &str) -> Option<&'a Value> {
    lib.get("entries")
        .map_or(&[][..], Value::arr)
        .iter()
        .find(|v| {
            v.get("id").and_then(Value::str) == Some(id)
                && v.get("ion").and_then(|i| i.get("formula")?.str()) == Some(ion)
        })
}

/// What a library entry is called: the private name when there is one, else its id.
fn label(v: Option<&Value>, id: &str) -> String {
    let private = v.and_then(|v| v.get("privato")?.get("name")?.str());
    private.unwrap_or(id).to_string()
}

fn candidates(step: &str, lib: &Value, hits: &Value, qid: &str, name: &str) -> Result<String> {
    let mut o = Out::default();
    o.raw("{\"format\":\"candidates/1\",\"step\":")
        .str(&format!("{step}@1"));
    o.raw(",\"algorithm\":\"tree\",\"hits\":[");
    let mut first = true;
    for h in hits.get("candidates").map_or(&[][..], Value::arr) {
        let id = h.get("id").and_then(Value::str).unwrap_or("");
        let ion = h.get("ion").and_then(Value::str).unwrap_or("");
        let e = entry(lib, id, ion);
        let label = label(e, id);
        if !name.is_empty()
            && !label.to_lowercase().contains(name)
            && !id.to_lowercase().contains(name)
        {
            continue;
        }
        if !first {
            o.raw(",");
        }
        first = false;
        write_hit(&mut o, qid, &label, e, h);
    }
    o.raw("]}");
    Ok(o.0)
}

fn write_hit(o: &mut Out, qid: &str, label: &str, e: Option<&Value>, h: &Value) {
    let std = |k: &str| {
        e.and_then(|v| v.get("standard")?.get(k)?.str())
            .unwrap_or("")
            .to_string()
    };
    let score = |k: &str| h.get("scores").and_then(|p| p.get(k)).and_then(Value::f64);
    // the score is the MS2 entropy similarity (the scale of spectral_entropy); the tree and the losses are in the block
    let main = score("ms2").or_else(|| score("tree")).unwrap_or(0.0);
    let evidence = h.get("proofs");
    let proof = |k: &str| {
        evidence
            .and_then(|p| p.get(k))
            .and_then(Value::f64)
            .unwrap_or(0.0)
    };
    o.raw("{\"query\":").str(qid);
    o.raw(",\"id\":")
        .str(h.get("id").and_then(Value::str).unwrap_or(""));
    o.raw(",\"name\":").str(label);
    o.raw(",\"inchikey\":").str(&std("inchikey"));
    o.raw(",\"smiles\":").str(&std("smiles"));
    o.raw(",\"formula\":").str(&std("neutral_formula"));
    o.raw(",\"score\":").num(round(main, 6));
    o.raw(",\"shared\":").int(proof("common_peaks") as i64);
    o.raw(",\"mass_ppm\":")
        .num(h.get("delta_ppm").and_then(Value::f64).unwrap_or(0.0));
    // as the other `candidates/1` writers: the record unchanged, and a tree similarity never says more than a candidate
    o.raw(",\"reference\":{\"id\":")
        .str(h.get("id").and_then(Value::str).unwrap_or(""));
    o.raw(",\"name\":").str(label);
    o.raw(",\"inchikey\":").str(&std("inchikey"));
    o.raw(",\"smiles\":").str(&std("smiles"));
    o.raw("},\"evidence_scope\":{\"supported_resolution\":\"candidate\",\"stereochemistry\":\"unconfirmed\",\"basis\":\"msn_tree\"}");
    o.raw(",\"source\":\"library\",\"algorithm\":\"tree\",\"tree\":{\"ion\":")
        .str(h.get("ion").and_then(Value::str).unwrap_or(""));
    o.raw(",\"ms2\":").opt(score("ms2"));
    o.raw(",\"tree\":").opt(score("tree"));
    o.raw(",\"losses\":").opt(score("losses"));
    o.raw(",\"aligned_nodes\":")
        .int(proof("aligned_nodes") as i64);
    o.raw(",\"unknown_nodes\":")
        .int(proof("unknown_nodes") as i64);
    o.raw(",\"common_losses\":")
        .int(proof("common_losses") as i64);
    o.raw(",\"unknown_losses\":")
        .int(proof("unknown_losses") as i64);
    o.raw("}}");
}
