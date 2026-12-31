//! The CSV of a `protein-quant/1` answer, made from the JSON as the tables of the peptide search are: one row for each protein group, or for each peptide ion,
//! with a column for each number of each run, or of each sample of a label. A missing amount is an empty cell.

use crate::csv_out::csv_text;
use crate::error::{Error, Result};
use crate::json::{parse, Value};

fn text<'a>(v: &'a Value, key: &str) -> &'a str {
    v.get(key).and_then(Value::str).unwrap_or("")
}

/// A number as the answer writes it; empty where it has none.
fn number(v: Option<&Value>) -> String {
    v.and_then(Value::f64)
        .map_or(String::new(), |n| n.to_string())
}

fn words(v: &Value, key: &str) -> String {
    let all = v.get(key).map_or(&[][..], Value::arr).iter();
    let all: Vec<&str> = all.filter_map(Value::str).collect();
    csv_text(&all.join(";"), ',')
}

fn protein(p: &Value) -> Vec<String> {
    let n = |key: &str| number(p.get(key));
    let more = p.get("explained").map_or(&[][..], Value::arr).iter();
    let more: Vec<&str> = more.map(|e| text(e, "accession")).collect();
    vec![
        words(p, "accessions"),
        csv_text(text(p, "description"), ','),
        n("length"),
        n("score"),
        n("q"),
        n("peptides"),
        n("own"),
        n("only"),
        n("coverage"),
        csv_text(&more.join(";"), ','),
    ]
}

fn ion(p: &Value) -> Vec<String> {
    let n = |key: &str| number(p.get(key));
    vec![
        text(p, "sequence").to_string(),
        words(p, "variable"),
        n("charge"),
        n("mz"),
        n("q"),
        n("groups"),
        words(p, "proteins"),
    ]
}

/// The rows of `answer` (`protein-quant/1`): `table` is `proteins` or `ions`.
pub fn csv(answer: &str, table: &str) -> Result<String> {
    let bad = |name: &str, value: &str| {
        Error::new("err.request.badValue")
            .with("name", name)
            .with("value", value)
    };
    type Row = fn(&Value) -> Vec<String>;
    let (head, runs_of, row): (_, &[&str], Row) = match table {
        "proteins" => (
            "accessions,description,length,score,q,peptides,own,only,coverage,explained",
            &["abundance", "sum", "areas", "spectra"],
            protein,
        ),
        "ions" => (
            "sequence,variable,charge,mz,q,groups,proteins",
            &["area", "spectra"],
            ion,
        ),
        odd => return Err(bad("table", odd)),
    };
    let doc = parse(answer.as_bytes())?;
    if text(&doc, "schema") != "protein-quant/1" {
        return Err(bad("schema", text(&doc, "schema")));
    }
    let list = |key: &str| doc.get(key).map_or(&[][..], Value::arr);
    // with a label the amounts are of its samples, the spectra still of the runs
    let samples = match list("samples") {
        [] => "runs",
        _ => "samples",
    };
    let columns = |what: &str| {
        list(match what {
            "spectra" | "purity" => "runs",
            _ => samples,
        })
    };
    let runs_of = match (samples, table) {
        ("samples", "ions") => &["area", "spectra", "purity"],
        _ => runs_of,
    };
    let mut out = String::from(head);
    for what in runs_of {
        for run in columns(what) {
            out.push(',');
            out += &csv_text(&format!("{what} {}", text(run, "name")), ',');
        }
    }
    out.push('\n');
    for v in list(table) {
        let mut cells = row(v);
        for what in runs_of {
            let of = v.get(what);
            cells.extend((0..columns(what).len()).map(|r| number(of.and_then(|o| o.at(r)))));
        }
        out += &cells.join(",");
        out.push('\n');
    }
    Ok(out)
}
