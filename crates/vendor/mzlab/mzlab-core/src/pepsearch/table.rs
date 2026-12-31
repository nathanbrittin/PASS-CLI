//! The CSV of a `peptide-search/1` answer. It is made from the JSON, so a page that has the answer saves its tables without another search and with the
//! bytes of `mzlab-cli search peptides --format csv`.

use crate::csv_out::csv_text;
use crate::error::{Error, Result};
use crate::json::{parse, Value};

const SPECTRA: &str = "scan,rt,mz,charge,isotope,peptide,sequence,proteins,decoy,score,next,q,peptide_q,ions,ions_of,ppm,sites,ties\n";
const PEPTIDES: &str = "sequence,proteins,decoy,score,q,spectra,best_scan\n";

pub(super) fn text<'a>(v: &'a Value, key: &str) -> &'a str {
    v.get(key).and_then(Value::str).unwrap_or("")
}

/// A number with `d` decimals; empty where the answer has none.
pub(super) fn number(v: Option<&Value>, d: usize) -> String {
    v.and_then(Value::f64)
        .map_or(String::new(), |n| format!("{n:.d$}"))
}

pub(super) fn flag(v: &Value, key: &str) -> String {
    u8::from(v.get(key).and_then(Value::bool) == Some(true)).to_string()
}

pub(super) fn joined<'a>(v: &'a Value, key: &str, one: impl Fn(&'a Value) -> String) -> String {
    let all: Vec<String> = v
        .get(key)
        .map_or(&[][..], Value::arr)
        .iter()
        .map(one)
        .collect();
    csv_text(&all.join(";"), ',')
}

pub(super) fn word(v: &Value) -> String {
    v.str().unwrap_or("").to_string()
}

fn spectrum(m: &Value) -> Vec<String> {
    let n = |key: &str, d: usize| number(m.get(key), d);
    let ions = |i: usize| number(m.get("ions").and_then(|v| v.at(i)), 0);
    let site = |s: &Value| {
        let (at, chance) = (number(s.get("at"), 0), number(s.get("chance"), 3));
        format!("{}@{at}:{chance}", text(s, "mod"))
    };
    vec![
        n("scan", 0),
        n("rt", 4),
        n("mz", 5),
        n("charge", 0),
        n("isotope", 0),
        csv_text(text(m, "peptide"), ','),
        text(m, "sequence").to_string(),
        joined(m, "proteins", word),
        flag(m, "decoy"),
        n("score", 3),
        n("next", 3),
        n("q", 6),
        n("peptide_q", 6),
        ions(0),
        ions(1),
        n("ppm", 3),
        joined(m, "sites", site),
        joined(m, "ties", word),
    ]
}

/// A protein that holds the peptide twice is written once.
fn peptide(p: &Value) -> Vec<String> {
    let n = |key: &str, d: usize| number(p.get(key), d);
    let held = p.get("proteins").map_or(&[][..], Value::arr);
    let mut names: Vec<&str> = held.iter().map(|v| text(v, "accession")).collect();
    names.dedup();
    vec![
        text(p, "sequence").to_string(),
        csv_text(&names.join(";"), ','),
        flag(p, "decoy"),
        n("score", 3),
        n("q", 6),
        n("spectra", 0),
        n("best_scan", 0),
    ]
}

pub(super) fn bad(name: &str, value: &str) -> Error {
    Error::new("err.request.badValue")
        .with("name", name)
        .with("value", value)
}

/// The head of a table, the member of the answer it lists and how one of them is written.
pub(super) type Table = (&'static str, &'static str, fn(&Value) -> Vec<String>);

/// The rows of `answer` (`peptide-search/1` or `glycopeptide-search/1`): `table` is `spectra`, or `peptides` and `glycopeptides`.
pub fn csv(answer: &str, table: &str) -> Result<String> {
    let doc = parse(answer.as_bytes())?;
    let one: Option<Table> = match (text(&doc, "schema"), table) {
        ("peptide-search/1", "spectra") => Some((SPECTRA, "matches", spectrum)),
        ("peptide-search/1", "peptides") => Some((PEPTIDES, "peptides", peptide)),
        ("peptide-search/1", _) => None,
        #[cfg(feature = "ms2annot")]
        ("glycopeptide-search/1", name) => super::glyco::table::named(name),
        (odd, _) => return Err(bad("schema", odd)),
    };
    let (head, key, row) = one.ok_or_else(|| bad("table", table))?;
    let mut out = String::from(head);
    for v in doc.get(key).map_or(&[][..], Value::arr) {
        out.push_str(&row(v).join(","));
        out.push('\n');
    }
    Ok(out)
}
