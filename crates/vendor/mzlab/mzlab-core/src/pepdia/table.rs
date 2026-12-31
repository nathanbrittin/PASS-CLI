//! The CSV tables of a `peptide-dia/1` answer. They are made from the JSON, so a page that has the answer saves them without another extraction and with
//! the bytes of `mzlab-cli quant dia --format csv`.

use crate::csv_out::csv_text;
use crate::error::{Error, Result};
use crate::json::{parse, Value};
use crate::peptide::KNOWN;

const RUNS: &str = "run,peptide,charge,mz,proteins,rt,scan,from,to,width,expected,score,q,quantity,survey,ions,areas,cut,follows\n";
/// The column names of OpenSWATH: DIA-NN and this engine read them too.
const LIBRARY: &str = "PrecursorMz,ProductMz,LibraryIntensity,NormalizedRetentionTime,ModifiedPeptide,PeptideSequence,PrecursorCharge,ProteinId,FragmentType,FragmentSeriesNumber,FragmentCharge\n";

fn text<'a>(v: &'a Value, key: &str) -> &'a str {
    v.get(key).and_then(Value::str).unwrap_or("")
}

fn plain(v: Option<&Value>, d: usize) -> String {
    v.and_then(Value::f64)
        .map_or(String::new(), |n| format!("{n:.d$}"))
}

fn items<'a>(v: &'a Value, key: &str) -> &'a [Value] {
    v.get(key).map_or(&[][..], Value::arr)
}

fn joined(all: impl Iterator<Item = String>) -> String {
    csv_text(&all.collect::<Vec<_>>().join(";"), ',')
}

fn proteins(p: &Value) -> String {
    let all = items(p, "proteins").iter();
    joined(all.map(|v| v.str().unwrap_or("").to_string()))
}

/// Peptide, charge, m/z and proteins.
fn who(p: &Value) -> [String; 4] {
    [
        csv_text(text(p, "peptide"), ','),
        plain(p.get("charge"), 0),
        plain(p.get("mz"), 5),
        proteins(p),
    ]
}

/// One line for each precursor, with its quantity in each run.
fn precursors(doc: &Value) -> String {
    let mut out = String::from("peptide,charge,mz,proteins,sequence,score,q,peptide_q");
    for r in items(doc, "runs") {
        out.push(',');
        out.push_str(&csv_text(text(r, "name"), ','));
    }
    out.push('\n');
    for p in items(doc, "precursors") {
        let mut row = who(p).to_vec();
        row.push(text(p, "sequence").to_string());
        row.push(plain(p.get("score"), 4));
        row.extend(["q", "peptide_q"].map(|k| plain(p.get(k), 6)));
        row.extend((items(p, "runs").iter()).map(|r| plain(r.get("quantity"), 1)));
        out.push_str(&row.join(","));
        out.push('\n');
    }
    out
}

/// One line for each protein group, with its abundance in each run, then the sum of the quantities and how many precursors are in it.
fn proteins_of(doc: &Value) -> String {
    const EACH: [(&str, usize); 3] = [("abundance", 1), ("sum", 1), ("precursors", 0)];
    let mut out = String::from("accessions,score,q,peptides,own");
    for (what, _) in EACH {
        for r in items(doc, "runs") {
            out.push(',');
            out.push_str(&csv_text(&format!("{what} {}", text(r, "name")), ','));
        }
    }
    out.push('\n');
    for p in items(doc, "proteins") {
        let all = items(p, "accessions").iter();
        let mut row = vec![joined(all.map(|v| v.str().unwrap_or("").to_string()))];
        row.extend(
            [("score", 4), ("q", 6), ("peptides", 0), ("own", 0)].map(|(k, d)| plain(p.get(k), d)),
        );
        for (what, d) in EACH {
            row.extend(items(p, what).iter().map(|v| plain(Some(v), d)));
        }
        out.push_str(&row.join(","));
        out.push('\n');
    }
    out
}

/// One line for each precursor in each run that has it.
fn runs(doc: &Value) -> String {
    let mut out = String::from(RUNS);
    let names: Vec<String> = (items(doc, "runs").iter())
        .map(|r| csv_text(text(r, "name"), ','))
        .collect();
    for p in items(doc, "precursors") {
        let ions = joined(items(p, "ions").iter().map(|i| text(i, "name").to_string()));
        for (name, r) in names.iter().zip(items(p, "runs")) {
            if r.get("rt").is_none() {
                continue;
            }
            let mut row = vec![name.clone()];
            row.extend(who(p));
            row.extend([plain(r.get("rt"), 4), plain(r.get("scan"), 0)]);
            row.extend(["from", "to", "width", "expected", "score"].map(|k| plain(r.get(k), 4)));
            row.push(plain(r.get("q"), 6));
            row.extend(["quantity", "survey"].map(|k| plain(r.get(k), 1)));
            row.push(ions.clone());
            for (k, d) in [("areas", 1), ("cut", 3), ("follows", 3)] {
                row.push(joined(items(r, k).iter().map(|v| plain(Some(v), d))));
            }
            out.push_str(&row.join(","));
            out.push('\n');
        }
    }
    out
}

/// The modifications as other programs read them: `AC(UniMod:4)K` for `AC[Carbamidomethyl]K`. One that is not in the table stays in its brackets.
fn unimod(peptide: &str) -> String {
    let mut out = String::new();
    let mut rest = peptide;
    while let Some((before, more)) = rest.split_once('[') {
        let (name, after) = more.split_once(']').unwrap_or((more, ""));
        let known = KNOWN.iter().find(|k| k.name == name).map(|k| k.id);
        let id = known.or_else(|| name.strip_prefix("UNIMOD:")?.parse().ok());
        out.push_str(before);
        out.push_str(&id.map_or_else(|| format!("[{name}]"), |id| format!("(UniMod:{id})")));
        rest = after.strip_prefix('-').unwrap_or(after);
    }
    out + rest
}

/// The precursors as a library for another study: fragments, and the middle of the times in the runs.
fn library(doc: &Value) -> String {
    let mut out = String::from(LIBRARY);
    for p in items(doc, "precursors") {
        let times = items(p, "runs").iter().filter_map(|r| r.get("rt")?.f64());
        let rt = mzlab_picchi::signal::median_or(&times.collect::<Vec<_>>(), 0.0);
        let [_, charge, mz, proteins] = who(p);
        let peptide = csv_text(&unimod(text(p, "peptide")), ',');
        let sequence = text(p, "sequence");
        for i in items(p, "ions") {
            let name = text(i, "name");
            let (side, rest) = name.split_at(name.len().min(1));
            let (number, z) = rest.split_once('^').unwrap_or((rest, "1"));
            let product = plain(i.get("mz"), 5);
            let share = plain(i.get("share"), 4);
            out.push_str(&format!(
                "{mz},{product},{share},{rt:.4},{peptide},{sequence},{charge},{proteins},{side},{number},{z}\n"
            ));
        }
    }
    out
}

/// A table of `answer` (`peptide-dia/1`): `precursors`, `proteins`, `runs` or `library`.
pub fn csv(answer: &str, table: &str) -> Result<String> {
    let bad = |name: &str, value: &str| {
        Error::new("err.request.badValue")
            .with("name", name)
            .with("value", value)
    };
    let make: fn(&Value) -> String = match table {
        "precursors" => precursors,
        "proteins" => proteins_of,
        "runs" => runs,
        "library" => library,
        odd => return Err(bad("table", odd)),
    };
    let doc = parse(answer.as_bytes())?;
    match text(&doc, "schema") {
        "peptide-dia/1" => Ok(make(&doc)),
        odd => Err(bad("schema", odd)),
    }
}

#[cfg(test)]
mod tests {
    use super::unimod;

    #[test]
    fn other_programs_read_the_modifications() {
        for (own, theirs) in [
            ("AGLTSVEK", "AGLTSVEK"),
            (
                "[Acetyl]-AC[Carbamidomethyl]M[UNIMOD:35]K",
                "(UniMod:1)AC(UniMod:4)M(UniMod:35)K",
            ),
            ("AS[Odd]K", "AS[Odd]K"),
        ] {
            assert_eq!(unimod(own), theirs);
        }
    }
}
