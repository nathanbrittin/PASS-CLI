//! The BP4NTA reporting sheet (`bp4nta/1`) of a run: the categories of the Non-Targeted Analysis Study Reporting Tool (Peter et al., Anal. Chem. 2021,
//! 93, 13870), each field filled from the `mzrun/2` record, from the chemist's notes, or listed as missing; with a `pfas/1` document, the PFAS
//! confidence level of every feature (Charbonnet et al., Environ. Sci. Technol. Lett. 2022, 9, 473) beside its Schymanski level.
//! One text for the CLI (`flow bp4nta`), the app (the same native code) and the site (`.wasm` `flowtab`), byte for byte.

mod fields;
mod pfas_level;
mod table;

use crate::csv_out::csv_text;
use crate::error::{Error, Result};
use crate::json::{parse, Value};
use crate::jsonb::{int, text, write, Obj};

pub use pfas_level::MIN_FRAGMENTS;
pub use table::FIELDS;

pub const SRT: &str = "Peter, K. T. et al. Nontargeted Analysis Study Reporting Tool: A Framework to Improve Research Transparency and Reproducibility. Anal. Chem. 2021, 93, 13870-13879. https://doi.org/10.1021/acs.analchem.1c02621";
pub const PFAS_SCALE: &str = "Charbonnet, J. A. et al. Communicating Confidence of Per- and Polyfluoroalkyl Substance Identification via High-Resolution Mass Spectrometry. Environ. Sci. Technol. Lett. 2022, 9, 473-481. https://doi.org/10.1021/acs.estlett.2c00206";
pub const SCHYMANSKI: &str = "Schymanski, E. L. et al. Identifying Small Molecules via High Resolution Mass Spectrometry: Communicating Confidence. Environ. Sci. Technol. 2014, 48, 2097-2098. https://doi.org/10.1021/es5002105";

/// What the sheet is built from: the record, and optionally a `pfas/1` text, a notes object (field id -> text) and the fragment count of PFAS level 5b.
pub struct Inputs<'a> {
    pub record: &'a [u8],
    pub pfas: Option<&'a [u8]>,
    pub notes: Option<&'a [u8]>,
    pub min_fragments: u32,
}

fn input_err(what: &str, detail: &str) -> Error {
    Error::new("err.bp4nta.input")
        .with("what", what)
        .with("detail", detail)
}

fn doc(b: &[u8], what: &str, schema_key: &str, want: &str) -> Result<Value> {
    let v = parse(b).map_err(|e| input_err(what, &e.to_string()))?;
    let got = v.get(schema_key).and_then(Value::str).unwrap_or("");
    if got != want {
        return Err(input_err(
            what,
            &format!("{schema_key} is '{got}', not '{want}'"),
        ));
    }
    Ok(v)
}

/// The notes: a JSON object of field id -> text; an id the sheet does not have is `err.bp4nta.field` with the ids it has.
fn notes(b: Option<&[u8]>) -> Result<Vec<(String, String)>> {
    let Some(b) = b else { return Ok(Vec::new()) };
    let v = parse(b).map_err(|e| input_err("fields", &e.to_string()))?;
    let Value::Obj(m) = v else {
        return Err(input_err("fields", "not a JSON object of field id -> text"));
    };
    let mut out = Vec::new();
    for (k, v) in m {
        if !FIELDS.iter().any(|f| f.id == k) {
            let ids: Vec<&str> = FIELDS.iter().map(|f| f.id).collect();
            return Err(Error::new("err.bp4nta.field")
                .with("field", k)
                .with("fields", ids.join(", ")));
        }
        let t = v
            .str()
            .ok_or_else(|| input_err("fields", &format!("{k} is not a text")))?;
        out.push((k, t.to_string()));
    }
    Ok(out)
}

/// The parsed inputs, checked: the record (`mzrun/2`, kind `record`), the `pfas/1` document and the notes.
/// The record, the `pfas/1` document and the notes, parsed.
type Read = (Value, Option<Value>, Vec<(String, String)>);

fn read(i: &Inputs) -> Result<Read> {
    let rec = doc(i.record, "record", "schema", "mzrun/2")?;
    if rec.get("kind").and_then(Value::str) != Some("record") {
        return Err(input_err(
            "record",
            "kind is not 'record' (a preset has no run to report)",
        ));
    }
    let pfas = i
        .pfas
        .map(|b| doc(b, "pfas", "format", "pfas/1"))
        .transpose()?;
    Ok((rec, pfas, notes(i.notes)?))
}

/// The `bp4nta/1` text (no final newline).
pub fn sheet_text(i: &Inputs) -> Result<String> {
    let (rec, pfas, notes) = read(i)?;
    let levels = pfas
        .as_ref()
        .map(|p| pfas_level::levels(p, i.min_fragments));
    let rows = fields::fill(&rec, levels.as_ref(), &notes);
    let (mut filled, mut missing) = (0, Vec::new());
    let mut sections = Vec::new();
    for (f, r) in FIELDS.iter().zip(&rows) {
        if r.status() == "missing" {
            missing.push(text(f.id));
        } else {
            filled += 1;
        }
        let mut o = Obj::new()
            .put("id", text(f.id))
            .put("section", text(f.section))
            .put("category", text(f.category))
            .put("subcategory", text(f.sub))
            .put("asks", text(f.asks))
            .put("status", text(r.status()))
            .put("value", r.value.as_deref().map_or(Value::Null, text));
        if let Some(n) = &r.note {
            o = o.put("note", text(n));
        }
        sections.push(o.done());
    }
    let engine = rec.get("engine");
    let version = engine
        .and_then(|e| e.get("version"))
        .and_then(Value::str)
        .unwrap_or("");
    let s = |k: &str| rec.get(k).and_then(Value::str).map_or(Value::Null, text);
    let digest = rec
        .get("results")
        .and_then(|r| r.get("results_digest"))
        .and_then(Value::str)
        .map_or(Value::Null, text);
    let doc = Obj::new()
        .put("schema", text("bp4nta/1"))
        .put(
            "sources",
            Obj::new()
                .put("srt", text(SRT))
                .put("schymanski", text(SCHYMANSKI))
                .put("pfas_scale", text(PFAS_SCALE))
                .put("software", text(&crate::cite::text_for(version)))
                .done(),
        )
        .put(
            "record",
            Obj::new()
                .put("self_sha256", s("self_sha256"))
                .put("plan_sha256", s("plan_sha256"))
                .put("results_digest", digest)
                .done(),
        )
        .put(
            "counts",
            Obj::new()
                .i("fields", FIELDS.len() as i64)
                .i("filled", filled)
                .i("missing", missing.len() as i64)
                .done(),
        )
        .put("missing", Value::Arr(missing))
        .put("fields", Value::Arr(sections))
        .put(
            "pfas",
            levels.map_or(Value::Null, |l| l.to_value(i.min_fragments)),
        )
        .done();
    Ok(write(&doc))
}

/// The sheet as CSV, one row per field (`section,category,subcategory,id,status,value,note`), then, with a `pfas/1`, one row per feature
/// (`feature,id,mz,rt,formula,pfas_level,schymanski,reasons`).
pub fn sheet_csv(i: &Inputs) -> Result<String> {
    let v = parse(sheet_text(i)?.as_bytes())?;
    let g = |r: &Value, k: &str| -> String {
        match r.get(k) {
            Some(Value::Str(s)) => csv_text(s, ','),
            None | Some(Value::Null) => String::new(),
            Some(o) => csv_text(&write(o), ','),
        }
    };
    let mut out = String::from("section,category,subcategory,id,status,value,note\n");
    for r in v.get("fields").map_or(&[][..], Value::arr) {
        let c: Vec<String> = [
            "section",
            "category",
            "subcategory",
            "id",
            "status",
            "value",
            "note",
        ]
        .iter()
        .map(|k| g(r, k))
        .collect();
        out += &(c.join(",") + "\n");
    }
    if let Some(p) = v.get("pfas").filter(|p| !p.is_null()) {
        out += "\nfeature,id,mz,rt,formula,pfas_level,schymanski,reasons\n";
        for r in p.get("rows").map_or(&[][..], Value::arr) {
            let reasons: Vec<&str> = r
                .get("reasons")
                .map_or(&[][..], Value::arr)
                .iter()
                .filter_map(Value::str)
                .collect();
            let c: Vec<String> = ["id", "mz", "rt", "formula", "pfas_level", "schymanski"]
                .iter()
                .map(|k| g(r, k))
                .collect();
            out += &format!(
                "feature,{},{}\n",
                c.join(","),
                csv_text(&reasons.join("; "), ',')
            );
        }
    }
    Ok(out)
}

/// The count of features per PFAS level, for the identification field (`4: 1, 5b: 2, none: 3`).
fn count_line(c: &[(String, i64)]) -> String {
    c.iter()
        .map(|(k, n)| format!("{k}: {n}"))
        .collect::<Vec<_>>()
        .join(", ")
}

/// An integer member as a JSON value (for the counts object).
fn ints(c: &[(String, i64)]) -> Value {
    c.iter()
        .fold(Obj::new(), |o, (k, n)| o.put(k, int(*n)))
        .done()
}

#[cfg(test)]
mod tests;
