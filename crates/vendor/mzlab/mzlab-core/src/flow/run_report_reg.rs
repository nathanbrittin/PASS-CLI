//! The "Regulatory lists" section of `run-report/2`: the lists a run screened against (header, coverage line, disclaimer) and one row per candidate that a list
//! names, from the `screen/1` (mass path) and `annot/1` (structure path) files of the run folder. The words are those of `docs/agenti/normative.md` («Parole»),
//! made here once so the CLI and the page give the same text. A match is a candidate with its evidence: no word here says a sample contains or breaks anything.

use crate::json::{write_value, Out, Value};
use crate::specwrite::fixed;

/// The disclaimer under the table, in the report and in the panel footer.
pub const DISCLAIMER: &str = "A match means that a candidate for this feature has the mass, formula or structure of a substance named in a regulatory list. It is not an identification, it says nothing about concentration, and it is not an assessment of compliance with any law. Lists are reproduced from the official texts named above; only the official publications are authentic. Confirm candidates with reference standards before any regulatory use.";
/// The column of the table.
pub const COLUMN: &str = "Listed in";

/// The column of the comparison with the blanks, only when the run gave the roles of its files.
pub const BLANKS_COLUMN: &str = "Blanks";

/// What the run folder says of the regulatory lists.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Regulatory {
    /// The manifest object of each list, each once, in the order met.
    pub lists: Vec<Value>,
    /// One JSON row per hit or annotated row that a list names.
    pub rows: Vec<String>,
    /// Name and SHA-256 of each list file the user imported from an official file, each once.
    pub imported: Vec<(String, String)>,
    /// The `roles` of the files (samples, blanks, unknown), when a step was given them.
    pub roles: Option<Value>,
}

fn text<'a>(v: &'a Value, k: &str) -> &'a str {
    v.get(k).and_then(Value::str).unwrap_or("")
}

fn tag<'a>(l: &'a Value, k: &str) -> &'a str {
    l.get("tags").map_or("", |t| text(t, k))
}

fn count(l: &Value, k: &str) -> i64 {
    l.get("coverage")
        .and_then(|c| c.get(k))
        .and_then(Value::f64)
        .unwrap_or(0.0) as i64
}

/// The name of a list in the report: its citation, else its instrument, else its id.
fn label(l: &Value) -> &str {
    [tag(l, "citation"), tag(l, "instrument"), text(l, "id")]
        .into_iter()
        .find(|s| !s.is_empty())
        .unwrap_or("")
}

/// The membership line: "<instrument>, <entry> (<the list's own text>), version of <date>".
fn line(lists: &[Value], m: &Value) -> String {
    let id = text(m, "list");
    let l = lists.iter().find(|l| text(l, "id") == id);
    let name = l.map_or(id, |l| {
        [tag(l, "instrument"), id]
            .into_iter()
            .find(|s| !s.is_empty())
            .unwrap_or(id)
    });
    let mut s = format!("{name}, {}", text(m, "entry_ref"));
    if !text(m, "attr").is_empty() {
        s.push_str(&format!(" ({})", text(m, "attr")));
    }
    if let Some(d) = l.map(|l| tag(l, "version_date")).filter(|d| !d.is_empty()) {
        s.push_str(&format!(", version of {d}"));
    }
    s
}

/// How the row of a candidate compares with the blanks: the words of the page of a compound (`flow.suspects.blank`). Empty when no blank measured the row.
fn blanks(presence: &Value) -> String {
    if let Some(fold) = presence.get("blank_fold").and_then(Value::f64) {
        let digits = if fold < 10.0 { 1 } else { 0 };
        return format!("{} times the blanks", fixed(fold, digits));
    }
    let n = |k: &str| {
        let seen = presence.get("blanks").and_then(|b| b.get(k));
        seen.and_then(Value::f64).unwrap_or(0.0)
    };
    if n("files") > n("not_measured") {
        "not in the blanks".into()
    } else {
        String::new()
    }
}

/// The `presence` of a hit or a row as its step measured it, and its words.
fn write_presence(o: &mut Out, v: &Value) {
    let Some(p) = v.get("presence") else { return };
    o.raw(",\"blanks\":").str(&blanks(p)).raw(",\"presence\":");
    write_value(o, p);
}

/// What the column of the blanks compares, with how many files.
fn blanks_note(roles: &Value) -> String {
    let n = |k: &str| roles.get(k).and_then(Value::f64).unwrap_or(0.0) as i64;
    let files = |n: i64| format!("{n} file{}", if n == 1 { "" } else { "s" });
    let mut s = if n("blanks") == 0 {
        "Blanks: no file of this run is a blank, so there is no comparison.".to_string()
    } else {
        format!("Blanks: the best area in the samples ({}) divided by the mean area in the blanks ({}). It removes no candidate and changes no level.", files(n("samples")), files(n("blanks")))
    };
    if n("blanks") > 0 && roles.get("sequence") == Some(&Value::Bool(false)) {
        s.push_str(" Carry-over: not computed, because the order of the injections is not known.");
    }
    if n("unknown") > 0 {
        s.push_str(&format!(" Without a role: {}.", files(n("unknown"))));
    }
    s
}

fn screen_row(lists: &[Value], h: &Value) -> Option<String> {
    let cands: Vec<&Value> = h
        .get("candidates")
        .map_or(&[][..], Value::arr)
        .iter()
        .filter(|c| !c.get("memberships").map_or(&[][..], Value::arr).is_empty())
        .collect();
    if cands.is_empty() {
        return None;
    }
    let n = cands.len();
    let cell = format!(
        "Candidate formula {} matches {n} listed substance{}",
        text(h, "formula"),
        if n == 1 { "" } else { "s" }
    );
    let mut o = Out::default();
    o.raw("{\"path\":\"mass\",\"feature\":");
    write_value(&mut o, h.get("feature").unwrap_or(&Value::Null));
    o.raw(",\"adduct\":")
        .str(text(h, "adduct"))
        .raw(",\"formula\":")
        .str(text(h, "formula"));
    o.raw(",\"delta_ppm\":");
    write_value(&mut o, h.get("delta_ppm").unwrap_or(&Value::Null));
    o.raw(",\"level\":");
    write_value(&mut o, h.get("level").unwrap_or(&Value::Null));
    o.raw(",\"listed_in\":").str(&cell).raw(",\"candidates\":[");
    for (k, c) in cands.iter().enumerate() {
        let lines: Vec<String> = c
            .get("memberships")
            .map_or(&[][..], Value::arr)
            .iter()
            .map(|m| line(lists, m))
            .collect();
        candidate(&mut o, k, text(c, "name"), text(c, "inchikey"), &lines);
    }
    o.raw("]");
    write_presence(&mut o, h);
    o.raw("}");
    Some(o.0)
}

fn annot_row(lists: &[Value], r: &Value) -> Option<String> {
    let found = r.get("regulatory").map_or(&[][..], Value::arr);
    if found.is_empty() {
        return None;
    }
    let full = found.iter().any(|f| text(f, "match") == "InChIKey");
    let cell = if full {
        "Candidate structure matches a listed substance (InChIKey)"
    } else {
        "Candidate structure matches a listed substance (first block: stereo, charge or isotope may differ)"
    };
    let mut o = Out::default();
    o.raw("{\"path\":\"structure\",\"feature\":");
    write_value(&mut o, r.get("id").unwrap_or(&Value::Null));
    o.raw(",\"level\":");
    write_value(&mut o, r.get("level").unwrap_or(&Value::Null));
    o.raw(",\"listed_in\":").str(cell).raw(",\"candidates\":[");
    let lines: Vec<String> = found
        .iter()
        .filter_map(|f| f.get("membership"))
        .map(|m| line(lists, m))
        .collect();
    candidate(&mut o, 0, text(r, "name"), text(r, "entry"), &lines);
    o.raw("]");
    write_presence(&mut o, r);
    o.raw("}");
    Some(o.0)
}

fn candidate(o: &mut Out, k: usize, name: &str, key: &str, lines: &[String]) {
    o.raw(if k > 0 { ",{\"name\":" } else { "{\"name\":" })
        .str(name)
        .raw(",\"inchikey\":")
        .str(key)
        .raw(",\"memberships\":[");
    for (j, l) in lines.iter().enumerate() {
        o.raw(if j > 0 { "," } else { "" }).str(l);
    }
    o.raw("]}");
}

/// "Screened against: <list> (version <date>, retrieved <date>, SHA-256 <8 hex>…); … N lists in force, M proposals."
fn header(lists: &[Value], imported: &[(String, String)]) -> String {
    let one = |l: &Value| {
        let mut bits = Vec::new();
        for (word, v) in [
            ("version", tag(l, "version_date")),
            ("retrieved", text(l, "retrieved")),
        ] {
            if !v.is_empty() {
                bits.push(format!("{word} {v}"));
            }
        }
        let sha = text(l, "csv_sha256");
        if !sha.is_empty() {
            bits.push(format!("SHA-256 {}…", &sha[..sha.len().min(8)]));
        }
        format!("{} ({})", label(l), bits.join(", "))
    };
    let parts: Vec<String> = lists.iter().map(one).collect();
    let status = |s: &[&str]| {
        lists
            .iter()
            .filter(|l| s.contains(&tag(l, "status")))
            .count()
    };
    let (force, prop) = (
        status(&["in_force", "adopted_not_applicable"]),
        status(&["proposal", "draft"]),
    );
    let plural = |n: usize, w: &str| format!("{n} {w}{}", if n == 1 { "" } else { "s" });
    let mut text = format!(
        "Screened against: {}. {} in force, {}.",
        parts.join("; "),
        plural(force, "list"),
        plural(prop, "proposal")
    );
    if !imported.is_empty() {
        let files: Vec<String> = imported
            .iter()
            .map(|(n, h)| format!("{n} (SHA-256 {}…)", &h[..h.len().min(8)]))
            .collect();
        text.push_str(&format!(" Lists you imported: {}.", files.join("; ")));
    }
    text
}

/// One coverage line per list.
fn coverage(lists: &[Value]) -> Vec<String> {
    lists
        .iter()
        .map(|l| {
            let mut s = format!(
                "{}: This list has {} entries: {} screened by structure, {} groups defined by structure or as mixtures, {} inorganic",
                label(l),
                count(l, "entries"),
                count(l, "screenable"),
                count(l, "groups") + count(l, "uvcb"),
                count(l, "inorganic")
            );
            if count(l, "unresolved") > 0 {
                s.push_str(&format!(", {} without a structure", count(l, "unresolved")));
            }
            s.push_str("; not screened by mass.");
            s
        })
        .collect()
}

/// The files the user imported, each with its SHA-256; nothing without one.
fn write_imported(reg: &Regulatory, o: &mut Out) {
    if reg.imported.is_empty() {
        return;
    }
    o.raw(",\"imported\":[");
    for (k, (name, sha)) in reg.imported.iter().enumerate() {
        o.raw(if k > 0 { ",{\"name\":" } else { "{\"name\":" })
            .str(name)
            .raw(",\"sha256\":")
            .str(sha)
            .raw("}");
    }
    o.raw("]");
}

/// Reads one output file of the run.
fn read_into(reg: &mut Regulatory, v: &Value) {
    let block = v.get("regulatory");
    let screened = v.get("suspect_files").map_or(&[][..], Value::arr);
    let from_annot = block
        .and_then(|r| r.get("imported"))
        .map_or(&[][..], Value::arr);
    // the files the user imported: the ones the mass path flags, the ones the structure path lists
    for f in screened
        .iter()
        .filter(|f| f.get("imported").is_some())
        .chain(from_annot)
    {
        let one = (text(f, "name").to_string(), text(f, "sha256").to_string());
        if !reg.imported.contains(&one) {
            reg.imported.push(one);
        }
    }
    let roles = v.get("roles").or(block.and_then(|r| r.get("roles")));
    if reg.roles.is_none() {
        reg.roles = roles.cloned();
    }
    let lists = screened
        .iter()
        .chain(from_annot)
        .filter_map(|f| f.get("lists"))
        .chain(block.and_then(|r| r.get("lists")));
    for l in lists.flat_map(Value::arr) {
        if !reg.lists.contains(l) {
            reg.lists.push(l.clone());
        }
    }
    if text(v, "format") == "screen/1" {
        for h in v.get("hits").map_or(&[][..], Value::arr) {
            reg.rows.extend(screen_row(&reg.lists, h));
        }
    }
    if text(v, "format") == "annot/1" && v.get("regulatory").is_some() {
        for r in v.get("rows").map_or(&[][..], Value::arr) {
            reg.rows.extend(annot_row(&reg.lists, r));
        }
    }
}

/// The section as `run-report/2` writes it; nothing when the run used no regulatory list.
fn write_into(reg: &Regulatory, o: &mut Out) {
    if reg.lists.is_empty() {
        return;
    }
    o.raw(",\"regulatory\":{\"title\":\"Regulatory lists\",\"header\":")
        .str(&header(&reg.lists, &reg.imported))
        .raw(",\"lists\":[");
    for (k, l) in reg.lists.iter().enumerate() {
        o.raw(if k > 0 { "," } else { "" });
        write_value(o, l);
    }
    o.raw("]");
    write_imported(reg, o);
    o.raw(",\"coverage\":[");
    for (k, c) in coverage(&reg.lists).iter().enumerate() {
        o.raw(if k > 0 { "," } else { "" }).str(c);
    }
    o.raw("],\"column\":")
        .str(COLUMN)
        .raw(",\"rows\":[")
        .raw(&reg.rows.join(","));
    o.raw("]");
    if let Some(roles) = &reg.roles {
        o.raw(",\"blanks_column\":")
            .str(BLANKS_COLUMN)
            .raw(",\"blanks_note\":")
            .str(&blanks_note(roles));
    }
    o.raw(",\"disclaimer\":").str(DISCLAIMER).raw("}");
}

impl Regulatory {
    /// Reads one output file of the run.
    pub fn read(&mut self, v: &Value) {
        read_into(self, v);
    }

    /// The section as `run-report/2` writes it; nothing when the run used no regulatory list.
    pub fn write(&self, o: &mut Out) {
        write_into(self, o);
    }
}

#[cfg(test)]
#[path = "run_report_reg_tests.rs"]
mod tests;
