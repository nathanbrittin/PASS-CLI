//! `csv_over`: a CSV/TSV table laid over a `samples/1` (the metadata table of Flow over the files open in Data). A row takes its file by SHA-256, else by name;
//! only its filled cells change that file, so a table with two columns leaves every other field alone. A row that names no file, or more than one, is appended:
//! `validate` and the page show it, nothing is guessed. The cells are read by `csv_read`; only the headers of a lab sheet are renamed first.

use super::csv::{detect, field_of, read_recs, sep_of};
use super::csv_fields::{records, Cells};
use super::order::{base, stem};
use super::{table_from_value, table_to_json, Cell, Column, Sample, Table};
use crate::error::{Error, Result};
use crate::json::{parse, Out};

/// The field a lab sheet means by a header that `field_of` reads as another field, or not at all.
const SHEET: [(&str, &str); 8] = [
    ("sample", "file"),
    ("sample name", "file"),
    ("sample_name", "file"),
    ("time (min)", "time_min"),
    ("minutes", "time_min"),
    ("min", "time_min"),
    ("t", "time_min"),
    ("rep", "replicate"),
];

/// The headers of a lab sheet under the names of the fields. A header is renamed only when no other column already is that field.
fn rename(head: &mut Cells) {
    for i in 0..head.len() {
        let l = head[i].0.trim().to_lowercase();
        let Some((_, to)) = SHEET.iter().find(|(from, _)| *from == l) else {
            continue;
        };
        let there = head.iter().any(|(h, _)| {
            let f = field_of(h);
            f == Some(to) || (*to == "time_min" && f == Some("time"))
        });
        if !there {
            head[i].0 = (*to).into();
        }
    }
}

/// The free sample of `over` the row `r` means, None when there is none or more than one.
fn target(r: &Sample, over: &[Sample], taken: &[bool]) -> Option<usize> {
    let hash = |a: &str, b: &str| !a.is_empty() && a.eq_ignore_ascii_case(b);
    if !r.sha256.is_empty() && over.iter().any(|s| hash(&r.sha256, &s.sha256)) {
        return pick(r, over, taken, &|s| hash(&r.sha256, &s.sha256));
    }
    if r.file.is_empty() {
        return None;
    }
    // two different contents are two files, whatever the names say
    let may = |s: &Sample| r.sha256.is_empty() || s.sha256.is_empty();
    let rules: [&dyn Fn(&str) -> bool; 3] =
        [&|f| f == r.file, &|f| base(f) == base(&r.file), &|f| {
            stem(f) == stem(&r.file)
        }];
    // the closest name decides: when that file has another content, the row is not given to a file with a looser name
    let same = rules
        .into_iter()
        .find(|same| over.iter().any(|s| same(&s.file)))?;
    pick(r, over, taken, &|s| may(s) && same(&s.file))
}

/// Among the samples of one file, the one the row names; a row with no `sub_sample` takes the file only when it is one sample.
fn pick(
    r: &Sample,
    over: &[Sample],
    taken: &[bool],
    same: &dyn Fn(&Sample) -> bool,
) -> Option<usize> {
    let of_file: Vec<usize> = (0..over.len()).filter(|&i| same(&over[i])).collect();
    let mut hit = of_file.iter().copied().filter(|&i| over[i].sub == r.sub);
    let one = match (hit.next(), hit.next()) {
        (Some(i), None) => Some(i),
        (None, _) if r.sub.is_empty() && of_file.len() == 1 => Some(of_file[0]),
        _ => None,
    };
    one.filter(|&i| !taken[i])
}

/// Gives `s` the field `f` of the row `r`, whose cell is filled.
fn set(s: &mut Sample, r: &Sample, f: &str) {
    match f {
        // the name in the document is the one of the open file
        "file" => {}
        "sub_sample" => s.sub.clone_from(&r.sub),
        "sha256" => s.sha256.clone_from(&r.sha256),
        "sample_id" => s.sample_id.clone_from(&r.sample_id),
        "polarity" => s.polarity = r.polarity,
        "matrix" => s.matrix.clone_from(&r.matrix),
        "batch" => s.batch.clone_from(&r.batch),
        "acquired" => s.acquired.clone_from(&r.acquired),
        "group" => s.group.clone_from(&r.group),
        "kind" => {
            s.kind.clone_from(&r.kind);
            if s.kind != "blank" {
                s.blank_kind = None;
            }
            if s.kind == "t0" && s.time_min.is_none() {
                s.time_min = Some(0.0);
            }
        }
        "blank_kind" => s.blank_kind.clone_from(&r.blank_kind),
        "series" => s.series.clone_from(&r.series),
        "reinjection" => s.reinjection = r.reinjection,
        "replicate" => s.replicate = r.replicate,
        "concentration" => s.conc = r.conc,
        "concentration_unit" => s.unit.clone_from(&r.unit),
        "dose" => {
            s.conc = r.conc;
            if r.unit.is_some() {
                s.unit.clone_from(&r.unit);
            }
        }
        "injection_order" => s.order = r.order,
        "istd" => s.istd = r.istd,
        "note" => s.note.clone_from(&r.note),
        "compound" => s.compound.clone_from(&r.compound),
        "time" | "time_min" => {
            s.time = r.time;
            s.time_unit.clone_from(&r.time_unit);
            s.time_min = r.time_min;
            s.time_confirmed = r.time_confirmed;
        }
        "time_confirmed" => s.time_confirmed = r.time_confirmed,
        // a unit alone says nothing: it is read with its time
        _ => {}
    }
}

/// The table laid over `over`, and the file of the document each row went to.
fn lay(text: &str, sep: Option<char>, over: Table) -> Result<(Table, Vec<String>)> {
    let text = crate::csv_safe::past_sep(text);
    let mut recs = records(text, sep.unwrap_or_else(|| detect(text)))?;
    if let Some(head) = recs.first_mut() {
        rename(head);
        if !head
            .iter()
            .any(|(h, _)| matches!(field_of(h), Some("file" | "sha256")))
        {
            return Err(super::csv::bad(1, "file"));
        }
    }
    let add = read_recs(&recs, &over.columns)?;
    let heads: Vec<Option<&str>> = recs
        .first()
        .map(|h| h.iter().map(|(h, _)| field_of(h)).collect())
        .unwrap_or_default();
    let columns: Vec<Column> = add.columns;
    let mut samples = over.samples;
    let mut taken = vec![false; samples.len()];
    let mut files = Vec::with_capacity(add.samples.len());
    let mut appended = Vec::new();
    for (r, cells) in add.samples.into_iter().zip(recs.iter().skip(1)) {
        let filled = |i: usize| cells.get(i).is_some_and(|c| !c.0.trim().is_empty());
        let Some(i) = target(&r, &samples, &taken) else {
            files.push(r.file.clone());
            appended.push(r);
            continue;
        };
        taken[i] = true;
        let s = &mut samples[i];
        for (k, f) in heads.iter().enumerate() {
            if let Some(f) = f.filter(|_| filled(k)) {
                set(s, &r, f);
            }
        }
        for (name, cell) in r.extra {
            // `""` is how a spreadsheet writes an empty cell: it never empties a value
            if s.extra_of(&name).is_none() || cell != Cell::Text(String::new()) {
                s.set_extra(&name, cell);
            }
        }
        files.push(s.file.clone());
    }
    samples.extend(appended);
    Ok((Table { samples, columns }, files))
}

/// `{"text", "separator"?, "samples": <samples/1>}` → `{"files": [the file of each row], "samples": <samples/1>}`.
pub fn csv_over(input: &str) -> Result<String> {
    let v = parse(input.as_bytes())?;
    let bad = || Error::new("error.badRequest");
    let text = v.get("text").and_then(|x| x.str()).ok_or_else(bad)?;
    let over = table_from_value(v.get("samples").ok_or_else(bad)?)?;
    let (table, files) = lay(text, sep_of(&v)?, over)?;
    let mut o = Out::default();
    o.raw("{\"files\":[");
    for (i, f) in files.iter().enumerate() {
        o.raw(if i > 0 { "," } else { "" }).str(f);
    }
    o.raw("],\"samples\":").raw(&table_to_json(&table)).raw("}");
    Ok(o.0)
}
