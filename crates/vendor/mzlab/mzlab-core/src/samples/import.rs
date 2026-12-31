//! `import`: a CSV/TSV of file identity -> sample name, role and group laid over the samples of a set of files (`sample-import/1`). Each row is matched to a file
//! (SHA-256 when supplied, otherwise exact name, then case, then without the extension); what cannot be matched, what is ambiguous and what is repeated is reported with its evidence and every
//! automatic choice is logged. Nothing is refused for a finding: the user decides from the report.

use super::csv::{detect, field_of, sep_of};
use super::csv_fields::read_fields;
use super::json::role_alias;
use super::order::{base, stem};
use super::{
    files_of, propose, table_from_value, table_to_json, Cell, Column, ColumnType, Sample, Table,
};
use crate::error::{Error, Result};
use crate::json::{parse, Out, Value};
use header::Read;
use out::{list, obj, quoted};

#[path = "import_header.rs"]
mod header;
#[path = "import_out.rs"]
mod out;
#[path = "import_phase.rs"]
mod phase;
#[path = "import_study.rs"]
mod study;

pub const SCHEMA: &str = "sample-import/1";

/// One row of the table, its position (the header is row 1) and the values it sets.
struct Row {
    n: usize,
    key: String,
    hash: String,
    sub: String,
    name: String,
    role: String,
    group: String,
    extra: Vec<(String, Cell)>,
    phase: phase::Given,
    study: study::Given,
}

/// `(kind, blank_kind)` of a role word: `wash`, `solvent` and `procedure` are blanks of that kind.
fn role_of(word: &str) -> Option<(&'static str, Option<&'static str>)> {
    let l = word.trim().to_lowercase();
    match l.as_str() {
        "wash" => Some(("blank", Some("wash"))),
        "solvent" => Some(("blank", Some("solvent"))),
        "procedure" => Some(("blank", Some("procedure"))),
        _ => role_alias(&l).map(|k| (k, None)),
    }
}

/// A matching rule: its name and whether a file name fits the key.
type Rule<'a> = (&'static str, &'a dyn Fn(&str) -> bool);

fn short_name(name: &str) -> &str {
    stem(base(name).trim().split('#').next().unwrap_or_default())
}

/// The files a key may mean, from the strictest rule that finds any: (rule, indices).
fn candidates(key: &str, files: &[String]) -> (&'static str, Vec<usize>) {
    let key = base(key);
    let clean = key.trim();
    let rules: [Rule; 3] = [
        ("exact", &|f| base(f) == key),
        ("trim", &|f| base(f).trim() == clean),
        ("stem", &|f| {
            short_name(f).eq_ignore_ascii_case(short_name(clean))
        }),
    ];
    for (rule, same) in rules {
        let hit: Vec<usize> = (0..files.len()).filter(|&i| same(&files[i])).collect();
        if !hit.is_empty() {
            // Case and extension are evidence of how a unique fallback was found,
            // never tie breakers between two different files.
            if let ("stem", [i]) = (rule, hit.as_slice()) {
                let file = base(&files[*i]).trim();
                if file.eq_ignore_ascii_case(clean) {
                    return ("case", hit);
                }
                if short_name(file) != short_name(clean) {
                    return ("stem-case", hit);
                }
            }
            return (rule, hit);
        }
    }
    ("none", Vec::new())
}

/// An absent field leaves the old value alone. A quoted empty string is
/// explicit text, just as in the samples table CSV reader.
fn extras(
    cells: &super::csv_fields::Cells,
    columns: &[(usize, &Column)],
    row: usize,
) -> Result<Vec<(String, Cell)>> {
    let mut values = Vec::new();
    for &(i, column) in columns {
        let Some((raw, quoted)) = cells.get(i) else {
            continue;
        };
        let text = crate::csv_safe::strip_guard(raw);
        if text.is_empty() && !quoted {
            continue;
        }
        let invalid = || super::csv::bad(row, &column.name);
        let value = match column.kind {
            ColumnType::Number => Cell::Number(super::csv::num(text).ok_or_else(invalid)?),
            _ => Cell::Text(text.to_string()),
        };
        if !column.accepts(&value) {
            return Err(invalid());
        }
        values.push((column.name.clone(), value));
    }
    Ok(values)
}

fn display(value: &Cell) -> String {
    match value {
        Cell::Number(n) => n.to_string(),
        Cell::Text(s) => s.clone(),
    }
}

fn cell<'a>(row: &'a super::csv_fields::Cells, index: Option<usize>) -> &'a str {
    let Some((raw, quoted)) = index.and_then(|i| row.get(i)) else {
        return "";
    };
    crate::csv_safe::strip_guard(if *quoted { raw } else { raw.trim() })
}

/// The writer splits a role such as wash into kind=blank and blank_kind=wash.
fn import_role(word: &str, subtype: &str, row: usize) -> Result<String> {
    let subtype = subtype.trim().to_ascii_lowercase();
    if subtype.is_empty() {
        return Ok(word.trim().into());
    }
    let kind = word.trim();
    if super::BLANK_TYPES.contains(&subtype.as_str())
        && (kind.is_empty()
            || kind.eq_ignore_ascii_case("blank")
            || kind.eq_ignore_ascii_case(&subtype))
    {
        Ok(subtype)
    } else {
        Err(super::csv::bad(row, "blank_kind"))
    }
}

/// Reads the rows and logs the columns that are not used.
fn read_rows(
    table: &Table,
    text: &str,
    sep: Option<char>,
    log: &mut Vec<String>,
    mappings: &mut Vec<String>,
) -> Result<Vec<Row>> {
    let text = crate::csv_safe::past_sep(text);
    let recs = read_fields(text, sep.unwrap_or_else(|| detect(text)), false)?;
    let head = recs.first().ok_or_else(|| super::csv::bad(1, "file"))?;
    // `sample_type` is the name of the role in the web export of the sample table
    let named = |h: &str| match h.trim().eq_ignore_ascii_case("sample_type") {
        true => Some("kind"),
        false => field_of(h),
    };
    let fields: Vec<Option<&str>> = head.iter().map(|(h, _)| named(h)).collect();
    let at = |f: &str| fields.iter().position(|x| *x == Some(f));
    let (file, name, role, group) = (at("file"), at("sample_id"), at("kind"), at("group"));
    let (hash, sub, blank) = (at("sha256"), at("sub_sample"), at("blank_kind"));
    if file.is_none() && hash.is_none() {
        return Err(super::csv::bad(1, "file"));
    }
    let Read {
        columns,
        clocks,
        studied,
    } = header::read(table, head, &fields, log, mappings)?;
    recs[1..]
        .iter()
        .enumerate()
        .filter(|(_, r)| r.iter().any(|c| !c.0.trim().is_empty()))
        .map(|(k, r)| {
            if r.len() > head.len() {
                return Err(super::csv::bad(k + 2, ""));
            }
            Ok(Row {
                extra: extras(r, &columns, k + 2)?,
                phase: phase::read(r, &clocks, k + 2)?,
                study: study::read(r, &studied, k + 2)?,
                n: k + 2,
                hash: cell(r, hash).trim().into(),
                sub: cell(r, sub).into(),
                key: file
                    .and_then(|i| r.get(i))
                    .map_or("", |c| crate::csv_safe::strip_guard(&c.0))
                    .to_string(),
                name: cell(r, name).into(),
                role: import_role(cell(r, role), cell(r, blank), k + 2)?,
                group: cell(r, group).into(),
            })
        })
        .collect()
}

/// Lays the row `r` over the sample `s`, logging each value it changes; false when the role word is not a role.
fn apply(s: &mut Sample, r: &Row, log: &mut Vec<String>) -> bool {
    let file = s.file.clone();
    let mut change = |what: &str, from: &str, to: &str| {
        if from != to {
            log.push(obj(&[
                ("what", what.into()),
                ("row", r.n.to_string()),
                ("file", file.clone()),
                ("from", from.into()),
                ("to", to.into()),
            ]));
        }
    };
    if !r.name.is_empty() {
        change("sample_name", &s.sample_id, &r.name);
        s.sample_id = r.name.clone();
    }
    if !r.group.is_empty() {
        change("group", &s.group, &r.group);
        s.group = r.group.clone();
    }
    for (name, value) in &r.extra {
        let before = s.extra_of(name).map_or_else(String::new, display);
        change(&format!("extra:{name}"), &before, &display(value));
        s.set_extra(name, value.clone());
    }
    phase::apply(s, &r.phase, &mut change);
    study::apply(s, &r.study, &mut change);
    if r.role.is_empty() {
        return true;
    }
    let Some((kind, blank)) = role_of(&r.role) else {
        return false;
    };
    if kind == "blank" && s.kind == "blank" && blank.is_none() {
        return true;
    }
    let label = |role: &str, subtype: Option<&str>| match subtype {
        Some(b) => format!("{role}/{b}"),
        None => role.to_string(),
    };
    let before = label(&s.kind, s.blank_kind.as_deref());
    change("role", &before, &label(kind, blank));
    s.kind = kind.into();
    s.blank_kind = blank.map(String::from);
    true
}

/// Rows matched to files: for each file the rows (indices) that name it, and the rows that name none or several.
fn match_rows(
    samples: &[Sample],
    rows: &[Row],
    names: &[String],
    log: &mut Vec<String>,
) -> (Vec<Vec<usize>>, Vec<String>) {
    let mut by_file: Vec<Vec<usize>> = vec![Vec::new(); names.len()];
    let mut unmatched = Vec::new();
    for (k, r) in rows.iter().enumerate() {
        let (name_rule, named) = if r.key.trim().is_empty() {
            ("exact", Vec::new())
        } else {
            candidates(&r.key, names)
        };
        let (rule, mut hit) = if r.hash.is_empty() {
            (name_rule, named.clone())
        } else {
            (
                "sha256",
                samples
                    .iter()
                    .enumerate()
                    .filter(|(_, s)| s.sha256.eq_ignore_ascii_case(&r.hash))
                    .map(|(i, _)| i)
                    .collect(),
            )
        };
        if !r.sub.is_empty() {
            hit.retain(|&i| samples[i].sub == r.sub);
        }
        // A stale name is allowed, but a name pointing elsewhere is a conflict.
        let conflict =
            !named.is_empty() && !hit.is_empty() && !hit.iter().any(|i| named.contains(i));
        let why = if conflict {
            "identity conflict"
        } else if hit.is_empty() {
            "no file"
        } else {
            "ambiguous"
        };
        if let [i] = hit.as_slice()
            && !conflict
        {
            by_file[*i].push(k);
            if rule != "exact" {
                let m = format!("match:{rule}");
                log.push(obj(&[
                    ("what", m),
                    ("row", r.n.to_string()),
                    ("file", names[*i].clone()),
                    ("from", r.key.clone()),
                    ("to", names[*i].clone()),
                ]));
            }
            continue;
        }
        let near: Vec<String> = hit.iter().map(|&i| names[i].clone()).collect();
        unmatched.push(obj(&[
            ("row", r.n.to_string()),
            ("file", r.key.clone()),
            ("why", why.into()),
            ("candidates", quoted(&near)),
        ]));
    }
    (by_file, unmatched)
}

/// What laying the rows over the samples found: duplicate rows, unknown roles, how many files got a row and whether any duplicates disagree.
#[derive(Default)]
struct Settled {
    duplicates: Vec<String>,
    unknown: Vec<String>,
    matched: usize,
    conflict: bool,
}

/// Lays the first row of each file over its sample; a file with several rows is a duplicate (the first is kept, the others are the evidence).
fn settle(
    table: &mut Table,
    rows: &[Row],
    by_file: &[Vec<usize>],
    log: &mut Vec<String>,
) -> Settled {
    let mut st = Settled::default();
    for (i, ks) in by_file.iter().enumerate() {
        let Some(&first) = ks.first() else { continue };
        let file = table.samples[i].file.clone();
        st.matched += 1;
        if ks.len() > 1 {
            let key = |k: usize| (&rows[k].name, &rows[k].role, &rows[k].group, &rows[k].extra);
            let differ = ks.iter().any(|&k| {
                let (a, b) = (&rows[k], &rows[first]);
                key(k) != key(first) || a.phase != b.phase || a.study != b.study
            });
            st.conflict |= differ;
            let nums: Vec<String> = ks.iter().map(|&k| rows[k].n.to_string()).collect();
            let kept = rows[first].n.to_string();
            st.duplicates.push(obj(&[
                ("file", file.clone()),
                ("rows", list(&nums)),
                ("conflict", differ.to_string()),
                ("kept", kept.clone()),
            ]));
            log.push(obj(&[
                ("what", "duplicate_first".into()),
                ("row", kept.clone()),
                ("file", file.clone()),
                ("from", nums.join(",")),
                ("to", kept),
            ]));
        }
        if !apply(&mut table.samples[i], &rows[first], log) {
            st.unknown.push(obj(&[
                ("row", rows[first].n.to_string()),
                ("file", file),
                ("value", rows[first].role.clone()),
            ]));
        }
    }
    st
}

/// A sample name on several files: evidence only, one sample in the two polarities is two files with one name.
fn shared_names(table: &Table) -> Vec<String> {
    let mut shared: Vec<(&str, Vec<&str>)> = Vec::new();
    for s in table.samples.iter().filter(|s| !s.sample_id.is_empty()) {
        match shared.iter_mut().find(|(id, _)| *id == s.sample_id) {
            Some((_, files)) => files.push(&s.file),
            None => shared.push((&s.sample_id, vec![&s.file])),
        }
    }
    let files = |f: &[&str]| quoted(&f.iter().map(|x| x.to_string()).collect::<Vec<_>>());
    shared
        .iter()
        .filter(|(_, f)| f.len() > 1)
        .map(|(id, f)| obj(&[("name", id.to_string()), ("files", files(f))]))
        .collect()
}

/// The table the rows go over: the given `samples/1`, else the samples the names of `files` propose.
fn base_table(v: &Value, input: &str) -> Result<Table> {
    match v.get("samples") {
        Some(doc) => table_from_value(doc),
        None => Ok(Table {
            samples: propose(&files_of(input)?),
            columns: Vec::new(),
        }),
    }
}

/// `{"text", "separator"?, "files": [{"name","sha256"?}] | "samples": <samples/1>}` -> `sample-import/1`: the samples with the rows laid over them and the report
/// (`status` complete | partial, `rows`, `matched`, `unmatched_rows`, `unmatched_files`, `duplicates`, `unknown_roles`, `shared_names`, `choices`).
pub fn import(input: &str) -> Result<String> {
    let v = parse(input.as_bytes())?;
    let text = v
        .get("text")
        .and_then(|x| x.str())
        .ok_or_else(|| Error::new("error.badRequest"))?;
    let sep = sep_of(&v)?;
    let mut table = base_table(&v, input)?;
    let mut log = Vec::new();
    let mut mappings = Vec::new();
    let rows = read_rows(&table, text, sep, &mut log, &mut mappings)?;
    let names: Vec<String> = table.samples.iter().map(|s| s.file.clone()).collect();
    let (by_file, unmatched) = match_rows(&table.samples, &rows, &names, &mut log);
    let st = settle(&mut table, &rows, &by_file, &mut log);
    let kept: Vec<_> = (by_file.iter().enumerate())
        .filter_map(|(i, ks)| Some((i, &rows[*ks.first()?].study)))
        .collect();
    study::renumber(&mut table.samples, &kept);
    let free: Vec<String> = (0..names.len())
        .filter(|&i| by_file[i].is_empty())
        .map(|i| names[i].clone())
        .collect();
    let complete = unmatched.is_empty() && free.is_empty() && !st.conflict && st.unknown.is_empty();
    let mut o = Out::default();
    o.raw("{\"report\":{\"choices\":").raw(&list(&log));
    o.raw(",\"columns\":").raw(&list(&mappings));
    o.raw(",\"duplicates\":").raw(&list(&st.duplicates));
    o.raw(",\"matched\":").int(st.matched as i64);
    o.raw(",\"rows\":").int(rows.len() as i64);
    o.raw(",\"shared_names\":")
        .raw(&list(&shared_names(&table)));
    o.raw(",\"status\":")
        .str(if complete { "complete" } else { "partial" });
    o.raw(",\"unknown_roles\":").raw(&list(&st.unknown));
    o.raw(",\"unmatched_files\":").raw(&quoted(&free));
    o.raw(",\"unmatched_rows\":").raw(&list(&unmatched));
    o.raw("},\"samples\":").raw(&table_to_json(&table));
    o.raw(",\"schema\":").str(SCHEMA).raw("}");
    Ok(o.0)
}
