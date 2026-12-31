//! `reflist/1` in review mode (`"review": true`): a target list to go through from the keyboard. Adds `id`, `rt_min`, `rt_unit` and `charge` to every item;
//! checks the unit of the retention time, the polarity, the adduct and the charge against each other BEFORE any m/z is derived; keeps the row id.
//! Nothing is guessed: a retention time with no unit, or a polarity that contradicts the adduct, is a wrong row with its own error.

use super::{column, error, item, polarity, separator, split, HEAD};
use crate::composition::adduct_atoms;
use crate::elements::{ion_mz, mass};
use crate::error::Result;
use crate::formula_any::parse_formula_any;
use crate::json::Value;
use crate::jsonb::{int, num, opt, text, write, Obj};

/// Longest run in minutes that is believed: a larger number is most likely seconds written as minutes.
const RT_MAX_MIN: f64 = 240.0;
/// Largest charge the list accepts.
const CHARGE_MAX: i64 = 6;

fn clean(s: &str) -> String {
    s.to_lowercase()
        .chars()
        .filter(|c| !matches!(c, ' ' | '_' | '-' | '(' | ')' | '[' | ']'))
        .collect()
}

fn unit_of(word: &str) -> Option<&'static str> {
    match word {
        "min" | "mins" | "m" | "minute" | "minutes" => Some("min"),
        "s" | "sec" | "secs" | "second" | "seconds" => Some("s"),
        _ => None,
    }
}

/// The retention time column and the unit its header names (`rt_min`, `RT (s)`); `None` for the unit when the header does not say.
fn rt_column(head: &[String]) -> Option<(usize, Option<&'static str>)> {
    head.iter().enumerate().find_map(|(i, h)| {
        let c = clean(h);
        let rest = c
            .strip_prefix("retentiontime")
            .or_else(|| c.strip_prefix("rt"))?;
        if rest.is_empty() {
            Some((i, None))
        } else {
            unit_of(rest).map(|u| (i, Some(u)))
        }
    })
}

fn find(head: &[String], names: &[&str]) -> Option<usize> {
    head.iter().position(|h| names.contains(&clean(h).as_str()))
}

fn err_id(line: usize, id: &str, key: &str, field: &str, value: &str) -> Value {
    let e = error(line, key, field, value);
    let mut o = Obj::new();
    if let Value::Obj(kv) = &e {
        for (k, v) in kv {
            o.set(k, v.clone());
        }
    }
    o.set("id", text(id));
    o.done()
}

/// `{csv, name, review:true}` -> `reflist/1` with `review: true`.
pub(super) fn route(csv: &str, name: &str) -> Result<String> {
    let (mut items, mut errors): (Vec<Value>, Vec<Value>) = (Vec::new(), Vec::new());
    let mut seen = std::collections::BTreeSet::new();
    let mut rows = crate::csv_safe::records(csv.trim_start_matches('\u{feff}'))
        .filter(|(_, l)| !l.trim().is_empty() && !l.starts_with('#'));
    if let Some((hl, h)) = rows.next() {
        let sep = separator(h);
        let head = split(h, sep);
        let mut col: Vec<Option<usize>> = HEAD.iter().map(|(_, n)| column(&head, n)).collect();
        // `id` is the row id here, never the note
        let id_col = find(&head, &["id", "rowid", "targetid"]);
        if col[5].is_some() && col[5] == id_col {
            col[5] = find(
                &head,
                &["note", "comment", "source", "cas", "casrn", "description"],
            );
        }
        let rt = rt_column(&head);
        let unit_col = find(&head, &["rtunit", "rtunits", "unit"]);
        let charge_col = find(&head, &["charge", "z"]);
        let marks = Marks {
            decision: find(&head, &["decision", "review"]),
            file: find(&head, &["file", "datafile"]),
            scan: find(&head, &["scan", "scanid"]),
        };
        if col[0].is_none() && col[2].is_none() {
            errors.push(err_id(hl, "", "err.reflist.header", "header", h));
        } else {
            for (ln, l) in rows {
                let f = split(l, sep);
                let at = |c: Option<usize>| c.and_then(|i| f.get(i)).map_or("", String::as_str);
                let id = match at(id_col) {
                    "" => ln.to_string(),
                    s => s.to_string(),
                };
                match row(ln, &id, &col, &f, rt, (unit_col, charge_col), &marks) {
                    Ok(v) if seen.insert(id.clone()) => items.push(v),
                    Ok(_) => errors.push(err_id(ln, &id, "err.reflist.idTwice", "id", &id)),
                    Err(e) => errors.push(e),
                }
            }
        }
    } else {
        errors.push(err_id(1, "", "err.reflist.empty", "file", ""));
    }
    let compounds = super::names(&items);
    let o = Obj::new()
        .put("schema", text("reflist/1"))
        .put("name", text(name))
        .b("review", true)
        .i("compounds", compounds as i64)
        .put("items", Value::Arr(items))
        .put("errors", Value::Arr(errors))
        .done();
    Ok(write(&o))
}

type Extra = (Option<usize>, Option<usize>);

/// The columns of an earlier review that travel with the row: the analyst's decision (never a confidence level) and where it was made.
struct Marks {
    decision: Option<usize>,
    file: Option<usize>,
    scan: Option<usize>,
}

fn row(
    line: usize,
    id: &str,
    col: &[Option<usize>],
    f: &[String],
    rt: Option<(usize, Option<&'static str>)>,
    extra: Extra,
    marks: &Marks,
) -> std::result::Result<Value, Value> {
    let at = |c: Option<usize>| c.and_then(|i| f.get(i)).map_or("", String::as_str);
    let get = |k: usize| at(col[k]);
    let bad = |key: &str, field: &str, value: &str| err_id(line, id, key, field, value);
    let (pol_t, adduct) = (get(3), get(4));
    // the retention time: a number and a unit that the file states
    let rt_min = match rt {
        Some((i, header_unit)) if !at(Some(i)).is_empty() => Some(
            rt_minutes(at(Some(i)), header_unit, at(extra.0)).map_err(|(k, f, v)| bad(k, f, &v))?,
        ),
        _ => None,
    };
    let decision = at(marks.decision).to_lowercase();
    let scan = at(marks.scan);
    check_marks(&decision, at(marks.decision), scan).map_err(|(k, f, v)| bad(k, f, &v))?;
    let charge = parse_charge(at(extra.1)).map_err(|(k, f, v)| bad(k, f, &v))?;
    let said = polarity(pol_t).unwrap_or(0);
    check_polarity(charge, adduct, said).map_err(|(k, f, v)| bad(k, f, &v))?;
    // a charge over one with no m/z and no adduct: the proton adds or leaves `|z|` times
    let multi = charge.filter(|z| z.abs() > 1 && get(0).is_empty() && adduct.is_empty());
    // a name the export prefixed with an apostrophe (a spreadsheet would run `=...` as a formula) is read back as it was
    let name = match get(1).strip_prefix('\'') {
        Some(rest) if rest.starts_with(['=', '+', '@', '-']) => rest,
        _ => get(1),
    };
    let base = item(line, |k| match k {
        4 if multi.is_some() => "",
        1 => name,
        _ => get(k),
    });
    let v = match (base, multi) {
        (Ok(v), None) => v,
        (Err(e), _) => return Err(with_id(&e, id)),
        (Ok(v), Some(z)) => {
            let mz = multiply_charged(get(2), z).map_err(|(k, f, v)| bad(k, f, &v))?;
            replace(
                &v,
                &[
                    ("mz", num((mz * 1e5).round() / 1e5)),
                    ("adduct", text("")),
                    ("pol", int(z.signum())),
                ],
            )
        }
    };
    let pol_ion = if said != 0 {
        said.signum()
    } else {
        v.get("pol").and_then(Value::f64).unwrap_or(0.0) as i64
    };
    let fields = [
        ("id", text(id)),
        ("rt_min", opt(rt_min)),
        ("decision", text(&decision)),
        ("file", text(at(marks.file))),
        ("scan", text(scan)),
        ("rt_unit", text(if rt_min.is_some() { "min" } else { "" })),
        (
            "charge",
            int(charge.unwrap_or(if multi.is_some() { 0 } else { pol_ion })),
        ),
    ];
    Ok(replace(&v, &fields))
}

/// The decision is one of three words (or empty) and the scan a whole number: nothing else travels with a row.
fn check_marks(decision: &str, shown: &str, scan: &str) -> std::result::Result<(), Fail> {
    if !matches!(decision, "" | "accepted" | "uncertain" | "rejected") {
        return Err(("err.reflist.decision", "decision", shown.into()));
    }
    if !scan.is_empty() && scan.parse::<u64>().is_err() {
        return Err(("err.reflist.scan", "scan", scan.into()));
    }
    Ok(())
}

/// The charge column: empty, or a whole number from ±1 to ±`CHARGE_MAX`.
fn parse_charge(t: &str) -> std::result::Result<Option<i64>, Fail> {
    if t.is_empty() {
        return Ok(None);
    }
    match t.replace('+', "").parse::<i64>() {
        Ok(z) if z != 0 && z.abs() <= CHARGE_MAX => Ok(Some(z)),
        _ => Err(("err.reflist.charge", "charge", t.into())),
    }
}

/// A refused field: the error key, the field and the text that was read.
type Fail = (&'static str, &'static str, String);

/// The retention time in minutes: a number of at least 0 with a unit the header or the `rt_unit` cell states (never guessed), not above `RT_MAX_MIN`.
fn rt_minutes(
    t: &str,
    header_unit: Option<&'static str>,
    cell: &str,
) -> std::result::Result<f64, Fail> {
    let v = match t.replace(',', ".").parse::<f64>() {
        Ok(v) if v.is_finite() && v >= 0.0 => v,
        _ => return Err(("err.reflist.rt", "rt", t.into())),
    };
    let word = clean(cell);
    let unit = match (header_unit, word.as_str()) {
        (Some(u), "") => u,
        (_, w) if !w.is_empty() => {
            unit_of(w).ok_or(("err.reflist.rtUnit", "rt_unit", cell.to_string()))?
        }
        _ => return Err(("err.reflist.rtUnit", "rt_unit", String::new())),
    };
    let m = if unit == "s" { v / 60.0 } else { v };
    if m > RT_MAX_MIN {
        return Err(("err.reflist.rtRange", "rt", t.into()));
    }
    Ok(m)
}

/// The charge, the adduct and the polarity must tell one story.
fn check_polarity(charge: Option<i64>, adduct: &str, said: i64) -> std::result::Result<(), Fail> {
    let from_adduct = adduct_atoms(adduct).map(|(_, z)| i64::from(z));
    if let (Some(z), Some(za)) = (charge, from_adduct)
        && z != za
    {
        return Err((
            "err.reflist.chargeAdduct",
            "charge",
            format!("{z} {adduct}"),
        ));
    }
    let implied = from_adduct.or(charge.map(i64::signum)).unwrap_or(0);
    if said != 0 && implied != 0 && said.signum() != implied.signum() {
        let sign = |p: i64| if p > 0 { "+" } else { "-" };
        let what = if adduct.is_empty() {
            sign(implied)
        } else {
            adduct
        };
        return Err((
            "err.reflist.polarityAdduct",
            "polarity",
            format!("{} {what}", sign(said)),
        ));
    }
    Ok(())
}

/// m/z of a molecule that takes or loses `|z|` protons.
fn multiply_charged(formula: &str, z: i64) -> std::result::Result<f64, Fail> {
    let f = parse_formula_any(formula)
        .map_err(|_| ("err.reflist.formula", "formula", formula.to_string()))?;
    let neutral = mass(&f);
    let h = ion_mz(neutral, "[M+H]+").unwrap_or(neutral) - neutral;
    Ok((neutral + z as f64 * h) / z.abs() as f64)
}

fn with_id(e: &Value, id: &str) -> Value {
    replace(e, &[("id", text(id))])
}

/// The object `v` with the keys given set (added at the end when new).
fn replace(v: &Value, set: &[(&str, Value)]) -> Value {
    let mut o = Obj::new();
    if let Value::Obj(kv) = v {
        for (k, x) in kv {
            o.set(k, x.clone());
        }
    }
    for (k, x) in set {
        o.set(k, x.clone());
    }
    o.done()
}
