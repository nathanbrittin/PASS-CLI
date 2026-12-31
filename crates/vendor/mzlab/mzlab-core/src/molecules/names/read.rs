//! The `name` readings of `read/1` (op `read` of the molecules): every compound a typed name may be, over the catalogue, the molecules of the user and the
//! contaminant lists, with the adduct and the signed shift written after it (`dibutyl phthalate [M+Na]+`, `DBP+16`). A name shared by compounds of
//! different formula keeps all of them `exact`: the person picks. The other kinds of `read/1` are in `textread`, which holds no names.

use super::super::fold::fold;
use super::super::levels::Archive;
use super::{list_formula, text_hits, Hit, Item, Names};
use crate::json::Value;
use crate::jsonb::{int, num, opt, text, write, Obj};
use crate::textread::adduct_in;

/// Readings answered when the request does not say.
const LIMIT: usize = 8;

/// One way to cut the typed text: the name, and what stands after it.
struct Part {
    head: String,
    adduct: Option<&'static str>,
    offset: Option<f64>,
}

/// The signed shift closing a text (`+16`, `- 18`, a sign alone while it is typed): the text before it and its value.
fn shift(t: &str) -> Option<(&str, Option<f64>)> {
    let i = t.rfind(['+', '-']).filter(|&i| i > 0)?;
    let n = t[i + 1..].trim();
    if !n
        .chars()
        .all(|c| c.is_ascii_digit() || matches!(c, '.' | ','))
    {
        return None;
    }
    let v = n.replace(',', ".").parse::<f64>().ok();
    Some((
        &t[..i],
        v.map(|v| if t[i..].starts_with('-') { -v } else { v }),
    ))
}

/// The whole text first (`2,4-D`, `PCB-1` are names as they stand), then without its adduct, its shift, or both.
fn parts(typed: &str) -> Vec<Part> {
    let t = typed.trim().replace('−', "-");
    let mut v = Vec::new();
    let mut cut = |t: &str, offset: Option<f64>| {
        v.push(Part {
            head: fold(t),
            adduct: None,
            offset,
        });
        if let (h, adduct @ Some(_)) = adduct_in(t.trim()) {
            v.push(Part {
                head: fold(&h),
                adduct,
                offset,
            });
        }
    };
    cut(&t, None);
    if let Some((h, offset)) = shift(&t) {
        cut(h, offset);
    }
    v
}

struct Found {
    name: String,
    formula: String,
    adduct: Option<String>,
    source: String,
    exact: bool,
    score: u32,
}

/// The entry of a hit: a molecule that is an ion by itself brings the adduct of its record. `None` without a formula (an entry known by its mass alone).
fn found(a: &Archive, h: &Hit, head: &str) -> Option<Found> {
    let (name, formula, adduct, source) = match h.item {
        Item::Mol(k) => {
            let m = &a.all[k];
            let ad = m.adducts.first().filter(|_| m.load != 0);
            (&m.name, m.formula.clone(), ad.cloned(), &m.origin.kind)
        }
        Item::List(k) => {
            let e = &a.lists[k];
            let ad = Some(e.adduct.clone()).filter(|x| !x.is_empty());
            (&e.name, list_formula(&e.formula), ad, &e.list)
        }
    };
    let score = match h.rank {
        0 if fold(name) == head => 95,
        0 => 90,
        1 => 60,
        2 => 55,
        3 => 50,
        _ => 20 + (h.sim * 20.0) as u32,
    };
    (!formula.is_empty()).then(|| Found {
        name: name.clone(),
        formula,
        adduct,
        source: source.clone(),
        exact: h.rank == 0,
        score,
    })
}

/// The compounds of one name, best first; the same name and formula in more lists is one entry (its first adduct stays), and so are two entries of one
/// formula that both answer to the text (`DBP` in the catalogue and in a list, also as a synonym or in brackets): they give the same ion, with the adduct
/// of the list. An entry whose whole name is the text wins over those that have it as a synonym or in brackets.
fn compounds(a: &Archive, names: &Names, head: &str) -> Vec<Found> {
    let mut hits = Vec::new();
    text_hits(names, head, &mut hits);
    let mut all: Vec<Found> = hits.iter().filter_map(|h| found(a, h, head)).collect();
    crate::sortc::slice_by(&mut all, |x, y| {
        (y.score.cmp(&x.score)).then(x.name.len().cmp(&y.name.len()))
    });
    let whole = all.first().is_some_and(|f| f.score == 95);
    let mut out: Vec<Found> = Vec::new();
    for mut f in all {
        let answers = |x: &Found| x.score >= 90;
        f.exact &= !whole || f.score == 95;
        let same = |o: &&mut Found| {
            o.formula == f.formula
                && ((answers(o) && answers(&f)) || fold(&o.name) == fold(&f.name))
        };
        match out.iter_mut().find(same) {
            Some(o) => o.adduct = o.adduct.take().or(f.adduct),
            None => out.push(f),
        }
    }
    out
}

/// The cut of the text that names compounds: the first with an exact name, else the first with a name that holds it, else the similar names of the whole text.
fn best(a: &Archive, names: &Names, typed: &str) -> Option<(Part, Vec<Found>)> {
    let mut all: Vec<(Part, Vec<Found>)> = parts(typed)
        .into_iter()
        .map(|p| {
            let f = compounds(a, names, &p.head);
            (p, f)
        })
        .collect();
    let at = |least: u32| {
        all.iter()
            .position(|x| x.1.first().is_some_and(|f| f.score >= least))
    };
    let i = at(90).or_else(|| at(50)).unwrap_or(0);
    (i < all.len()).then(|| all.swap_remove(i))
}

/// `{"text", "limit"?}` -> the `read/1` answer with the readings of kind `name`: `{name, formula, adduct, offset_da, source, exact}`.
pub(crate) fn read(a: &mut Archive, req: &Value) -> String {
    let typed = req.get("text").and_then(Value::str).unwrap_or("");
    let limit = req.get("limit").and_then(Value::f64);
    let limit = limit.map_or(LIMIT, |x| x as usize);
    let names = a
        .names
        .take()
        .unwrap_or_else(|| Names::build(&a.all, &a.lists));
    let got = best(a, &names, typed);
    a.names = Some(names);
    let row = |p: &Part, f: Found| {
        Obj::new()
            .put("kind", text("name"))
            .put("score", int(i64::from(f.score)))
            .put("name", text(&f.name))
            .put("formula", text(&f.formula))
            .put(
                "adduct",
                p.adduct
                    .map(str::to_string)
                    .or(f.adduct)
                    .map_or(Value::Null, |x| text(&x)),
            )
            .put("offset_da", opt(p.offset))
            .put("source", text(&f.source))
            .b("exact", f.exact)
            .done()
    };
    let rows: Vec<Value> = got.map_or(Vec::new(), |(p, f)| {
        f.into_iter().take(limit).map(|x| row(&p, x)).collect()
    });
    let none = rows.is_empty();
    let context = Obj::new()
        .b("hr", false)
        .i("pol", 0)
        .put("ans", num(0.0))
        .done();
    let mut o = Obj::new()
        .put("schema", text("read/1"))
        .put("text", text(typed))
        .put("context", context)
        .put("readings", Value::Arr(rows))
        .put("not_wanted", Value::Arr(Vec::new()));
    if none {
        let params = Obj::new()
            .put("text", text(typed.trim()))
            .i("from", 0)
            .i("to", typed.chars().count() as i64)
            .done();
        let e = Obj::new()
            .put("key", text("err.read.unreadable"))
            .put("params", params);
        o.set("error", e.done());
    }
    write(&o.done())
}
