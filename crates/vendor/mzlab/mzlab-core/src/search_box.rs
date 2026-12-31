//! The answer of the search box (`search/1`): what a typed text is compatible with, as groups of rows. Each row carries its kind, the key of its
//! label, the values to show (already written with their decimals) and one action verb (`xic`, `go_rt`, `profile`, `open_tab`, `link`), never HTML.
//! The page, the app and `mzlab-cli search` send the same request and get the same bytes; the tolerances are request parameters, echoed in `params`.

mod calc;
mod cmdargs;
mod convert;
mod formula;
pub mod frag;
mod names;
pub mod read;
mod request;
mod row;
mod scanfile;
mod series;
pub(crate) mod smiles;
mod spectrum;

use crate::error::Result;
pub use crate::json::number as jn;
use crate::json::{parse, Out, Value};
use crate::sortc;
use read::Kind;
pub use request::{request, Req, Tol};
use row::signed;
pub use row::{fixed, quote, short, unit, Row};

/// The common neutral losses (the formulas of the «Neutral losses» panel, `perdite.js`; `tests/test_search_route.py` keeps the two equal).
pub const LOSSES: [&str; 23] = [
    "CH3", "NH3", "H2O", "HF", "HCN", "CO", "C2H4", "CH2O", "CH4O", "H2S", "HCl", "Cl", "C2H2O",
    "C3H6", "CO2", "CH2O2", "NO2", "C4H8", "C2H3NO", "SO2", "C6H6", "HBr", "SO3",
];
/// Most features of the table listed for one question.
const MAX_FEAT: usize = 5;

/// One group of rows: `(id, title key, rows)`.
pub type Group = (&'static str, &'static str, Vec<String>);

/// What the answer still needs from the caller (`contam`, `names`): the page loads it and asks again.
pub struct Answer {
    pub hr: bool,
    pub groups: Vec<Group>,
    pub needs: Vec<&'static str>,
    pub ion: Option<(String, String)>,
    /// The m/z of the question (a number, a typed m/z, an ion): the page asks the open files where it is.
    pub mz: Option<f64>,
    /// A fragment text (`frag C7H7+`) rewritten for `op=find`, formulas as numbers.
    pub ms2: Option<String>,
    /// The members of a homologue series (`CF2 series 412.9664`): the page asks the open files where each one is.
    pub mzs: Option<Vec<f64>>,
}

fn f(v: &Value, k: &str) -> Option<f64> {
    v.get(k).and_then(Value::f64).filter(|x| x.is_finite())
}

fn s<'a>(v: &'a Value, k: &str) -> &'a str {
    v.get(k).and_then(Value::str).unwrap_or("")
}

/// The jump rows: the XIC of an m/z (only with scans) and the cursor to an RT (with a chromatogram; a bare number only inside its range,
/// a typed «rt» anywhere: the cursor is clamped to the data).
#[inline(never)]
fn jump_rows(q: &Req, mz: Option<f64>, rt: Option<f64>, inside: bool) -> Vec<Group> {
    let mut rows = Vec::new();
    if let Some(m) = mz.filter(|_| q.scans) {
        let args = format!("{{\"mz\":{}}}", jn(m));
        rows.push(
            Row::new("xic", "pal.go.mz")
                .v("mz", &short(m))
                .act("", "xic", &args),
        );
    }
    let ok = |t: &f64| {
        q.rt_range
            .is_some_and(|(a, b)| !inside || (*t >= a && *t <= b))
    };
    if let Some(t) = rt.filter(ok) {
        let args = format!("{{\"rt\":{}}}", jn(t));
        rows.push(
            Row::new("go_rt", "pal.go.rt")
                .v("rt", &short(t))
                .act("", "go_rt", &args),
        );
    }
    if rows.is_empty() {
        Vec::new()
    } else {
        vec![("jump", "pal.res.jump", rows)]
    }
}

/// What a table question asks: one ID, any of some m/z, or an RT.
pub enum Ask<'a> {
    Id(&'a str),
    Mz(Vec<f64>),
    Rt(f64),
}

/// The features of the table that fit, nearest first (at most five), with an optional compound name shown first.
#[inline(never)]
pub fn table_rows(q: &Req, hr: bool, ask: &Ask, label: &str) -> Vec<Group> {
    let Some(feats) = q.table.filter(|t| !t.is_empty()) else {
        return Vec::new();
    };
    let id_of = |v: &Value| match v.get("id") {
        Some(Value::Str(x)) => x.clone(),
        Some(Value::Num(n)) => short(*n),
        _ => String::new(),
    };
    let dist = |ft: &Value| -> Option<f64> {
        let (mz, rt) = (
            f(ft, "mz").unwrap_or(f64::NAN),
            f(ft, "rt").unwrap_or(f64::NAN),
        );
        match ask {
            Ask::Id(id) => (id_of(ft) == *id).then_some(0.0),
            Ask::Mz(ms) if !ms.is_empty() => {
                let d = ms.iter().fold(f64::INFINITY, |a, m| a.min((mz - m).abs()));
                (d <= if hr { mz * q.tol.ppm * 1e-6 } else { q.tol.da }).then_some(d)
            }
            Ask::Rt(t) => Some((rt - t).abs()).filter(|d| *d <= q.tol.rt),
            Ask::Mz(_) => None,
        }
    };
    let mut hits: Vec<(usize, f64)> = feats
        .iter()
        .enumerate()
        .filter_map(|(i, ft)| dist(ft).map(|d| (i, d)))
        .collect();
    sortc::by(&mut hits, |a, b| a.1.total_cmp(&b.1).then(a.0.cmp(&b.0)));
    let rows: Vec<String> = hits
        .iter()
        .take(MAX_FEAT)
        .map(|&(i, _)| {
            let ft = &feats[i];
            let (mz, rt) = (f(ft, "mz").unwrap_or(0.0), f(ft, "rt").unwrap_or(0.0));
            let args = format!("{{\"mz\":{},\"rt\":{}}}", jn(mz), jn(rt));
            Row::new("feature", "pal.row.feat")
                .v("id", &id_of(ft))
                .v("mz", &fixed(mz, if hr { 4 } else { 1 }))
                .v("rt", &fixed(rt, 2))
                .v("label", label)
                .act("pal.row.featd", "profile", &args)
        })
        .collect();
    if rows.is_empty() {
        Vec::new()
    } else {
        vec![("table", "pal.res.table", rows)]
    }
}

/// The adducts of the calculator (`adduct_table`): one parse for the number and the formula answers.
pub fn catalog(formula: &str) -> Result<Value> {
    let t = crate::adduct_table::table(formula, "", "", "")?;
    parse(t.as_bytes())
}

/// The `mz-match/1` request of a number: the built-in losses, the adducts of the calculator and the contaminants that have an m/z.
fn match_body(q: &Req, x: f64, hr: bool, cat: &Value, items: &[&Value]) -> String {
    let mut o = Out::default();
    o.raw("{\"x\":")
        .num(x)
        .raw(",\"hr\":")
        .raw(if hr { "true" } else { "false" });
    o.raw(",\"tol_mda\":")
        .num(q.tol.mda)
        .raw(",\"tol_ppm\":")
        .num(q.tol.ppm)
        .raw(",\"losses\":[");
    for (i, l) in LOSSES.iter().enumerate() {
        o.raw(if i > 0 { ",{\"id\":" } else { "{\"id\":" })
            .str(l)
            .raw(",\"f\":")
            .str(l)
            .raw("}");
    }
    o.raw("],\"adducts\":[");
    for (i, a) in rows_of(cat).iter().enumerate() {
        o.raw(if i > 0 { ",{\"id\":" } else { "{\"id\":" })
            .str(s(a, "n"));
        o.raw(",\"k\":")
            .num(f(a, "k").unwrap_or(1.0))
            .raw(",\"add\":")
            .str(s(a, "add"));
        o.raw(",\"sub\":")
            .str(s(a, "sub"))
            .raw(",\"z\":")
            .num(f(a, "z").unwrap_or(1.0))
            .raw("}");
    }
    o.raw("],\"contam\":[");
    for (i, c) in items.iter().enumerate() {
        o.raw(if i > 0 { ",{\"id\":\"" } else { "{\"id\":\"" })
            .raw(&i.to_string());
        o.raw("\",\"mz\":")
            .num(f(c, "mz").unwrap_or(0.0))
            .raw(",\"pol\":")
            .num(f(c, "pol").unwrap_or(0.0))
            .raw("}");
    }
    o.raw("]}");
    o.0
}

/// The rows of the adduct catalogue.
fn rows_of(cat: &Value) -> &[Value] {
    cat.get("rows").map(Value::arr).unwrap_or_default()
}

/// The shift of a catalogue adduct as the calculator writes it: `2M +22.9892`, `+1.0073 ÷2`.
fn shift_text(a: &Value) -> String {
    let (k, z) = (f(a, "k").unwrap_or(1.0), f(a, "z").unwrap_or(1.0).abs());
    let km = if k > 1.0 {
        format!("{}M ", short(k))
    } else {
        String::new()
    };
    let zs = if z > 1.0 {
        format!(" ÷{}", short(z))
    } else {
        String::new()
    };
    format!("{km}{}{zs}", signed(f(a, "shift").unwrap_or(0.0), 4))
}

/// The rows of the losses, adduct shifts and contaminants a number is compatible with (`mz-match/1`), the «more» row included.
#[inline(never)]
pub(super) fn compat_rows(q: &Req, x: f64, hr: bool, contam: &[Value]) -> Result<Vec<String>> {
    let items: Vec<&Value> = contam.iter().filter(|c| f(c, "mz").is_some()).collect();
    let cat = catalog("")?;
    let r = parse(crate::search::match_number(&match_body(q, x, hr, &cat, &items))?.as_bytes())?;
    let tab = |t: &str| format!("{{\"tab\":\"{t}\"}}");
    let lists = format!("{{\"tab\":\"lists\",\"mz\":{}}}", jn(x));
    let detail = if hr { "pal.d.hr" } else { "pal.d.lr" };
    let mut rows = Vec::new();
    for h in r.get("hits").map(Value::arr).unwrap_or_default() {
        let (kind, id) = (s(h, "kind"), s(h, "id"));
        let label = if kind == "loss" {
            format!("loss.{id}.name")
        } else {
            String::new()
        };
        let mut row = Row::new(kind, &label);
        if hr {
            row = row
                .v("d", &signed(f(h, "error_mda").unwrap_or(0.0) / 1000.0, 4))
                .v("ppm", &signed(f(h, "error_ppm").unwrap_or(0.0), 1));
        }
        rows.push(match kind {
            "loss" => {
                let args = format!("{{\"tab\":\"losses\",\"q\":{}}}", quote(&short(x)));
                row.v("formula", id).act(detail, "open_tab", &args)
            }
            "adduct" => {
                let a = rows_of(&cat).iter().find(|a| s(a, "n") == id);
                let shift = a.map_or(String::new(), shift_text);
                row.v("name", id)
                    .v("shift", &shift)
                    .act(detail, "open_tab", &tab("adducts"))
            }
            _ => {
                let it = id.parse::<usize>().ok().and_then(|i| items.get(i).copied());
                let mz = it.and_then(|c| f(c, "mz")).unwrap_or(0.0);
                row.v("name", it.map_or("", |c| s(c, "name")))
                    .v("adduct", it.map_or("", |c| s(c, "adduct")))
                    .v("mz", &if hr { fixed(mz, 4) } else { unit(mz) })
                    .act(detail, "open_tab", &lists)
            }
        });
    }
    let more = f(&r, "more").unwrap_or(0.0);
    if more > 0.0 {
        rows.push(
            Row::new("more", "pal.more")
                .raw("n", &jn(more))
                .act("", "open_tab", &lists),
        );
    }
    Ok(rows)
}

/// A number: the losses, adduct shifts and contaminants it is compatible with (`mz-match/1`), then the jumps, then the table.
#[inline(never)]
fn for_number(q: &Req, x: f64, hr: bool, out: &mut Answer) -> Result<()> {
    let Some(contam) = q.contam else {
        out.needs.push("contam");
        return Ok(());
    };
    let rows = compat_rows(q, x, hr, contam)?;
    if !rows.is_empty() {
        out.groups.push(("compat", "pal.res.compat", rows));
    }
    out.groups.extend(jump_rows(q, Some(x), Some(x), true));
    out.groups.extend(table_rows(q, hr, &Ask::Mz(vec![x]), ""));
    Ok(())
}

/// The groups of a request, in the order the search box shows them.
pub fn answer(q: &Req) -> Result<(Kind, Answer)> {
    let kind = read::classify(&q.text);
    let mut out = Answer {
        hr: q.hr_files.unwrap_or(true),
        groups: Vec::new(),
        needs: Vec::new(),
        ion: None,
        mz: None,
        ms2: None,
        mzs: None,
    };
    if let Some(t) = frag::resolve_text(&q.text) {
        out.ms2 = Some(t);
        return Ok((Kind::Word, out));
    }
    if let Some(id) = read::feature_id(&q.text) {
        out.groups = table_rows(q, out.hr, &Ask::Id(id), "");
        return Ok((Kind::Word, out));
    }
    if scanfile::scan_rows(q, &mut out) {
        return Ok((Kind::Jump, out));
    }
    if cmdargs::answer(q, &mut out) {
        return Ok((Kind::Jump, out));
    }
    if calc::answer(q, &mut out)? {
        return Ok((Kind::Calc, out));
    }
    // a SMILES is tried before the formula reading (`c1ccccc1` would read as C6); no SMILES leaves the old readings alone
    let smiles_done = matches!(kind, Kind::Word | Kind::Formula) && smiles::rows(q, &mut out);
    match kind {
        Kind::Number => {
            let x = read::number(&q.text).unwrap_or(0.0).abs();
            out.hr = q.hr_files.unwrap_or(read::decimals(&q.text) >= 3);
            out.mz = Some(x);
            for_number(q, x, out.hr, &mut out)?;
        }
        Kind::Jump => {
            if let Some((mass, adduct)) = read::adduct_mass(&q.text) {
                formula::for_adduct_mass(q, mass, adduct, &mut out);
            }
            let j = read::jump(&q.text).unwrap_or_default();
            out.groups.extend(jump_rows(q, j.mz, j.rt, false));
            out.mz = out.mz.or(j.mz);
            let ask = match (j.mz, j.rt) {
                (Some(m), _) => Ask::Mz(vec![m]),
                (_, Some(t)) => Ask::Rt(t),
                _ => Ask::Mz(Vec::new()),
            };
            out.groups.extend(table_rows(q, out.hr, &ask, ""));
        }
        _ if smiles_done => {}
        Kind::Word => names::for_word(q, &mut out)?,
        Kind::Formula => formula::for_formula(q, &mut out),
        Kind::Empty | Kind::Calc => {}
    }
    if matches!(kind, Kind::Word | Kind::Formula) {
        scanfile::file_rows(q, &mut out);
    }
    if let Some(x) = out.mz {
        spectrum::rows(q, x, out.hr, &mut out);
    }
    Ok((kind, out))
}

/// The `search/1` JSON of a request.
pub fn route(req: &str) -> Result<String> {
    let r = parse(req.as_bytes())?;
    let q = request(&r)?;
    let (kind, a) = answer(&q)?;
    let mut o = Out::default();
    o.raw("{\"schema\":\"search/1\",\"text\":")
        .str(&q.text)
        .raw(",\"kind\":")
        .str(kind.name());
    o.raw(",\"hr\":")
        .raw(if a.hr { "true" } else { "false" })
        .raw(",\"groups\":[");
    for (i, (id, title, rows)) in a.groups.iter().enumerate() {
        o.raw(if i > 0 { ",{\"id\":" } else { "{\"id\":" })
            .str(id)
            .raw(",\"title_key\":")
            .str(title)
            .raw(",\"rows\":[");
        o.raw(&rows.join(",")).raw("]}");
    }
    o.raw("],\"ion\":");
    match &a.ion {
        Some((fm, ad)) => o
            .raw("{\"formula\":")
            .str(fm)
            .raw(",\"adduct\":")
            .str(ad)
            .raw("}"),
        None => o.raw("null"),
    };
    o.raw(",\"mz\":");
    match a.mz {
        Some(m) => o.num(m),
        None => o.raw("null"),
    };
    o.raw(&row::optional(a.mzs.as_deref(), a.ms2.as_deref()));
    o.raw(",\"needs\":[").raw(
        &a.needs
            .iter()
            .map(|n| quote(n))
            .collect::<Vec<_>>()
            .join(","),
    );
    o.raw("],\"params\":{\"tol_mda\":")
        .num(q.tol.mda)
        .raw(",\"tol_ppm\":")
        .num(q.tol.ppm);
    o.raw(",\"tol_da\":")
        .num(q.tol.da)
        .raw(",\"tol_rt\":")
        .num(q.tol.rt)
        .raw("}}");
    Ok(o.0)
}

#[cfg(test)]
mod calc_tests;
#[cfg(test)]
mod cmdargs_tests;
#[cfg(test)]
mod names_tests;
#[cfg(test)]
mod scanfile_tests;
#[cfg(test)]
mod smiles_tests;
#[cfg(test)]
mod spectrum_tests;
#[cfg(test)]
mod tests;
