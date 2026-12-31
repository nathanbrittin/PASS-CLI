//! Search box, numeric part (`mz-match/1`): what a typed number is compatible with. A number x is read as a neutral loss (Δm),
//! as a shift of an adduct, or as the m/z of a known contaminant. The tables stay in the page (losses, adducts, contaminant list);
//! this module owns the tolerance, the order and the numbers shown. Only compatibilities are returned, never verdicts.

use crate::elements::mass;
use crate::error::{Error, Result};
use crate::formula_any::parse_formula_any;
use crate::json::{parse, Value};
use crate::jsonb::{int, num, opt, text, write, Obj};
use crate::sortc;

/// Unit resolution: a number is compatible within half a dalton, with no decimals shown.
const LR_TOL: f64 = 0.5;
/// Most contaminants listed (the list holds over a thousand entries).
const MAX_CONT: usize = 8;
/// Highest charge read from the request.
const MAX_Z: f64 = 10.0;
const ELECTRON: f64 = crate::elements::ELECTRON;

#[derive(Clone, Copy, PartialEq)]
enum Kind {
    Loss,
    Adduct,
    Contaminant,
}

mod antistatic;

struct Hit {
    kind: Kind,
    id: String,
    reference: f64,
    delta: f64,
    formula: Option<String>,
    antistatic: Option<antistatic::Member>,
}

fn field<'a>(v: &'a Value, k: &str) -> Result<&'a Value> {
    v.get(k)
        .ok_or_else(|| Error::new("err.search.request").with("field", k))
}

fn formula_mass(f: &str) -> Result<f64> {
    if f.is_empty() {
        return Ok(0.0);
    }
    Ok(mass(&parse_formula_any(f)?))
}

struct Req {
    x: f64,
    hr: bool,
    tol_dm: f64,
    tol_ppm: f64,
    pol: i32,
    /// Charge of the measured ion pair: `None` = the old reading (one charge, no sign handling), `Some(0)` = unknown (only the signed Δm/z is
    /// answered), `Some(n)` = the neutral mass is |Δm/z| x n.
    z: Option<u32>,
    /// Window of the contaminant lookup, given by the caller: `(unit_is_ppm, value)`; `None` keeps the old rule (HR: `tol_ppm`, LR: half a dalton).
    cont: Option<(bool, f64)>,
}

impl Req {
    /// The number as compared with an adduct shift or a contaminant: the signed value in the old reading, its size once a charge is given.
    fn dm(&self) -> f64 {
        if self.z.is_none() {
            self.x
        } else {
            self.x.abs()
        }
    }

    /// With a charge given, the loss mass and its window: |Δm/z| x z and the window of the neutral (a half dalton per charge at unit resolution).
    fn neutral(&self) -> (f64, f64) {
        let n = self.z.map_or(1.0, |z| f64::from(z.max(1)));
        match self.z {
            None => (self.x, self.tol_dm),
            Some(_) => (
                self.x.abs() * n,
                if self.hr { self.tol_dm } else { LR_TOL * n },
            ),
        }
    }

    /// Whether adduct shifts and contaminants cannot apply: a charge above one or an unknown one is not a shift of one molecule.
    fn charged_pair(&self) -> bool {
        self.z.is_some_and(|z| z != 1)
    }

    /// The contaminant window as it is reported: unit and value.
    fn cont_window(&self) -> (bool, f64) {
        self.cont.unwrap_or(if self.hr {
            (true, self.tol_ppm)
        } else {
            (false, LR_TOL)
        })
    }
}

fn losses(r: &Value, q: &Req, hits: &mut Vec<Hit>) -> Result<()> {
    for l in field(r, "losses")?.arr() {
        let (id, f) = (
            field(l, "id")?.str().unwrap_or(""),
            field(l, "f")?.str().unwrap_or(""),
        );
        let m = formula_mass(f)?;
        let (x, tol) = q.neutral();
        if q.z != Some(0) && m > 0.0 && (x - m).abs() <= tol {
            hits.push(Hit {
                antistatic: None,
                kind: Kind::Loss,
                id: id.to_string(),
                reference: m,
                delta: x - m,
                formula: q.z.map(|_| f.to_string()),
            });
        }
    }
    Ok(())
}

fn adducts(r: &Value, q: &Req, hits: &mut Vec<Hit>) -> Result<()> {
    for a in field(r, "adducts")?.arr() {
        let k = a.get("k").and_then(Value::f64).unwrap_or(1.0);
        let z = field(a, "z")?.f64().unwrap_or(1.0);
        // only the single-charge adducts of one molecule are a shift to add to a neutral mass
        if k != 1.0
            || z.abs() != 1.0
            || (q.pol != 0 && (z > 0.0) != (q.pol > 0))
            || q.charged_pair()
        {
            continue;
        }
        let get = |name: &str| a.get(name).and_then(Value::str).unwrap_or("");
        // [M]+ and [M]- add nothing: not a shift
        if get("add").is_empty() && get("sub").is_empty() {
            continue;
        }
        let shift = formula_mass(get("add"))? - formula_mass(get("sub"))? - z * ELECTRON;
        if (q.dm() - shift).abs() <= q.tol_dm {
            hits.push(Hit {
                antistatic: None,
                kind: Kind::Adduct,
                id: field(a, "id")?.str().unwrap_or("").to_string(),
                reference: shift,
                delta: q.dm() - shift,
                formula: None,
            });
        }
    }
    Ok(())
}

fn contaminants(r: &Value, q: &Req, hits: &mut Vec<Hit>, builtin: bool) -> Result<()> {
    if q.charged_pair() {
        return Ok(());
    }
    let (ppm, v) = q.cont_window();
    let tol = if ppm { q.dm().abs() * v * 1e-6 } else { v };
    if builtin && q.pol >= 0 {
        antistatic::candidates(q.dm(), tol, hits);
    }
    for c in field(r, "contam")?.arr() {
        let mz = field(c, "mz")?.f64().unwrap_or(f64::NAN);
        let p = c.get("pol").and_then(Value::f64).unwrap_or(0.0);
        if !mz.is_finite() || (q.pol != 0 && p != 0.0 && (p > 0.0) != (q.pol > 0)) {
            continue;
        }
        if (q.dm() - mz).abs() <= tol {
            hits.push(Hit {
                antistatic: None,
                kind: Kind::Contaminant,
                id: field(c, "id")?.str().unwrap_or("").to_string(),
                reference: mz,
                delta: q.dm() - mz,
                formula: None,
            });
        }
    }
    Ok(())
}

/// One hit as the answer writes it; with a charge, a loss also carries its formula, neutral mass and whether another formula fits the same window
/// (a candidate, never the answer). At low resolution only the compatibility, never decimals.
fn hit_json(h: &Hit, q: &Req, n_loss: usize) -> Value {
    let name = match h.kind {
        Kind::Loss => "loss",
        Kind::Adduct => "adduct",
        Kind::Contaminant => "contaminant",
    };
    let mut o = Obj::new()
        .put("kind", text(name))
        .put("id", text(&h.id))
        .put("error_mda", opt(q.hr.then_some(h.delta * 1e3)))
        .put(
            "error_ppm",
            opt(q.hr.then_some(h.delta / h.reference * 1e6)),
        );
    if let Some(member) = &h.antistatic {
        o = member.describe(o);
    }
    if let Some(f) = &h.formula {
        o = o
            .put("formula", text(f))
            .n("neutral_da", h.reference)
            .b("ambiguous", n_loss > 1);
    }
    o.done()
}

/// The members a charge adds to the answer: the neutral mass only where the charge is known (z = 0: unknown, so no formula is offered).
fn charge_members(out: Obj, q: &Req) -> Obj {
    let Some(z) = q.z else { return out };
    let out = out
        .put("z", opt((z > 0).then_some(f64::from(z))))
        .put("neutral_da", opt((z > 0).then_some(q.neutral().0)));
    if z == 0 {
        out.put("reason", text("charge_unknown"))
    } else {
        out
    }
}

fn render(hits: Vec<Hit>, q: &Req, related: Option<Value>) -> String {
    let rank = |k: Kind| match k {
        Kind::Loss => 0,
        Kind::Adduct => 1,
        Kind::Contaminant => 2,
    };
    let mut order: Vec<usize> = (0..hits.len()).collect();
    sortc::by(&mut order, |&i, &j| {
        let (a, b) = (&hits[i], &hits[j]);
        rank(a.kind)
            .cmp(&rank(b.kind))
            .then_with(|| a.delta.abs().total_cmp(&b.delta.abs()))
            .then_with(|| i.cmp(&j))
    });
    let mut shown = Vec::new();
    let n_loss = hits.iter().filter(|h| h.kind == Kind::Loss).count();
    let (mut seen_cont, mut more) = (0usize, 0i64);
    for i in order {
        let h = &hits[i];
        if h.kind == Kind::Contaminant {
            seen_cont += 1;
            if seen_cont > MAX_CONT {
                more += 1;
                continue;
            }
        }
        shown.push(hit_json(h, q, n_loss));
    }
    let mut out = Obj::new()
        .put("schema", text("mz-match/1"))
        .n("x", q.x)
        .b("hr", q.hr)
        .put("hits", Value::Arr(shown))
        .put("more", int(more))
        .put("tol", num(q.tol_dm))
        .put(
            "contam",
            Obj::new()
                .put("unit", text(if q.cont_window().0 { "ppm" } else { "da" }))
                .n("tol", q.cont_window().1)
                .done(),
        );
    out = charge_members(out, q);
    if let Some(r) = related {
        out = out.put("related", r);
    }
    write(&out.done())
}

/// `{x, hr, tol_mda, tol_ppm, tol_unit, tol, pol, losses:[{id,f}], adducts:[{id,k,add,sub,z}], contam:[{id,mz,pol}]}` -> `{schema, x, hr, hits, more, tol, contam:{unit, tol}}`.
/// `tol_unit` ("da" or "ppm") with `tol` (> 0) sets the window of the contaminants in either resolution; without them it is `tol_ppm` (HR) or ±0.5 Da.
/// `hr` false: tolerance ±0.5 and no deltas in the answer. `hr` true: `tol_mda` for losses and adduct shifts, `tol_ppm` for contaminants.
/// `z` (whole, 0..=10; absent keeps the old reading): the charge of the measured pair; 0 = unknown, the answer then holds Δm/z and no formula; n >= 1: the loss is |Δm/z| x n, each loss
/// carries its `formula`, `neutral_da` and `ambiguous`, errors are on the neutral mass, adducts and contaminants only at n = 1.
/// Without `losses`, `adducts` and `contam` the built-in tables of the search box are used (`with_tables`).
/// `peaks` `{mz:[..], i:[..]}` adds `related`: the peaks of that MS1 spectrum where an adduct, dimer or in-source fragment of `x` would sit (`search_related.rs`).
/// `pol` ("+", "-" or "") keeps the adducts and contaminants of that polarity; the losses have no polarity.
fn request(r: &Value) -> Result<Req> {
    let x = field(r, "x")?
        .f64()
        .filter(|v| v.is_finite())
        .ok_or_else(|| Error::new("err.search.request").with("field", "x"))?;
    let hr = r.get("hr").and_then(Value::bool).unwrap_or(false);
    let tol_mda = r.get("tol_mda").and_then(Value::f64).unwrap_or(3.0);
    let pol = match r.get("pol").and_then(Value::str) {
        Some("+") => 1,
        Some("-") => -1,
        _ => 0,
    };
    let q = Req {
        x,
        hr,
        tol_dm: if hr { tol_mda / 1000.0 } else { LR_TOL },
        tol_ppm: r.get("tol_ppm").and_then(Value::f64).unwrap_or(5.0),
        pol,
        z: match r.get("z") {
            None => None,
            Some(v) => Some(
                v.f64()
                    .filter(|n| n.fract() == 0.0 && (0.0..=MAX_Z).contains(n))
                    .ok_or_else(|| Error::new("err.search.request").with("field", "z"))?
                    as u32,
            ),
        },
        cont: match (
            r.get("tol_unit").and_then(Value::str),
            r.get("tol")
                .and_then(Value::f64)
                .filter(|v| v.is_finite() && *v > 0.0),
        ) {
            (Some("da"), Some(v)) => Some((false, v)),
            (Some("ppm"), Some(v)) => Some((true, v)),
            _ => None,
        },
    };
    Ok(q)
}

/// Supply default losses and adducts and flag whether to search the built-in antistatic family:
/// the spectrum of the page and `ion match` without `--tables` ask for a number with no table of their own.
fn with_tables(req: &str) -> Result<(String, bool)> {
    let probe = parse(req.as_bytes())?;
    if probe.get("losses").is_some() {
        return Ok((req.to_string(), false));
    }
    let cat = crate::search_box::catalog("")?;
    let mut t = String::from(r#","losses":["#);
    for (i, l) in crate::search_box::LOSSES.iter().enumerate() {
        t += &format!(
            r#"{}{{"id":"{l}","f":"{l}"}}"#,
            if i > 0 { "," } else { "" }
        );
    }
    t += r#"],"adducts":["#;
    let rows = cat.get("rows").map_or(&[][..], Value::arr);
    for (i, a) in rows.iter().enumerate() {
        let g = |k: &str| a.get(k).and_then(Value::str).unwrap_or("");
        let n = |k: &str| a.get(k).and_then(Value::f64).unwrap_or(1.0);
        t += &format!(
            r#"{}{{"id":"{}","k":{},"add":"{}","sub":"{}","z":{}}}"#,
            if i > 0 { "," } else { "" },
            g("n"),
            n("k"),
            g("add"),
            g("sub"),
            n("z")
        );
    }
    t += r#"],"contam":[]"#;
    let body = req
        .trim_end()
        .strip_suffix('}')
        .ok_or_else(|| Error::new("err.search.request").with("field", "body"))?;
    Ok((format!("{body}{t}}}"), probe.get("contam").is_none()))
}

pub fn match_number(req: &str) -> Result<String> {
    let (req, builtin) = with_tables(req)?;
    let r = parse(req.as_bytes())?;
    let q = request(&r)?;
    let mut hits = Vec::new();
    losses(&r, &q, &mut hits)?;
    adducts(&r, &q, &mut hits)?;
    contaminants(&r, &q, &mut hits, builtin)?;
    let tol_mda = r.get("tol_mda").and_then(Value::f64).unwrap_or(3.0);
    let related = related::related(&r, q.x, q.hr, tol_mda, q.pol)?;
    Ok(render(hits, &q, related))
}

#[path = "search_related.rs"]
mod related;
#[cfg(test)]
mod tests;
