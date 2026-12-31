//! One reader for every typed text (`read/1`). A text and a context (`hr`, `pol`, `want`, `ans`) give EVERY valid reading, ranked, never one silent choice:
//! a number, an m/z (with a tolerance or a signed shift), a retention time, a range, an arithmetic expression, a formula (with an adduct of the catalogue,
//! a charge sign or a shift), a SMILES, an InChI. `CCO` is a SMILES and a formula; `co` is C + O and Co. Names and commands join as kinds `name` and `command`
//! (their readers are other modules; `want` already accepts the words).
//!
//! With `rows` in the request the same text is a filter instead: `rowfilter.rs`, answer `rowfilter/1`.
//!
//! Ranking: higher `score` first, then the fixed order of `KINDS`. Scores: 100 the text says what it is (`m/z 305.1`, `4.2 min`, `InChI=`, a formula with its
//! adduct is 90); 85-90 a shape that only one reading has (`305.12 5 ppm`, `250.8-251.5`, `288.2+16`); 80 an expression or SMILES with structure; 70 a bare
//! number or a formula as typed; 60 and below the weaker second readings (a number as m/z, an expression that is also a shift, a formula from lower-case letters).

mod expr;
mod formula;
mod numeric;
mod rowfilter;
mod structure;
#[cfg(test)]
mod tests;

pub(crate) use formula::adduct_in;

use crate::error::{Error, Result};
use crate::json::{parse, Value};
use crate::jsonb::{int, text, write, Obj};

/// The kinds of reading, in the order that breaks a tie of scores.
const KINDS: [&str; 10] = [
    "mz", "rt", "range", "expr", "number", "formula", "smiles", "inchi", "name", "command",
];

/// The context of a field: what it accepts and how the instrument runs.
pub(crate) struct Ctx {
    pub hr: bool,
    /// +1, -1 or 0 (unknown): the adduct a formula would get by default.
    pub pol: i32,
    /// The kinds the field accepts; empty = all.
    pub want: Vec<String>,
    /// The value `Ans` stands for in an expression.
    pub ans: f64,
}

pub(crate) struct Reading {
    pub kind: &'static str,
    pub score: u32,
    pub body: Obj,
}

/// A reading that was tried and failed, with the span of the typed text at fault (character offsets).
pub(crate) struct Fail {
    key: &'static str,
    params: Vec<(&'static str, String)>,
    from: usize,
    to: usize,
}

impl Fail {
    pub fn span(key: &'static str, from: usize, to: usize) -> Fail {
        Fail {
            key,
            params: Vec::new(),
            from,
            to,
        }
    }
    pub fn with(mut self, name: &'static str, v: impl ToString) -> Fail {
        self.params.push((name, v.to_string()));
        self
    }
    /// An engine error as a failure: its parameters stay; the span is the element it names in the text, else the whole text.
    pub fn from_error(e: &Error, typed: &str) -> Fail {
        let n = typed.chars().count();
        let found = e
            .params
            .iter()
            .find(|(k, _)| *k == "element")
            .and_then(|(_, el)| {
                let (lo, el) = (typed.to_lowercase(), el.to_lowercase());
                lo.find(&el).map(|b| {
                    let from = lo[..b].chars().count();
                    (from, from + el.chars().count())
                })
            });
        let (from, to) = found.unwrap_or((0, n));
        Fail {
            key: e.key,
            params: e.params.clone(),
            from,
            to,
        }
    }
    fn value(&self) -> Value {
        let mut p = Obj::new();
        for (k, v) in &self.params {
            p.set(k, text(v));
        }
        let p = p.i("from", self.from as i64).i("to", self.to as i64).done();
        Obj::new()
            .put("key", text(self.key))
            .put("params", p)
            .done()
    }
}

fn kind_rank(k: &str) -> usize {
    KINDS.iter().position(|x| *x == k).unwrap_or(KINDS.len())
}

/// All the readings of `typed`, ranked, and the kinds the field did not ask for. `Err` carries the failure that explains an empty answer.
fn readings(typed: &str, ctx: &Ctx) -> (Vec<Reading>, Vec<&'static str>, Option<Fail>) {
    let (mut all, mut fails) = (Vec::new(), Vec::new());
    if typed.trim().is_empty() {
        return (all, Vec::new(), Some(Fail::span("err.read.empty", 0, 0)));
    }
    numeric::read(typed, &mut all, &mut fails);
    let before = all.len();
    if expr::looks_like(typed) && (expr::is_compound(typed) || before == 0) {
        match expr::eval(typed, ctx.ans) {
            Ok((v, used)) => {
                // the same text is also a range, a shift or a tolerance: the expression stays, below them
                let score = if before > 0 { 60 } else { 80 };
                all.push(Reading {
                    kind: "expr",
                    score,
                    body: Obj::new()
                        .n("value", crate::json::round(v, 9))
                        .b("ans", used),
                });
            }
            Err(f) if before == 0 => fails.push(f),
            Err(_) => {}
        }
    } else if before == 0 && expr::only_signs(typed) {
        // `(`, `+` or `)` alone: still an expression (the calculator keeps its keypad); the failure says what is missing
        if let Err(f) = expr::eval(typed, ctx.ans) {
            fails.push(f);
        }
    }
    formula::read(typed, ctx, &mut all, &mut fails);
    structure::read(typed, &mut all, &mut fails);
    crate::sortc::slice_by(&mut all, |a, b| {
        b.score
            .cmp(&a.score)
            .then(kind_rank(a.kind).cmp(&kind_rank(b.kind)))
    });
    let mut dropped = Vec::new();
    if !ctx.want.is_empty() {
        all.retain(|r| {
            let keep = ctx.want.iter().any(|w| w == r.kind);
            if !keep && !dropped.contains(&r.kind) {
                dropped.push(r.kind);
            }
            keep
        });
    }
    let why = if all.is_empty() && !dropped.is_empty() {
        Some(
            Fail::span("err.read.notWanted", 0, typed.chars().count())
                .with("kinds", dropped.join(", "))
                .with("want", ctx.want.join(", ")),
        )
    } else if all.is_empty() {
        Some(fails.into_iter().next().unwrap_or_else(|| {
            Fail::span("err.read.unreadable", 0, typed.chars().count()).with("text", typed.trim())
        }))
    } else {
        None
    };
    (all, dropped, why)
}

/// The `read/1` answer for a text and its context, and the number of readings in it.
pub(crate) fn read(typed: &str, ctx: &Ctx) -> (String, usize) {
    let (all, dropped, why) = readings(typed, ctx);
    let count = all.len();
    let list = Value::Arr(
        all.into_iter()
            .map(|r| {
                Obj::new()
                    .put("kind", text(r.kind))
                    .put("score", int(i64::from(r.score)))
                    .extend(r.body)
                    .done()
            })
            .collect(),
    );
    let mut o = Obj::new()
        .put("schema", text("read/1"))
        .put("text", text(typed))
        .put(
            "context",
            Obj::new()
                .b("hr", ctx.hr)
                .i("pol", i64::from(ctx.pol))
                .n("ans", ctx.ans)
                .done(),
        )
        .put("readings", list)
        .put(
            "not_wanted",
            Value::Arr(dropped.into_iter().map(text).collect()),
        );
    if let Some(f) = why {
        o.set("error", f.value());
    }
    (write(&o.done()), count)
}

/// The request of the route: `{"text", "hr"?, "pol"?, "want"?, "ans"?}` (`pol` is 1, -1 or 0; `want` a list of kinds; `ans` a number).
pub(crate) fn context(r: &Value) -> Ctx {
    Ctx {
        hr: r.get("hr").and_then(Value::bool).unwrap_or(false),
        pol: r
            .get("pol")
            .and_then(Value::f64)
            .map_or(0, |p| p.signum() as i32),
        want: r
            .get("want")
            .map(|w| {
                w.arr()
                    .iter()
                    .filter_map(|k| k.str().map(str::to_string))
                    .collect()
            })
            .unwrap_or_default(),
        ans: r
            .get("ans")
            .and_then(Value::f64)
            .filter(|v| v.is_finite())
            .unwrap_or(0.0),
    }
}

/// `/api/read`: the JSON request in, the `read/1` answer out. A text with no valid reading is still an answer (empty `readings`, an `error` with its span).
pub fn route(req: &str) -> Result<String> {
    route_counted(req).map(|x| x.0)
}

/// `route` and the number of readings (0 = nothing valid: the CLI exits 2), or of rows kept by a filter.
pub fn route_counted(req: &str) -> Result<(String, usize)> {
    let r = parse(req.as_bytes())?;
    let typed = r
        .get("text")
        .and_then(Value::str)
        .ok_or_else(|| Error::new("err.search.request").with("field", "text"))?;
    if r.get("rows").is_some() {
        return rowfilter::filter(typed, &r);
    }
    Ok(read(typed, &context(&r)))
}
