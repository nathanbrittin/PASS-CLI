//! The `drift` of `estimate/1`: how far the same strong ions sit apart in RT from one file to the next, measured on the `anchors` of each file's `estimates/1`
//! (its strongest features), and the `rt_warp=piecewise` line it would justify. The file with most anchors is the reference; an anchor counts only where one
//! feature of the other file answers it without a rival. Nothing is applied: the entry is a proposal with the shifts it comes from.

use super::{instance_of, median, plan_steps, File};
use crate::flow::value_text;
use crate::json::{round, Value};
use crate::jsonb::{int, num, opt, text, Obj};

/// An anchor moved by at least this many minutes counts as drift (the value the `rt_ref` hint of `quant.targets` also uses).
const MOVED: f64 = 0.1;
/// Half window of RT, minutes, in which an anchor is looked for in another file.
const SEARCH: f64 = 1.0;
/// Fewest anchors that make a curve (as `rtwarp`), and the fewest moved anchors that make a file drift.
const MIN_ANCHORS: usize = 3;
/// A second feature of the window this fraction of the tallest makes the match ambiguous.
const RIVAL: f64 = 0.5;
/// Tolerance of m/z between the anchors of two files: Da on the unit axis, ppm on the other.
const TOL_DA: f64 = 0.5;
const TOL_PPM: f64 = 10.0;

/// A drifting file is curved when its shifts spread (max minus min) over this multiple of the larger of |median| and `moved`: the drift is not a steady offset.
const CURVE: f64 = 1.0;
/// Curved files whose rivals are at least this share of (rivals + matched anchors) disagree, so `ransac` is named instead of `loess`.
const RIVAL_SHARE: f64 = 0.25;

/// The steps whose `rt_warp` the drift proposes.
pub(super) const STEPS: [&str; 2] = ["features.union", "features.align"];

struct Anchor {
    mz: f64,
    rt: f64,
    h: f64,
}

fn anchors_of(doc: &Value) -> Vec<Anchor> {
    let one = |a: &Value| {
        let v = a.arr();
        Some(Anchor {
            mz: v.first()?.f64()?,
            rt: v.get(1)?.f64()?,
            h: v.get(2)?.f64()?,
        })
    };
    doc.get("anchors")
        .map_or(&[][..], Value::arr)
        .iter()
        .filter_map(one)
        .collect()
}

fn near(a: &Anchor, b: &Anchor, da: bool) -> bool {
    let tol = if da { TOL_DA } else { a.mz * TOL_PPM * 1e-6 };
    (a.mz - b.mz).abs() <= tol
}

/// The shifts (RT in the file minus RT in the reference) of the reference anchors that one feature of `other` answers, and how many had a rival.
fn shifts(reference: &[Anchor], other: &[Anchor], da: bool, search: f64) -> (Vec<f64>, i64) {
    let (mut out, mut rivals) = (Vec::new(), 0);
    for (i, a) in reference.iter().enumerate() {
        // an isomer of the reference anchor inside the window would make the answer arbitrary
        let crowded = reference
            .iter()
            .enumerate()
            .any(|(j, b)| j != i && near(a, b, da) && (a.rt - b.rt).abs() <= search);
        if crowded {
            continue;
        }
        let mut hits: Vec<&Anchor> = other
            .iter()
            .filter(|b| near(a, b, da) && (a.rt - b.rt).abs() <= search)
            .collect();
        crate::sortc::by(&mut hits, |x, y| y.h.total_cmp(&x.h));
        match hits.as_slice() {
            [] => {}
            [top] => out.push(top.rt - a.rt),
            [top, next, ..] if next.h >= RIVAL * top.h => rivals += 1,
            [top, ..] => out.push(top.rt - a.rt),
        }
    }
    (out, rivals)
}

fn sorted(v: &[f64]) -> Vec<f64> {
    let mut s = v.to_vec();
    crate::sortc::by(&mut s, |a, b| a.total_cmp(b));
    s
}

/// What the files that drift add up to: how many, the anchors they rest on, the largest shift of any file and the range of the shifts of the drifting ones.
struct Tally {
    drifting: i64,
    used: i64,
    worst: f64,
    lo: f64,
    hi: f64,
    /// Drifting files whose shifts are curved, the anchors they rest on and their rivals.
    curved: i64,
    c_used: i64,
    c_rivals: i64,
}

impl Default for Tally {
    fn default() -> Self {
        Tally {
            drifting: 0,
            used: 0,
            worst: 0.0,
            lo: f64::MAX,
            hi: f64::MIN,
            curved: 0,
            c_used: 0,
            c_rivals: 0,
        }
    }
}

/// The entry of one file other than the reference, from the shifts of its matched anchors; the tally learns what the file adds.
fn file_entry(o: Obj, s: &[f64], rivals: i64, moved: f64, t: &mut Tally) -> Value {
    let ord = sorted(s);
    let ok = ord.len() >= MIN_ANCHORS;
    let n_moved = ord.iter().filter(|x| x.abs() >= moved).count();
    let drifts = ok && n_moved >= MIN_ANCHORS;
    let (mn, mx) = (ord.first().copied(), ord.last().copied());
    if drifts {
        t.drifting += 1;
        t.used += ord.len() as i64;
        t.lo = t.lo.min(mn.unwrap_or(0.0));
        t.hi = t.hi.max(mx.unwrap_or(0.0));
        let spread = mx.unwrap_or(0.0) - mn.unwrap_or(0.0);
        if spread >= CURVE * median(&ord).abs().max(moved) {
            t.curved += 1;
            t.c_used += ord.len() as i64;
            t.c_rivals += rivals;
        }
    }
    t.worst = ord.iter().fold(t.worst, |w, x| w.max(x.abs()));
    let status = match (ok, drifts) {
        (false, _) => "few",
        (true, false) => "steady",
        (true, true) => "drifts",
    };
    o.put("status", text(status))
        .i("anchors", ord.len() as i64)
        .i("moved", n_moved as i64)
        .i("rivals", rivals)
        .put(
            "median",
            if ord.is_empty() {
                Value::Null
            } else {
                num(median(&ord))
            },
        )
        .put("min", opt(mn))
        .put("max", opt(mx))
        .done()
}

/// `(drift, proposals)`: `drift` is `null` when fewer than two taken files carry anchors. `cfg` is the optional `{"min", "search"}` of the request.
pub(super) fn drift(
    taken: &[&File],
    axis: &str,
    plan: Option<&Value>,
    cfg: Option<&Value>,
) -> (Value, Vec<Value>) {
    let given = |k: &str, d: f64| cfg.and_then(|c| c.get(k)).and_then(Value::f64).unwrap_or(d);
    let (moved, search) = (given("min", MOVED), given("search", SEARCH));
    let da = axis == "Da";
    let all: Vec<(&File, Vec<Anchor>)> = taken
        .iter()
        .filter_map(|f| Some((*f, anchors_of(f.doc?))))
        .filter(|(_, a)| !a.is_empty())
        .collect();
    if all.len() < 2 {
        return (Value::Null, Vec::new());
    }
    // the first of the files with most anchors
    let r = (0..all.len())
        .min_by_key(|&i| std::cmp::Reverse(all[i].1.len()))
        .unwrap_or(0);
    let mut t = Tally::default();
    let files: Vec<Value> = all
        .iter()
        .enumerate()
        .map(|(i, (f, anchors))| {
            let o = Obj::new().put("file", text(&f.name));
            if i == r {
                return o.put("status", text("reference")).done();
            }
            let (s, rivals) = shifts(&all[r].1, anchors, da, search);
            file_entry(o, &s, rivals, moved, &mut t)
        })
        .collect();
    let Tally {
        drifting,
        used,
        worst,
        lo,
        hi,
        ..
    } = t;
    let doc = Obj::new()
        .put("reference", text(&all[r].0.name))
        .i("anchors", all[r].1.len() as i64)
        .n("moved", moved)
        .n("search", search)
        .put("mz_tol", tol_doc(da))
        .i("min_anchors", MIN_ANCHORS as i64)
        .put("curve", curve_doc(t.curved))
        .i("drifting", drifting)
        .n("max_shift", worst)
        .put("files", Value::Arr(files))
        .done();
    if drifting == 0 {
        return (doc, Vec::new());
    }
    // the shared number text, not `{:.3}`: float formatting with a precision costs kilobytes of `.wasm`
    let n = |x: f64| value_text(&num(round(x, 3)));
    let evidence = format!(
        "{drifting} of {} file(s) move at least {MIN_ANCHORS} anchors by {} min or more from {} (shifts {} to {} min over {used} anchors)",
        all.len() - 1,
        n(moved),
        all[r].0.name,
        n(lo),
        n(hi)
    );
    let align = curve_method(&t, moved);
    let w = Warp {
        drifting,
        lo,
        hi,
        used,
        evidence: &evidence,
        align,
    };
    (doc, proposals(plan, &w))
}

fn tol_doc(da: bool) -> Value {
    Obj::new()
        .n("value", if da { TOL_DA } else { TOL_PPM })
        .put("unit", text(if da { "Da" } else { "ppm" }))
        .done()
}

/// The curve limits (printed so the rule can be read) and how many files met them.
fn curve_doc(files: i64) -> Value {
    Obj::new()
        .n("spread_ratio", CURVE)
        .n("rival_share", RIVAL_SHARE)
        .i("files", files)
        .done()
}

/// The `rt_warp` for `features.align` where drifting files are curved: `loess`, or `ransac` where a quarter or more of their answers had rivals, with the reason.
fn curve_method(t: &Tally, moved: f64) -> Option<(&'static str, String)> {
    let n = |x: f64| value_text(&num(round(x, 3)));
    let (curved, rivals) = (t.curved, t.c_rivals);
    let all = rivals + t.c_used;
    let share = rivals as f64 / all.max(1) as f64;
    if curved == 0 {
        return None;
    }
    Some(if share < RIVAL_SHARE {
        ("loess", format!("; {curved} file(s) drift unevenly (shifts spread at least {} times the larger of their median and {} min), so a curve fits better than one offset ({rivals} of {all} answers had rivals)", n(CURVE), n(moved)))
    } else {
        ("ransac", format!("; {curved} file(s) drift unevenly and {rivals} of {all} answers had rivals (share {} of at least {}), so anchors disagree and a robust fit is named", n(share), n(RIVAL_SHARE)))
    })
}

/// What the proposals say: the drift figures and, for `features.align`, the curve method with its reason.
struct Warp<'a> {
    drifting: i64,
    lo: f64,
    hi: f64,
    used: i64,
    evidence: &'a str,
    align: Option<(&'static str, String)>,
}

/// One `rt_warp` line per instance of `features.union` and `features.align` of the plan (the default instance names without a plan).
fn proposals(plan: Option<&Value>, w: &Warp) -> Vec<Value> {
    let Warp {
        drifting,
        lo,
        hi,
        used,
        evidence,
        ..
    } = *w;
    let steps = plan.map(plan_steps);
    let mut out = Vec::new();
    for step in STEPS {
        let instances: Vec<(String, Option<Value>)> = match &steps {
            Some(all) => all
                .iter()
                .filter(|(_, s, _)| s == step)
                .map(|(id, _, p)| (id.clone(), p.clone()))
                .collect(),
            None => vec![(instance_of(step).to_string(), None)],
        };
        let (value, extra) = match (&w.align, step) {
            (Some((m, e)), "features.align") => (*m, e.as_str()),
            _ => ("piecewise", ""),
        };
        for (id, now) in instances {
            let current = now.and_then(|p| p.get("rt_warp").cloned());
            out.push(
                Obj::new()
                    .put("set", text(&format!("{id}.rt_warp={value}")))
                    .put("instance", text(&id))
                    .put("step", text(step))
                    .put("param", text("rt_warp"))
                    .put("value", text(value))
                    .put("unit", Value::Null)
                    .put("current", current.clone().unwrap_or(Value::Null))
                    .put(
                        "current_from",
                        if current.is_some() { text("plan") } else { Value::Null },
                    )
                    .put("from", text("drift"))
                    .put(
                        "rule",
                        text("the strongest features of each file are matched to the file with most anchors (same m/z, one answer within the RT window, no rival); a file whose anchors moved drifts; the shifts are under drift.files; not applied"),
                    )
                    .i("files", drifting)
                    .n("min", lo)
                    .n("max", hi)
                    .put("points", int(used))
                    .put("evidence", text(&format!("{evidence}{extra}")))
                    .done(),
            );
        }
    }
    out
}
