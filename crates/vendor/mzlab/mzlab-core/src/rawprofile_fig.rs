//! The figure of `raw profile` (`figure=1` of the route, `--figure PATH` of the CLI): one panel per series of a `raw-profile/1` document, the value
//! of each file against its time (or injection order) with its sigma bar, the upper limit of a `nothing` as an open mark, and the `shape` with its
//! `shape_rule` as the panel title. It reads only the document's `quantity`, `rows` and `series`, so it draws the numbers of the answer and adds none;
//! texts are `note.rawprofile.fig.*` keys of `lang/en/figure-raw.js`, so the site, the app and the CLI write the same bytes.

use crate::error::{Error, Result};
use crate::json::{parse, Value};
use crate::rawiso_fig_draw::{
    block, decimals, el, esc, fx, seg, text, tx, GRID, INK, MAYBE, MUTED, TRACE,
};
use crate::rawprofile::levels;

const W: &str = "960";
const LEFT: f64 = 110.0;
const RIGHT: f64 = 930.0;
const PLOT_H: f64 = 140.0;
/// Characters of one line of a wrapped shape rule at 11 px.
const RULE_CHARS: usize = 130;

/// The parts of a shape rule (split at "; ") joined into lines of at most `RULE_CHARS`.
fn wrap(rule: &str) -> Vec<String> {
    let mut lines: Vec<String> = Vec::new();
    for part in rule.split("; ") {
        match lines.last_mut() {
            Some(l) if l.chars().count() + 2 + part.chars().count() <= RULE_CHARS => {
                *l += "; ";
                *l += part;
            }
            _ => lines.push(part.to_string()),
        }
    }
    lines
}

fn num(v: &Value, k: &str) -> Option<f64> {
    v.get(k).and_then(Value::f64)
}

fn word<'a>(v: &'a Value, k: &str) -> &'a str {
    v.get(k).and_then(Value::str).unwrap_or("")
}

/// One mark of a row: what it is and where it sits on the value axis.
enum Mark {
    /// A `peak` (filled, series colour) or a `trace` (filled, grey) with its sigma.
    Value(f64, Option<f64>, bool),
    /// The upper limit of a `nothing` (open circle).
    Limit(f64),
    /// No value and no limit (a cross on the baseline).
    None,
}

fn mark_of(r: &Value) -> Mark {
    let verdict = word(r, "verdict");
    match (num(r, "value"), num(r, "ul")) {
        (Some(v), _) if verdict == "peak" || verdict == "trace" => {
            Mark::Value(v, num(r, "sigma"), verdict == "peak")
        }
        (_, Some(ul)) => Mark::Limit(ul),
        _ => Mark::None,
    }
}

/// The x axis: a tick and its number at each point when there are at most 12, else five ticks over the span; then its title.
fn x_axis(
    o: &mut String,
    xs: &[f64],
    span: (f64, f64),
    x_of: &dyn Fn(f64) -> f64,
    y: f64,
    title: &str,
) {
    seg(o, [LEFT, y, RIGHT, y], MUTED, &[]);
    let ticks: Vec<f64> = if xs.len() <= 12 {
        xs.to_vec()
    } else {
        (0..=4)
            .map(|i| span.0 + (span.1 - span.0) * f64::from(i) / 4.0)
            .collect()
    };
    // the number of a point is its own time (`fx` drops the zeros at the end); a rounded one would name another time
    let d = if xs.len() <= 12 {
        3
    } else {
        decimals((span.1 - span.0).max(1e-9) / 4.0).min(3)
    };
    let mut last = f64::NEG_INFINITY;
    for t in ticks {
        let x = x_of(t);
        seg(o, [x, y, x, y + 5.0], MUTED, &[]);
        // numbers closer than 28 px would overlap: the tick stays, the number is left out
        if x - last >= 28.0 {
            *o += &text(x, y + 17.0, 10, INK, "middle", false, &fx(t, d));
            last = x;
        }
    }
    *o += &text(
        (LEFT + RIGHT) / 2.0,
        y + 32.0,
        11,
        MUTED,
        "middle",
        false,
        title,
    );
}

/// The value axis: 0, half and the top, with their numbers.
fn y_axis(o: &mut String, top: f64, (y0, y1): (f64, f64)) {
    seg(o, [LEFT, y0, LEFT, y1], MUTED, &[]);
    let d = decimals(top / 4.0).min(4);
    for i in 0..=2 {
        let v = top * f64::from(i) / 2.0;
        let y = y1 - (y1 - y0) * f64::from(i) / 2.0;
        seg(o, [LEFT - 5.0, y, LEFT, y], MUTED, &[]);
        if i > 0 {
            seg(o, [LEFT, y, RIGHT, y], GRID, &[("stroke-dasharray", "2 3")]);
        }
        *o += &text(LEFT - 8.0, y + 4.0, 10, INK, "end", false, &fx(v, d));
    }
}

fn circle(o: &mut String, (x, y): (f64, f64), fill: &str, stroke: &str) {
    let (cx, cy) = (fx(x, 1), fx(y, 1));
    el(
        o,
        "circle",
        &[
            ("cx", &cx),
            ("cy", &cy),
            ("r", "4.5"),
            ("fill", fill),
            ("stroke", stroke),
            ("stroke-width", "1.5"),
        ],
    );
}

/// The title of a series (`series`, role, shape) and its wrapped rule; returns the number of rule lines.
fn heading(o: &mut String, top: f64, s: &Value) -> usize {
    let (name, role) = (word(s, "series"), word(s, "role"));
    let shape = word(s, "shape");
    let head = if name.is_empty() {
        tx(
            "note.rawprofile.fig.role",
            &[("role", role.to_string()), ("shape", shape.to_string())],
        )
    } else {
        tx(
            "note.rawprofile.fig.series",
            &[
                ("series", name.to_string()),
                ("role", role.to_string()),
                ("shape", shape.to_string()),
            ],
        )
    };
    *o += &text(LEFT - 90.0, top + 14.0, 13, INK, "start", true, &head);
    let rule = wrap(word(s, "shape_rule"));
    for (i, l) in rule.iter().enumerate() {
        *o += &text(
            LEFT - 90.0,
            top + 30.0 + 14.0 * i as f64,
            11,
            MUTED,
            "start",
            false,
            l,
        );
    }
    rule.len()
}

/// The x span of the points with its padding: (lo, hi, pad).
fn x_span(xs: &[f64]) -> (f64, f64, f64) {
    let lo = xs.iter().copied().fold(f64::INFINITY, f64::min);
    let hi = xs.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let (lo, hi) = if lo.is_finite() && hi > lo {
        (lo, hi)
    } else if lo.is_finite() {
        (lo - 1.0, lo + 1.0)
    } else {
        (0.0, 1.0)
    };
    let pad = (hi - lo) * 0.04;
    (lo, hi, pad)
}

/// The dashed line of the values the class was decided on (one per time: `line`) and one mark per row.
fn draw_marks(
    o: &mut String,
    xs: &[f64],
    marks: &[Mark],
    line: &[(f64, f64)],
    x_of: &dyn Fn(f64) -> f64,
    y_of: &dyn Fn(f64) -> f64,
    y1: f64,
) {
    let line: Vec<String> = line
        .iter()
        .map(|(x, v)| [fx(x_of(*x), 1), fx(y_of(*v), 1)].join(","))
        .collect();
    if line.len() > 1 {
        let points = line.join(" ");
        el(
            o,
            "polyline",
            &[
                ("points", &points),
                ("fill", "none"),
                ("stroke", TRACE[0]),
                ("stroke-width", "1.2"),
                ("stroke-dasharray", "4 3"),
            ],
        );
    }
    for (x, k) in xs.iter().zip(marks) {
        let px = x_of(*x);
        match k {
            Mark::Value(v, sg, peak) => {
                let colour = if *peak { TRACE[0] } else { MAYBE };
                if let Some(sg) = sg.filter(|s| *s > 0.0) {
                    seg(
                        o,
                        [px, y_of(v - sg), px, y_of(v + sg)],
                        colour,
                        &[("stroke-width", "2")],
                    );
                }
                circle(o, (px, y_of(*v)), colour, "#ffffff");
            }
            Mark::Limit(u) => {
                circle(o, (px, y_of(*u)), "#ffffff", TRACE[1]);
                seg(
                    o,
                    [px, y_of(*u) + 4.5, px, y_of(*u) + 12.0],
                    TRACE[1],
                    &[("stroke-width", "1.5")],
                );
            }
            Mark::None => {
                let y = y1 - 4.0;
                seg(
                    o,
                    [px - 4.0, y - 4.0, px + 4.0, y + 4.0],
                    MUTED,
                    &[("stroke-width", "1.5")],
                );
                seg(
                    o,
                    [px - 4.0, y + 4.0, px + 4.0, y - 4.0],
                    MUTED,
                    &[("stroke-width", "1.5")],
                );
            }
        }
    }
}

/// The points the class was decided on: a peak's value, 0 for any other file, the mean of the files of one time.
fn used(xs: &[f64], marks: &[Mark], timed: bool) -> Vec<(f64, f64)> {
    let y: Vec<f64> = marks
        .iter()
        .map(|k| match k {
            Mark::Value(v, _, true) => *v,
            _ => 0.0,
        })
        .collect();
    let l = levels(xs, &y, &vec![true; y.len()], timed);
    let mut out: Vec<(f64, f64)> = Vec::new();
    for (x, k) in xs.iter().zip(&l.of) {
        if *k == out.len() {
            out.push((*x, l.means[*k]));
        }
    }
    out
}

/// One series: its title (`series`, role, shape), the wrapped rule, the plot of its rows; returns the height it took.
fn panel(o: &mut String, top: f64, s: &Value, rows: &[&Value], quantity: &str) -> f64 {
    let n = heading(o, top, s) as f64;
    let (y0, y1) = (top + 36.0 + 14.0 * n, top + 36.0 + 14.0 * n + PLOT_H);
    let xs: Vec<f64> = s.get("x_values").map_or(Vec::new(), |v| {
        v.arr().iter().filter_map(Value::f64).collect()
    });
    let marks: Vec<Mark> = rows.iter().map(|r| mark_of(r)).collect();
    let high = marks.iter().fold(0.0_f64, |m, k| match k {
        Mark::Value(v, sg, _) => m.max(v + sg.unwrap_or(0.0)),
        Mark::Limit(u) => m.max(*u),
        Mark::None => m,
    });
    let top_v = if high > 0.0 { high * 1.08 } else { 1.0 };
    let (lo, hi, pad) = x_span(&xs);
    let x_of =
        |t: f64| LEFT + 10.0 + (t - lo + pad) / (hi - lo + 2.0 * pad) * (RIGHT - LEFT - 20.0);
    let y_of = |v: f64| y1 - v.max(0.0) / top_v * (y1 - y0);
    block(
        o,
        [LEFT, y0, RIGHT - LEFT, y1 - y0],
        "none",
        &[("stroke", GRID)],
    );
    y_axis(o, top_v, (y0, y1));
    let timed = word(s, "x") == "time_min";
    draw_marks(o, &xs, &marks, &used(&xs, &marks, timed), &x_of, &y_of, y1);
    let axis = if timed {
        tx("note.rawprofile.fig.axis.time", &[])
    } else {
        tx("note.rawprofile.fig.axis.order", &[])
    };
    x_axis(o, &xs, (lo - pad, hi + pad), &x_of, y1, &axis);
    *o += &text(
        LEFT + 6.0,
        y0 + 14.0,
        10,
        MUTED,
        "start",
        false,
        &tx(
            "note.rawprofile.fig.quantity",
            &[("q", quantity.to_string())],
        ),
    );
    y1 - top + 52.0
}

/// The SVG of a `raw-profile/1` text (the CLI's document or the route's): the one drawing of the CLI (`--figure`), the app (`figure=1`) and the
/// site (`raw_profile_figure` of the lazy `.wasm` `raw`). A text that is not JSON is `err.raw.profile.param`.
pub fn figure_text(doc: &str) -> Result<String> {
    let v = parse(doc.as_bytes()).map_err(|_| {
        Error::new("err.raw.profile.param")
            .with("name", "doc")
            .with("value", "not JSON")
    })?;
    Ok(svg(&v))
}

/// The figure of a `raw-profile/1` document (the CLI's or the route's): one panel per entry of `series`, each with the rows of its series.
pub fn svg(doc: &Value) -> String {
    let quantity = word(doc, "quantity");
    let rows = doc.get("rows").map_or(&[][..], Value::arr);
    let series = doc.get("series").map_or(&[][..], Value::arr);
    let mut body = String::new();
    let mut y = 64.0;
    for s in series {
        let mine: Vec<&Value> = rows
            .iter()
            .filter(|r| {
                word(r, "series") == word(s, "series") && word(r, "role") == word(s, "role")
            })
            .collect();
        y += panel(&mut body, y, s, &mine, quantity);
    }
    if series.is_empty() {
        body += &text(
            LEFT - 90.0,
            y + 16.0,
            12,
            MUTED,
            "start",
            false,
            &tx("note.rawprofile.fig.empty", &[]),
        );
        y += 30.0;
    }
    let h = y + 24.0;
    let hs = fx(h, 0);
    let title = tx("note.rawprofile.fig.title", &[("q", quantity.to_string())]);
    let mut o = [
        "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 ",
        W,
        " ",
        &hs,
        "\" width=\"",
        W,
        "\" height=\"",
        &hs,
        "\" font-family=\"sans-serif\">\n",
    ]
    .concat();
    o += &crate::cite::svg_metadata();
    el(
        &mut o,
        "rect",
        &[("width", W), ("height", &hs), ("fill", "#ffffff")],
    );
    o += &["<title>", &esc(&title), "</title>\n"].concat();
    o += &text(LEFT - 90.0, 26.0, 16, INK, "start", true, &title);
    o += &text(
        LEFT - 90.0,
        46.0,
        11,
        MUTED,
        "start",
        false,
        &tx("note.rawprofile.fig.legend", &[]),
    );
    o += &body;
    o + "</svg>\n"
}

#[cfg(test)]
#[path = "rawprofile_fig_tests.rs"]
mod tests;
