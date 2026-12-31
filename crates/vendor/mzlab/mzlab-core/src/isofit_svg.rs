//! The figure of one `isofit` comparison (`"format":"svg"`): the measured points of the window (a line for a profile, a stick per centroid), the
//! theoretical sticks hollow at their own m/z on the scale of the answer, the overlay's label per stick (theoretical % · observed % · Δ), a ring
//! for each unexplained peak, and the legend (formula, adduct, score, sticks found, mass difference of M, scale). It draws only what `Fit` holds,
//! so the numbers are the ones of the table. Texts: `note.iso.fit.fig.*` of `lang/en/figure-raw.js`; primitives of `rawiso_fig_draw`.

use crate::isofit::{Fit, How};
use crate::isofit_json::{terms, Request};
use crate::rawiso_fig_draw::{block, decimals, el, fx, seg, text, tx, INK, MUTED, TRACE};

const W: f64 = 960.0;
const H: f64 = 520.0;
const L: f64 = 90.0;
const RT: f64 = 930.0;
const TOP: f64 = 96.0;
const BOT: f64 = 440.0;
const LH: f64 = 14.0;

/// A percentage as the overlay writes it: one decimal under 10, none above.
fn pc(v: f64) -> String {
    if v < 10.0 {
        fx(v, 1)
    } else {
        fx(v, 0)
    }
}

/// `v` with exactly `d` decimals (`fx` drops trailing zeros; a score reads 0.80 as on the panel).
fn fixed(v: f64, d: usize) -> String {
    let t = fx(v, d);
    let have = t.split_once('.').map_or(0, |(_, f)| f.len());
    let pad = "0".repeat(d - have.min(d));
    if have == 0 && d > 0 {
        [t, ".".into(), pad].concat()
    } else {
        [t, pad].concat()
    }
}

/// The top of the intensity axis: a whole number of counts from 100 up, three digits below it (a normalised spectrum ends at 1.1, not at 1).
fn top_text(v: f64) -> String {
    let (mut d, mut k) = (0, v);
    while k < 100.0 && d < 6 {
        k *= 10.0;
        d += 1;
    }
    fx(v, d)
}

/// A signed difference with `d` decimals and a real minus sign; one that rounds to zero has no sign.
fn sg(v: f64, d: usize) -> String {
    let t = fx(v.abs(), d);
    if t == "0" {
        return t;
    }
    [if v >= 0.0 { "+" } else { "\u{2212}" }, &t].concat()
}

/// The label of one stick, the words of the overlay on the panel.
fn label(s: &crate::isofit::Stick, rel: f64, hr: bool) -> String {
    let name = if s.off == 0 {
        "M".to_string()
    } else {
        ["M+", &s.off.to_string()].concat()
    };
    match s.obs {
        None => tx(
            "note.iso.fit.fig.notFound",
            &[("name", name), ("theo", pc(s.rel))],
        ),
        Some(o) => {
            let r = rel * o.y;
            let ppm = if hr {
                tx(
                    "note.iso.fit.fig.ppm",
                    &[("v", sg((o.mz - s.mz) / s.mz * 1e6, 1))],
                )
            } else {
                String::new()
            };
            let args = [
                ("name", name),
                ("theo", pc(s.rel)),
                ("obs", pc(r)),
                ("d", sg(r - s.rel, 1)),
                ("ppm", ppm),
            ];
            tx("note.iso.fit.fig.stick", &args)
        }
    }
}

/// The m/z window and the intensity top of the plot, and where a point of them falls.
struct Frame {
    mz0: f64,
    mz1: f64,
    ytop: f64,
}

impl Frame {
    fn x(&self, m: f64) -> f64 {
        L + (m - self.mz0) / (self.mz1 - self.mz0) * (RT - L)
    }
    fn y(&self, v: f64) -> f64 {
        BOT - (v.max(0.0) / self.ytop).min(1.0) * (BOT - TOP)
    }
}

/// The SVG element, the title and the legend lines.
fn head(o: &mut String, r: &Request, f: &Fit) {
    let (ws, hs) = (fx(W, 0), fx(H, 0));
    *o += &[
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"",
        &ws,
        "\" height=\"",
        &hs,
        "\" viewBox=\"0 0 ",
        &ws,
        " ",
        &hs,
        "\" font-family=\"Helvetica, Arial, sans-serif\">\n",
    ]
    .concat();
    o.push_str(&crate::cite::svg_metadata());
    block(o, [0.0, 0.0, W, H], "#ffffff", &[]);
    let ion = [r.formula.as_str(), " ", r.adduct.as_str()].concat();
    *o += &text(
        L,
        28.0,
        16,
        INK,
        "start",
        true,
        &tx("note.iso.fit.fig.title", &[("ion", ion)]),
    );
    let (found, _, _) = terms(f);
    let how = match f.how {
        How::Fit => tx("note.iso.fit.fig.scale.fit", &[]),
        How::Mono => tx("note.iso.fit.fig.scale.mono", &[]),
        How::WindowTop => tx("note.iso.fit.fig.scale.top", &[]),
    };
    let shift = match f
        .sticks
        .first()
        .and_then(|s| s.obs.map(|o| (o.mz - s.mz, s.mz)))
    {
        Some((d, m)) if r.params.hr => tx(
            "note.iso.fit.fig.shift",
            &[("v", [sg(d / m * 1e6, 1), " ppm".into()].concat())],
        ),
        Some((d, _)) => tx(
            "note.iso.fit.fig.shift",
            &[("v", [sg(d, 4), " Da".into()].concat())],
        ),
        None => tx("note.iso.fit.fig.noMono", &[]),
    };
    let legend = tx(
        "note.iso.fit.fig.legend",
        &[
            ("score", fixed(f.score, 2)),
            ("found", found.to_string()),
            ("sticks", f.sticks.len().to_string()),
            ("shift", shift),
            ("scale", how),
        ],
    );
    *o += &text(L, 50.0, 12, INK, "start", false, &legend);
    if !r.label.is_empty() {
        *o += &text(
            L,
            68.0,
            12,
            MUTED,
            "start",
            false,
            &tx("note.iso.fit.fig.spectrum", &[("label", r.label.clone())]),
        );
    }
}

/// Axes, ticks at a round step of the window.
fn axes(o: &mut String, fr: &Frame) {
    let (mz0, mz1, ytop) = (fr.mz0, fr.mz1, fr.ytop);
    // axes, ticks at a round step of the window
    seg(o, [L, BOT, RT, BOT], INK, &[]);
    seg(o, [L, TOP, L, BOT], INK, &[]);
    let span = mz1 - mz0;
    let step = [
        0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0,
    ]
    .into_iter()
    .find(|s| span / s <= 8.0)
    .unwrap_or(100.0);
    let dec = decimals(step * 10.0);
    let mut t = (mz0 / step).ceil() * step;
    while t <= mz1 + 1e-9 {
        let x = fr.x(t);
        seg(o, [x, BOT, x, BOT + 5.0], INK, &[]);
        *o += &text(x, BOT + 18.0, 11, INK, "middle", false, &fx(t, dec));
        t += step;
    }
    *o += &text(
        (L + RT) / 2.0,
        BOT + 40.0,
        12,
        INK,
        "middle",
        false,
        &tx("note.iso.fit.fig.axis.mz", &[]),
    );
    *o += &text(L - 8.0, TOP + 4.0, 11, INK, "end", false, &top_text(ytop));
    *o += &text(L - 8.0, BOT + 4.0, 11, INK, "end", false, "0");
    *o += &text(
        L - 40.0,
        TOP - 12.0,
        11,
        MUTED,
        "start",
        false,
        &tx("note.iso.fit.fig.axis.y", &[]),
    );
}

/// The measured points of the window and the rings of the unexplained peaks; the points drawn.
fn measured(o: &mut String, r: &Request, f: &Fit, fr: &Frame) -> Vec<(f64, f64)> {
    let (mz0, mz1) = (fr.mz0, fr.mz1);
    // the measured points of the window
    let pts: Vec<(f64, f64)> =
        r.mz.iter()
            .zip(&r.y)
            .filter(|(m, _)| **m >= mz0 && **m <= mz1)
            .map(|(m, y)| (*m, *y))
            .collect();
    if f.profile {
        let line: Vec<String> = pts
            .iter()
            .map(|(m, y)| [fx(fr.x(*m), 1), fx(fr.y(*y), 1)].join(","))
            .collect();
        if !line.is_empty() {
            el(
                o,
                "polyline",
                &[
                    ("points", &line.join(" ")),
                    ("fill", "none"),
                    ("stroke", MUTED),
                    ("stroke-width", "1.2"),
                ],
            );
        }
    } else {
        for (m, y) in &pts {
            seg(
                o,
                [fr.x(*m), BOT, fr.x(*m), fr.y(*y)],
                MUTED,
                &[("stroke-width", "2")],
            );
        }
    }
    for u in &f.unexplained {
        let (cx, cy) = (fx(fr.x(u.mz), 1), fx(BOT, 1));
        el(
            o,
            "circle",
            &[
                ("cx", &cx),
                ("cy", &cy),
                ("r", "4"),
                ("fill", "#ffffff"),
                ("stroke", MUTED),
                ("stroke-width", "1.5"),
            ],
        );
    }
    pts
}

/// The theoretical sticks, hollow, and their labels.
fn sticks(o: &mut String, r: &Request, f: &Fit, fr: &Frame, pts: &[(f64, f64)]) {
    let rel = if f.factor > 0.0 { 1.0 / f.factor } else { 0.0 };
    // the theoretical sticks, hollow, and their labels; a label that would touch the one beside it goes one line up
    // every bar and measured stick is a box a label must not cover
    let mut placed: Vec<[f64; 4]> = f
        .sticks
        .iter()
        .map(|s| {
            let y = fr.y(s.rel * f.factor);
            [fr.x(s.mz) - 5.0, y, 10.0, BOT - y]
        })
        .collect();
    if !f.profile {
        placed.extend(
            pts.iter()
                .map(|(m, y)| [fr.x(*m) - 2.0, fr.y(*y), 4.0, BOT - fr.y(*y)]),
        );
    }
    for s in &f.sticks {
        let (x, y) = (fr.x(s.mz), fr.y(s.rel * f.factor));
        block(
            o,
            [x - 4.0, y, 8.0, BOT - y],
            "none",
            &[("stroke", TRACE[0]), ("stroke-width", "1.5")],
        );
        if s.rel < 1.0 {
            continue;
        }
        let t = label(s, rel, r.params.hr);
        let w = t.chars().count() as f64 * 6.2;
        let top = s.obs.map_or(y, |ob| y.min(fr.y(ob.y)));
        let free = |b: &[f64; 4]| {
            !placed.iter().any(|p| {
                b[0] < p[0] + p[2] && p[0] < b[0] + b[2] && b[1] < p[1] + p[3] && p[1] < b[1] + b[3]
            })
        };
        // beside the top of the bar, right then left, one line higher at a time until it touches nothing
        let (mut b, mut up) = ([x + 6.0, top - LH - 2.0, w, LH], 0);
        'up: for k in 0..40 {
            for bx in [x + 6.0, x - 6.0 - w] {
                let c = [bx, top - LH - 2.0 - k as f64 * LH, w, LH];
                if c[0] >= L && c[0] + w <= RT && c[1] >= TOP - 20.0 && free(&c) {
                    (b, up) = (c, k);
                    break 'up;
                }
            }
        }
        placed.push(b);
        // a label moved up ends beside the top of another bar: a thin line ties it to its own
        if up > 0 {
            let foot = b[1] + 3.0;
            seg(
                o,
                [x, top - 2.0, x, foot],
                TRACE[0],
                &[("stroke-width", "0.7")],
            );
            placed.push([x - 1.0, foot, 2.0, top - 2.0 - foot]);
        }
        *o += &text(b[0], b[1] + LH - 3.0, 11, TRACE[0], "start", false, &t);
    }
}

/// The key of the two marks and the citation.
fn key(o: &mut String) {
    // key of the two marks
    let ky = H - 22.0;
    block(
        o,
        [L, ky - 10.0, 8.0, 12.0],
        "none",
        &[("stroke", TRACE[0]), ("stroke-width", "1.5")],
    );
    *o += &text(
        L + 14.0,
        ky,
        11,
        INK,
        "start",
        false,
        &tx("note.iso.fit.fig.key.theo", &[]),
    );
    seg(
        o,
        [L + 260.0, ky + 2.0, L + 260.0, ky - 10.0],
        MUTED,
        &[("stroke-width", "2")],
    );
    *o += &text(
        L + 270.0,
        ky,
        11,
        INK,
        "start",
        false,
        &tx("note.iso.fit.fig.key.obs", &[]),
    );
    *o += &text(RT, H - 6.0, 9, MUTED, "end", false, &crate::cite::text());
}

/// The SVG text of the comparison.
pub fn svg(r: &Request, f: &Fit) -> String {
    let (mz0, mz1, ytop) = f.window;
    let fr = Frame {
        mz0,
        mz1,
        ytop: if ytop > 0.0 { ytop * 1.1 } else { 1.0 },
    };
    let mut o = String::new();
    head(&mut o, r, f);
    axes(&mut o, &fr);
    let pts = measured(&mut o, r, f, &fr);
    sticks(&mut o, r, f, &fr, &pts);
    key(&mut o);
    o + "</svg>\n"
}
