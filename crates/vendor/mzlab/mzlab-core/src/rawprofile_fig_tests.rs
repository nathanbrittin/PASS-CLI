//! Tests of the figure of `raw profile`: one synthetic series per shape class gives one panel each, titled with its class and its `shape_rule`,
//! with a mark per file (open marks for the upper limits of `nothing`), the same bytes every time, and every text key it uses has a text.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use crate::json::parse;
use crate::rawiso_fig_draw::{esc, tx};
use crate::rawprofile::{route_json, route_text};
use crate::rawprofile_fig::figure_text;
use crate::samples::Sample;

/// One series per class, five points each at 0, 1, 2, 3 and 4 h: the area of a `peak`, 0 for a `nothing`.
const CLASSES: [(&str, [f64; 5]); 7] = [
    ("absent", [0.0, 0.0, 0.0, 0.0, 0.0]),
    ("sporadic", [0.0, 5.0, 0.0, 0.0, 7.0]),
    ("flat", [100.0, 120.0, 110.0, 130.0, 105.0]),
    ("rise", [0.0, 10.0, 40.0, 80.0, 100.0]),
    ("decay", [1000.0, 200.0, 40.0, 8.0, 2.0]),
    ("rise_fall", [0.0, 50.0, 100.0, 60.0, 10.0]),
    ("irregular", [100.0, 10.0, 90.0, 5.0, 100.0]),
];

fn answer(area: f64) -> String {
    let verdict = if area > 0.0 { "peak" } else { "nothing" };
    let ul = if area > 0.0 { "null" } else { "36.4" };
    format!(
        r#"{{"ms_level":1,"scan_time_s":0.6,"ion_quantum":{{"cps":200}},"rows":[{{"mz":250,"verdict":"{verdict}","area":{area},"height":{h},"counts_sigma":0.01,"ul_alpha":0.05,"ul_area":{ul}}}]}}"#,
        h = area / 10.0
    )
}

/// The `[{file, answer}]` items and the `samples/1` text of the seven series.
fn campaign() -> (String, String) {
    let (mut parts, mut cs) = (Vec::new(), Vec::new());
    for (k, (class, ys)) in CLASSES.iter().enumerate() {
        for (t, y) in ys.iter().enumerate() {
            let f = format!("{class}_{t}.mzML");
            parts.push(format!(r#"{{"file":"{f}","answer":{}}}"#, answer(*y)));
            let mut c = Sample::new(&f, "", (k * 5 + t) as u32 + 1);
            c.series = (*class).to_string();
            c.set_time(Some(t as f64), "h");
            cs.push(c);
        }
    }
    (
        format!("[{}]", parts.join(",")),
        crate::samples::to_json(&cs),
    )
}

#[test]
fn each_shape_class_has_its_panel_with_its_rule() {
    let (a, s) = campaign();
    let doc = route_json(&a, &s, "").unwrap();
    let svg = route_text(&a, &s, "figure=1").unwrap();
    assert!(svg.starts_with("<svg xmlns=") && svg.ends_with("</svg>\n"));
    assert!(
        svg.contains(&crate::cite::svg_metadata()),
        "citation metadata"
    );
    let v = parse(doc.as_bytes()).unwrap();
    let series = v.get("series").unwrap().arr();
    let mut at = 0;
    for (i, (class, _)) in CLASSES.iter().enumerate() {
        assert_eq!(series[i].get("shape").unwrap().str(), Some(*class));
        let head = format!("Series {class} (sample): {class}</text>");
        // the panels come in the order of `series`
        let p = svg[at..].find(&head).unwrap_or_else(|| panic!("{head}")) + at;
        assert!(p >= at);
        at = p;
        // the rule's first part (up to "; ") opens the line under the title
        let rule = series[i].get("shape_rule").unwrap().str().unwrap();
        let first = esc(rule.split("; ").next().unwrap());
        assert!(svg[p..].contains(&first), "{class}: {first}");
    }
    // one open mark per `nothing` (the upper limit), one filled per `peak`
    let nothing = CLASSES
        .iter()
        .flat_map(|c| c.1)
        .filter(|y| *y == 0.0)
        .count();
    let peaks = CLASSES.len() * 5 - nothing;
    assert_eq!(
        svg.matches("fill=\"#ffffff\" stroke=\"#E69F00\"").count(),
        nothing
    );
    assert_eq!(
        svg.matches("fill=\"#0072B2\" stroke=\"#ffffff\"").count(),
        peaks
    );
    assert_eq!(svg.matches("<text").count(), svg.matches("</text>").count());
    assert!(svg.contains(">Time (min)</text>"));
}

#[test]
fn the_figure_is_deterministic_and_the_route_and_the_body_draw_the_same() {
    let (a, s) = campaign();
    let one = route_text(&a, &s, "figure=1&quantity=height").unwrap();
    assert_eq!(one, route_text(&a, &s, "quantity=height&figure=1").unwrap());
    // the site draws the route's JSON (`figure=1` is checked, not drawn, by `route_json`): the same text
    let doc = route_json(&a, &s, "quantity=height&figure=1").unwrap();
    assert!(doc.starts_with("{\"schema\""));
    assert_eq!(figure_text(&doc).unwrap(), one);
    assert_eq!(
        figure_text("not json").unwrap_err().key,
        "err.raw.profile.param"
    );
    assert!(one.contains("Time course of the height in each series"));
}

#[test]
fn no_series_is_a_figure_that_says_so_and_figure_takes_only_one() {
    let (_, s) = campaign();
    let svg = route_text("[]", &s, "figure=1").unwrap();
    assert!(svg.contains(&esc(&tx("note.rawprofile.fig.empty", &[]))));
    assert_eq!(
        route_text("[]", &s, "figure=yes").unwrap_err().key,
        "err.raw.profile.param"
    );
    let src = include_str!("rawprofile_fig.rs");
    let keys: Vec<&str> = src
        .split('"')
        .filter(|s| s.starts_with("note.rawprofile.fig.") && !s.contains(' ') && !s.ends_with('.'))
        .collect();
    assert!(keys.len() >= 8, "{keys:?}");
    for k in keys {
        assert_ne!(tx(k, &[]), k, "no text for {k}");
    }
}

/// The number under a tick is the time of its point: over an hour 2.5 min was written "3" and 7.5 min "8".
#[test]
fn a_tick_names_the_time_of_its_point() {
    let (mut parts, mut cs) = (Vec::new(), Vec::new());
    for (k, t) in [0.0, 2.5, 7.5, 60.0].iter().enumerate() {
        let f = format!("t{k}.mzML");
        parts.push(format!(r#"{{"file":"{f}","answer":{}}}"#, answer(10.0 + t)));
        let mut c = Sample::new(&f, "", k as u32 + 1);
        c.set_time(Some(*t), "min");
        cs.push(c);
    }
    let svg = route_text(
        &format!("[{}]", parts.join(",")),
        &crate::samples::to_json(&cs),
        "figure=1",
    )
    .unwrap();
    for n in ["0", "2.5", "7.5", "60"] {
        assert!(svg.contains(&format!(">{n}</text>")), "{n}: {svg}");
    }
    assert!(!svg.contains(">3</text>") && !svg.contains(">8</text>"));
}
