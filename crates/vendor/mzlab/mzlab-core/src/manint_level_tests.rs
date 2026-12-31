//! A `line` applied to another sample is placed again on its trace: the levels of the source are counts of the source.

use super::super::{follow_text, table_text};
use crate::json::{parse, Value};

/// A trace of 6 min at 0.6 s: `scale` times (a peak at 3.0 min and, with `shoulder`, one that meets it at 3.2 min) over `background` counts.
fn trace(scale: f64, background: f64, shoulder: bool) -> String {
    let gauss = |x: f64, at: f64, h: f64| h * (-0.5 * ((x - at) * 60.0 / 3.0).powi(2)).exp();
    let (mut t, mut y) = (Vec::new(), Vec::new());
    for i in 0..600 {
        let x = f64::from(i) * 0.01;
        let two = if shoulder { gauss(x, 3.2, 6e4) } else { 0.0 };
        t.push(format!("{x:.2}"));
        y.push((background + scale * (gauss(x, 3.0, 8e4) + two)).to_string());
    }
    let (t, y) = (t.join(","), y.join(","));
    format!(r#"[{{"q1":321.5,"q3":123.4,"name":"A","rt":[{t}],"y":[{y}]}}]"#)
}

fn files(target: &str, shoulder: bool) -> String {
    let source = trace(1.0, 900.0, shoulder);
    format!(
        r#"[{{"name":"s.mzML","transitions":{source}}},{{"name":"t.mzML","transitions":{target}}}]"#
    )
}

/// The area of the sample `row` of the table, for the window `w`.
fn area(files: &str, w: &str, row: usize) -> f64 {
    let t = table_text(files, &format!("[{w}]"), false).unwrap();
    let at = t
        .lines()
        .next()
        .unwrap()
        .split(',')
        .position(|c| c == "area");
    let line = t.lines().nth(row + 1).unwrap();
    line.split(',').nth(at.unwrap()).unwrap().parse().unwrap()
}

fn window(a: f64, b: f64, line: &str) -> String {
    format!(r#"{{"file":0,"tr":0,"a":{a},"b":{b},"baseline":"line","line":{line},"follow":true}}"#)
}

#[test]
fn a_tenth_of_the_peak_has_a_tenth_of_the_area_whatever_its_background() {
    // the foot of the peak on one side, the valley with its neighbour on the other: the line is the background of the source
    for (shoulder, b) in [(false, 3.25), (true, 3.1)] {
        let w = window(2.75, b, &format!("[2.75,900,{b},900]"));
        for background in [0.0, 40.0, 900.0, 7000.0] {
            let f = files(&trace(0.1, background, shoulder), shoulder);
            let (source, target) = (area(&f, &w, 0), area(&f, &w, 1));
            let off = target / source / 0.1 - 1.0;
            assert!(off.abs() < 1e-3, "background {background}: {off}");
        }
    }
}

#[test]
fn a_sample_without_the_peak_is_measured_from_its_own_signal() {
    let f = files(&trace(0.0, 30.0, false), false);
    let w = window(2.75, 3.25, "[2.75,900,3.25,900]");
    assert_eq!(area(&f, &w, 1), 0.0);
}

#[test]
fn the_page_gets_the_line_that_measures_the_row() {
    let f = files(&trace(0.1, 40.0, false), false);
    let line = |w: &str| {
        let rows = parse(follow_text(&f, w).unwrap().as_bytes()).unwrap();
        let l = rows.at(0).unwrap().get("line")?;
        Some(l.arr().iter().filter_map(Value::f64).collect::<Vec<f64>>())
    };
    let l = line(&window(2.75, 3.25, "[2.75,900,3.25,900]")).unwrap();
    assert_eq!((l[0], l[2]), (2.75, 3.25));
    assert!(
        (l[1] - 40.0).abs() < 0.1 && (l[3] - 40.0).abs() < 0.1,
        "{l:?}"
    );
    assert_eq!(line(r#"{"file":0,"tr":0,"a":2.75,"b":3.25}"#), None);
}
