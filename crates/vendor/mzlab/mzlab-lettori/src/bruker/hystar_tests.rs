//! The LC program of a HyStar method (all values are invented).

use super::{parse, section};

fn method(rows: &[(f64, f64, f64)]) -> String {
    let rows: String = rows
        .iter()
        .map(|(t, f, b)| {
            format!("<GradientItem><Time>{t}</Time><Flow>{f}</Flow><Mix>{b}</Mix></GradientItem>")
        })
        .collect();
    let inner = format!("<root><Method><OvenTemperature>45</OvenTemperature><Gradient>{rows}</Gradient></Method></root>");
    format!(
        "<root><LCMethodData><ModuleMethodData>{}</ModuleMethodData></LCMethodData></root>",
        inner.replace('<', "&lt;").replace('>', "&gt;")
    )
}

#[test]
fn seconds_shares_and_microlitres_become_the_units_of_the_document() {
    let p = parse(&method(&[
        (0.0, 0.25, 0.03),
        (1230.0, 0.25, 0.35000000000000003),
        (1500.0, 0.3, 0.9),
    ]))
    .unwrap();
    assert_eq!(
        p.gradient,
        [
            (0.0, 3.0, 0.00025),
            (20.5, 35.0, 0.00025),
            (25.0, 90.0, 0.0003)
        ]
    );
    assert_eq!(p.oven, Some(45.0));
    let doc = section("run.d/7.m/hystar.method", &p).unwrap().json();
    assert!(doc.contains("\"7.m/hystar.method / Gradient"), "{doc}");
    assert!(doc.contains("\"duration_min\":25"), "{doc}");
}

#[test]
fn a_method_without_a_gradient_or_a_damaged_one_gives_nothing() {
    assert_eq!(parse("<root></root>"), None);
    assert_eq!(parse(&method(&[])), None);
    let whole = method(&[(0.0, 0.2, 0.1)]);
    for end in 0..whole.len() {
        parse(&whole[..end]);
    }
}
