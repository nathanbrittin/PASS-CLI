//! What the acquisition method of a QqQ run says of its transitions and the MRM visits do not: the compound, and the energy of a visit whose products
//! have energies of their own. The rows come from the `Scan Segments` tables of the method report, or from an older `AcqMethod.xml` in plain XML.

use super::lcdoc::whole;
use super::lcmethod::{blocks, tag, LcMethod};
use super::srm::{thousandths, Q3_JITTER};

/// How far (min) a trace may start or end from the time window its row of the method gives it.
const WINDOW_REACH: f64 = 0.2;

/// A transition of the method: Q1 and Q3 in thousandths, polarity (0: the row does not say), collision energy, compound and the time window (min) of a
/// scheduled method.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Row {
    q1: i64,
    q3: i64,
    polarity: i8,
    ce: Option<f64>,
    compound: String,
    window: Option<(f64, f64)>,
    /// The time segment of the method, from 1 (0: the method does not number them).
    segment: i32,
    /// The number of its scan segment, the `ScanMethodID` of the visits (0: not said).
    method: i32,
}

/// Where the visits of a trace are in the method: the time segment and the row (`ScanMethodID`), numbered again in each segment.
#[derive(Debug, Clone, Copy)]
pub(super) struct At {
    pub segment: i32,
    pub method: i32,
}

fn sign(polarity: Option<&str>) -> i8 {
    match polarity {
        Some("Positive") => 1,
        Some("Negative") => -1,
        _ => 0,
    }
}

/// The window of `width` minutes around `center`.
fn window(center: Option<f64>, width: Option<f64>) -> Option<(f64, f64)> {
    let (c, w) = center.zip(width.filter(|w| *w > 0.0))?;
    Some((c - w / 2.0, c + w / 2.0))
}

/// The name on one line: it goes in the id of a chromatogram.
fn one_line(name: Option<&str>) -> String {
    let words: Vec<&str> = name.unwrap_or("").split_whitespace().collect();
    words.join(" ")
}

/// The rows of the tables of the method report.
pub(super) fn rows_of(m: &LcMethod) -> Vec<Row> {
    let tables = m.tables.iter().filter(|t| t.name == "Scan Segments");
    tables
        .flat_map(|t| {
            (0..t.rows.len()).filter_map(move |k| {
                let cell = |name: &str| t.cell(k, name).and_then(whole);
                Some(Row {
                    q1: thousandths(cell("Prec Ion")?),
                    q3: thousandths(cell("Prod Ion")?),
                    polarity: sign(t.cell(k, "Polarity")),
                    ce: cell("CE (V)").map(f64::abs),
                    compound: one_line(t.cell(k, "Cpd Name")),
                    window: window(cell("Ret Time (min)"), cell("Ret Window")),
                    segment: t.seg as i32,
                    method: 0,
                })
            })
        })
        .collect()
}

/// The rows of a method in plain XML, one time segment after the other.
pub(super) fn plain_rows(text: &str) -> Vec<Row> {
    let segments = blocks(text, "timeSegment");
    if segments.is_empty() {
        return segment_rows(text, 0);
    }
    let numbered = segments.into_iter().zip(1..);
    numbered.flat_map(|(t, k)| segment_rows(t, k)).collect()
}

/// The rows of a time segment: a `scanSegment` holds the polarity and the window of its `scanElement`s.
fn segment_rows(text: &str, segment: i32) -> Vec<Row> {
    let mut out = Vec::new();
    for s in blocks(text, "scanSegment") {
        let of = |b: &str, name: &str| tag(b, name).as_deref().and_then(whole);
        if !tag(s, "scanType").is_some_and(|t| t.contains("MRM")) {
            continue;
        }
        let polarity = sign(tag(s, "ionPolarity").as_deref());
        let window = window(of(s, "scheduledTime"), of(s, "timeWindow"));
        let method = tag(s, "index").and_then(|k| k.parse().ok()).unwrap_or(0);
        for e in blocks(s, "scanElement") {
            let Some((q1, q3)) = of(e, "ms1LowMz").zip(of(e, "ms2LowMz")) else {
                continue;
            };
            out.push(Row {
                q1: thousandths(q1),
                q3: thousandths(q3),
                polarity,
                ce: of(e, "collisionEnergy").map(f64::abs),
                compound: one_line(tag(e, "compoundName").as_deref()),
                window,
                segment,
                method,
            });
        }
    }
    out
}

/// The rows of a transition; a run or a row that does not say its polarity meets both. The ones of its own time segment, when the method has any there.
fn rows_near(rows: &[Row], (q1, q3, polarity): (i64, i64, i8), segment: i32) -> Vec<&Row> {
    let near = |a: i64, b: i64| a.abs_diff(b) <= Q3_JITTER as u64;
    let mut found: Vec<&Row> = rows
        .iter()
        .filter(|r| near(r.q1, q1) && near(r.q3, q3))
        .filter(|r| r.polarity == 0 || polarity == 0 || r.polarity == polarity)
        .collect();
    if found.iter().any(|r| r.segment == segment) {
        found.retain(|r| r.segment == segment);
    }
    found
}

/// The energy of a transition in the method, when all its rows agree or the one of the visits says it.
pub(super) fn energy_in(rows: &[Row], (q1, q3, polarity): (f64, f64, i8), at: At) -> Option<f64> {
    let near = rows_near(
        rows,
        (thousandths(q1), thousandths(q3), polarity),
        at.segment,
    );
    let one = |rows: &mut dyn Iterator<Item = &&Row>| {
        let mut found = rows.filter_map(|r| r.ce);
        let first = found.next()?;
        found.all(|ce| ce == first).then_some(first)
    };
    one(&mut near.iter()).or_else(|| one(&mut near.iter().filter(|r| r.method == at.method)))
}

/// The one name of `rows`; None when they have none or more than one.
fn only(rows: &[&Row]) -> Option<String> {
    let first = &rows.first()?.compound;
    let one = !first.is_empty() && rows.iter().all(|r| r.compound == *first);
    one.then(|| first.clone())
}

/// The compound of the trace of a transition measured from `from` to `to` (min). Two compounds may share the masses: the energy tells them apart, then
/// the time window of the method, then the number of the row. A trace that fits two of them gets no name. `at`: where the trace starts.
pub(super) fn compound_in(
    rows: &[Row],
    (transition, at): ((i64, i64, i8), At),
    ce: Option<f64>,
    (from, to): (f64, f64),
) -> Option<String> {
    let mut found = rows_near(rows, transition, at.segment);
    let keep = |found: &mut Vec<&Row>, fits: &dyn Fn(&Row) -> bool| {
        if found.iter().any(|r| fits(r)) {
            found.retain(|r| fits(r));
        }
    };
    if only(&found).is_none() {
        keep(&mut found, &|r| ce.is_some() && r.ce == ce);
        keep(&mut found, &|r| {
            r.window.is_some_and(|(a, b)| {
                (from - a.max(0.0)).abs() <= WINDOW_REACH && to <= b + WINDOW_REACH
            })
        });
    }
    if only(&found).is_none() {
        keep(&mut found, &|r| r.method == at.method);
    }
    only(&found)
}

#[cfg(test)]
#[path = "srm_method_tests.rs"]
mod tests;
