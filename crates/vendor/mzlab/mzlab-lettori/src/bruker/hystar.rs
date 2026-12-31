//! The LC program that HyStar leaves in the run (`*.m/hystar.method`): the method of each LC module is XML written as text inside XML.
//! Read: the gradient of a nanoElute (`GradientItem`: seconds, µL/min, share of B) with the temperature of its oven.

use mzlab_core::method::{num, obj, text, V};
use mzlab_core::readers::Member;

/// The largest method that is read: the real ones are some tens of kB.
const LARGEST: u64 = 4 << 20;
/// The most rows of a gradient.
const ROWS: usize = 1000;

#[derive(Debug, Default, PartialEq)]
pub(super) struct Program {
    /// Minutes, %B and mL/min of each row.
    pub gradient: Vec<(f64, f64, f64)>,
    pub oven: Option<f64>,
}

/// The text of `<name>…</name>` in `s`.
fn inside<'a>(s: &'a str, name: &str) -> Option<&'a str> {
    let s = s.split_once(&format!("<{name}>"))?.1;
    Some(s.split_once(&format!("</{name}>"))?.0)
}

fn number(s: &str, name: &str) -> Option<f64> {
    let v: f64 = inside(s, name)?.trim().parse().ok()?;
    v.is_finite().then_some(v)
}

/// `v` without the noise of a binary fraction (0.95000000000000007 is 95 %).
fn tidy(v: f64) -> f64 {
    (v * 1e6).round() / 1e6
}

pub(super) fn parse(text: &str) -> Option<Program> {
    let xml = text.replace("&lt;", "<").replace("&gt;", ">");
    let rows = inside(&xml, "Gradient")?;
    let gradient: Vec<(f64, f64, f64)> = rows
        .split("<GradientItem>")
        .skip(1)
        .take(ROWS)
        .filter_map(|r| {
            let (t, flow, b) = (number(r, "Time")?, number(r, "Flow")?, number(r, "Mix")?);
            Some((tidy(t / 60.0), tidy(b * 100.0), tidy(flow / 1000.0)))
        })
        .collect();
    (!gradient.is_empty()).then(|| Program {
        gradient,
        oven: number(&xml, "OvenTemperature"),
    })
}

/// The program of the run, and the member it came from. Of more than one method folder the first by name counts, as in the page (`BrukerD.HYSTAR`).
pub(super) fn read(members: &mut [Member]) -> Option<(String, Program)> {
    let m = members
        .iter_mut()
        .filter(|m| m.name.to_ascii_lowercase().ends_with(".m/hystar.method"))
        .min_by(|a, b| a.name.cmp(&b.name))
        .filter(|m| m.dim <= LARGEST)?;
    let mut b = vec![0; m.dim as usize];
    m.data.read_at(0, &mut b).ok()?;
    Some((m.name.clone(), parse(&String::from_utf8_lossy(&b))?))
}

/// The `lc` section of the `method/1` document.
pub(super) fn section(at: &str, p: &Program) -> Option<V> {
    let rows = p.gradient.iter().filter_map(|&(t, b, flow)| {
        obj(vec![
            ("t_min", num(Some(t))),
            ("B_pct", num(Some(b))),
            ("flow_mL_min", num(Some(flow))),
        ])
    });
    let first = p.gradient.first();
    // Without the folder of the run: the path under it is the part that says where to look.
    let at = at.rsplitn(3, '/').take(2).collect::<Vec<_>>();
    let at = format!("{}/{}", at.get(1).unwrap_or(&""), at[0]);
    let source = |kind: &str, what: &str| {
        let at = text(&format!("{at} / {what}"));
        obj(vec![("kind", text(kind)), ("at", at)])
    };
    obj(vec![
        ("gradient", Some(V::Arr(rows.collect()))),
        ("flow_mL_min", num(first.map(|r| r.2))),
        ("B_start_pct", num(first.map(|r| r.1))),
        ("oven_C", num(p.oven)),
        ("duration_min", num(p.gradient.last().map(|r| r.0))),
        (
            "sources",
            obj(vec![
                (
                    "gradient",
                    source("read", "Gradient (Time, Flow and Mix of each row)"),
                ),
                ("flow", source("read", "Gradient (Flow of the first row)")),
                (
                    "run_time",
                    source("inferred", "Gradient (Time of the last row)"),
                ),
                (
                    "oven",
                    source("read", "OvenTemperature").filter(|_| p.oven.is_some()),
                ),
            ]),
        ),
    ])
}

#[cfg(test)]
#[path = "hystar_tests.rs"]
mod tests;
