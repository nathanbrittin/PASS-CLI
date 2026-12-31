//! GAML: one `experiment` per sample, with a `trace` per detector: `coordinates` (the times of the rows), `Xdata` with its `values` and the `Ydata` over them.

use super::axes::{array, date, measured, named_as, personal, points, trace};
use super::axes::{Axis, Found, Place};
use super::xml::{numbers, Document, Kind, Node};
use crate::exchange::broken;
use crate::exchange::run::{One, Scan};
use mzlab_core::error::Result;
use mzlab_core::readers::Limits;
use std::collections::HashMap;

/// The techniques whose axis of time is not that of a chromatogram.
const OTHER: [&str; 6] = ["NMR", "IR", "RAMAN", "NIR", "XRAY", "THERMAL"];
const SECOND_CLOCK: &str = "Status Log";

pub(super) fn read(d: &Document, limits: &Limits) -> Result<Found> {
    let root = d.root().ok_or_else(|| broken("no element"))?;
    let mut f = Found {
        samples: Vec::new(),
        other: String::new(),
        values,
    };
    let converter = parameter(root, "converter_name");
    for e in root.all("experiment") {
        let mut places = Vec::new();
        let mut s = One {
            name: Some(e.get("name")).filter(|n| !n.is_empty()),
            ..One::default()
        };
        about(&mut s, root, e);
        // the first copy of a scan, by its time: a trace per filter repeats those of the whole run
        let mut seen: HashMap<u64, Vec<usize>> = HashMap::new();
        for t in e.all("trace") {
            let known = OTHER.contains(&t.get("technique").as_str());
            if known || !one(&mut s, &mut places, e, t, (&converter, &mut seen, limits))? {
                f.note(t);
            }
        }
        f.samples.push((s, places));
    }
    Ok(f)
}

impl Found {
    fn note(&mut self, t: Node) {
        if self.other.is_empty() && t.first("Xdata").is_some() {
            let label = t
                .first("Xdata")
                .map_or_else(String::new, |x| x.get("label"));
            self.other = format!("{} ({label})", t.get("technique"));
        }
    }
}

/// The numbers of an element that has `values`.
fn values(n: Node) -> Vec<f64> {
    let Some(v) = n.first("values") else {
        return Vec::new();
    };
    let kind = match v.get("format").as_str() {
        "FLOAT64" => Kind::F64,
        "INT32" => Kind::I32,
        "INT64" => Kind::I64,
        _ => Kind::F32,
    };
    let little = v.get("byteorder") != "MOTOROLA" && v.get("byteorder") != "BIG";
    numbers(v.raw(), kind, little)
}

fn declared(n: Node) -> usize {
    let v = n.first("values");
    v.and_then(|v| v.get("numvalues").parse().ok()).unwrap_or(0)
}

/// Adds what trace `t` holds to the sample; false when it is of no kind of ours.
fn one(
    s: &mut One,
    places: &mut Vec<Place>,
    e: Node,
    t: Node,
    (converter, seen, limits): (&str, &mut HashMap<u64, Vec<usize>>, &Limits),
) -> Result<bool> {
    let name = t.get("name");
    let rows = t.all("coordinates").find_map(|c| {
        let Axis::Time(f) = Axis::of(&c.get("units")) else {
            return None;
        };
        let minutes: Vec<f64> = values(c).iter().map(|v| v * f).collect();
        Some((c.get("linkid"), minutes))
    });
    let (link, times) = rows.unwrap_or_default();
    let totals = if link.is_empty() {
        Vec::new()
    } else {
        total_of(e, &link)
    };
    let mut row = 0;
    let mut ours = t.first("Xdata").is_none();
    for x in t.all("Xdata") {
        match Axis::of(&x.get("units")) {
            Axis::Mz => {
                let rows = (times.as_slice(), totals.as_slice());
                row = spectra(s, places, seen, x, (&name, rows, row));
                ours = true;
            }
            Axis::Time(f) => {
                // the sum of the rows of another trace of the file: those rows are read
                if x.first("link").is_some_and(|l| linked(e, l)) {
                    return Ok(true);
                }
                let time: Vec<f64> = values(x).iter().map(|v| v * f).collect();
                for y in x.all("Ydata") {
                    let v = values(y);
                    s.lost += usize::from(v.len() < declared(y));
                    let unit = y.get("units");
                    trace(s, &name, time.clone(), v, measured(&unit));
                }
                ours = true;
            }
            Axis::Nanometers if !times.is_empty() => {
                let all: Vec<Node> = x.all("Ydata").collect();
                let unit = all.first().map_or_else(String::new, |y| y.get("units"));
                // MassLynx counts absorbance in millionths and its converter does not say so
                let unit = match (converter, unit.as_str()) {
                    ("MASSLYNX", "UNKNOWN") => (1e-3, "mAU"),
                    (_, u) => measured(u),
                };
                let of_time = times.iter().copied().zip(all.iter().map(|y| values(*y)));
                array(s, values(x), of_time.collect(), unit, limits)?;
                ours = true;
            }
            _ => {}
        }
    }
    s.lost += times.len().saturating_sub(row) * usize::from(row > 0);
    Ok(ours)
}

/// The times and the totals of the rows of a trace.
type Rows<'a> = (&'a [f64], &'a [f64]);

/// Adds the spectra over the masses of `x`, the first of them in row `row` of its trace; gives the row after the last.
fn spectra(
    s: &mut One,
    places: &mut Vec<Place>,
    seen: &mut HashMap<u64, Vec<usize>>,
    x: Node,
    (name, (times, totals), mut row): (&str, Rows, usize),
) -> usize {
    let at = values(x);
    for y in x.all("Ydata") {
        let k = row;
        row += 1;
        let time = times.get(k).copied();
        let copies = seen.entry(time.unwrap_or(-1.0).to_bits()).or_default();
        if let Some(&c) = copies.iter().find(|&&c| same(x, y, places[c])) {
            named_as(&mut s.scans[c], name);
            s.scans[c].filter = name.to_string();
            continue;
        }
        let p = points(at.clone(), values(y));
        let mut scan = Scan::of(&p);
        scan.time = time;
        scan.filter = name.to_string();
        scan.partial = p.0.len() < declared(y);
        if let Some(&total) = totals.get(k) {
            scan.total = total;
        }
        named_as(&mut scan, name);
        scan.fields = y.all("parameter").map(field).collect();
        copies.push(places.len());
        places.push((x.i, y.i));
        s.scans.push(scan);
    }
    row
}

/// Are these the points of a scan already found? The text of the arrays is compared, without decoding it.
fn same(x: Node, y: Node, (x0, y0): Place) -> bool {
    fn text(n: Node<'_>) -> Option<&[u8]> {
        n.first("values").map(Node::raw)
    }
    text(y) == text(y.of(y0)) && text(x) == text(x.of(x0))
}

fn linked(e: Node, link: Node) -> bool {
    let id = link.get("linkref");
    let rows = e.below("coordinates");
    !id.is_empty() && rows.into_iter().any(|c| c.get("linkid") == id)
}

/// The trace of the totals of the rows with this link.
fn total_of(e: Node, link: &str) -> Vec<f64> {
    let mut all = e.below("Xdata");
    let x = all.find(|x| x.first("link").is_some_and(|l| l.get("linkref") == link));
    x.and_then(|x| x.first("Ydata"))
        .map_or_else(Vec::new, values)
}

fn field(p: Node) -> (String, String) {
    let label = Some(p.get("label")).filter(|l| !l.is_empty());
    (label.unwrap_or_else(|| p.get("name")), p.text())
}

/// The text of the parameter called `name`, or with that `alias`.
fn parameter(n: Node, name: &str) -> String {
    let mut all = n.all("parameter");
    let found = all.find(|p| {
        (p.get("name") == name || p.get("alias") == name) && !p.raw().trim_ascii().is_empty()
    });
    found.map_or_else(String::new, Node::text)
}

fn about(s: &mut One, root: Node, e: Node) {
    let a = &mut s.about;
    a.acquired = date(e.text_of("collectdate"));
    let names = [
        "SampleName",
        "Sample_Description",
        "Sample Name",
        "SampleID",
    ];
    let own = names.iter().map(|n| parameter(e, n));
    a.sample = own.into_iter().find(|v| !v.is_empty()).or(s.name.clone());
    let traces = e.all("trace").flat_map(|t| t.all("parameter"));
    let all = root
        .all("parameter")
        .chain(e.all("parameter"))
        .chain(traces);
    let mut seen = std::collections::HashSet::new();
    for p in all.filter(|p| p.get("group") != SECOND_CLOCK) {
        let (label, value) = field(p);
        let group = p.get("group");
        let name = match group.is_empty() {
            true => label,
            false => format!("{group}: {label}"),
        };
        if !value.is_empty() && seen.insert((name.clone(), value.clone())) {
            let who = personal(&name);
            a.fields.push((name, value, who));
        }
    }
}
