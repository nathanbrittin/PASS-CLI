//! AnIML: an `ExperimentStep` per measurement, one inside the other (a spectrum inside the chromatography it was taken from), each with the tables (`SeriesSet`) of its `Result`.

use super::axes::{array, date, measured, personal, points, trace};
use super::axes::{Axis, Found, Place};
use super::xml::{numbers, Document, Kind, Node};
use crate::exchange::broken;
use crate::exchange::run::{One, Scan};
use mzlab_core::error::Result;
use mzlab_core::readers::Limits;

const INDEPENDENT: &str = "independent";

/// The spectra of a detector by wavelength of one sample: the wavelengths, the unit and the rows.
type Rows = (Vec<f64>, String, Vec<(f64, Vec<f64>)>);

struct Sample {
    id: String,
    one: One,
    places: Vec<Place>,
    rows: Option<Rows>,
}

pub(super) fn read(d: &Document, limits: &Limits) -> Result<Found> {
    let root = d.root().ok_or_else(|| broken("no element"))?;
    let mut f = Found {
        samples: Vec::new(),
        other: String::new(),
        values,
    };
    let mut all: Vec<Sample> = Vec::new();
    for step in root.below("ExperimentStep") {
        let id = sample_of(step);
        let at = all.iter().position(|s| s.id == id).unwrap_or_else(|| {
            all.push(Sample {
                one: about(root, step, &id),
                id,
                places: Vec::new(),
                rows: None,
            });
            all.len() - 1
        });
        for r in step.all("Result") {
            if r.first("SeriesSet").is_none() && r.first("Category").is_some() {
                note(&mut f.other, step, "single values");
            }
            for set in r.all("SeriesSet") {
                table(&mut all[at], root, (step, r, set), &mut f.other);
            }
        }
    }
    let several = all.len() > 1;
    for mut s in all {
        if let Some((waves, unit, rows)) = s.rows.take() {
            array(&mut s.one, waves, rows, measured(&unit), limits)?;
        }
        if !several {
            s.one.name = None;
        }
        f.samples.push((s.one, s.places));
    }
    Ok(f)
}

/// The test sample of a step, or the first one it names.
fn sample_of(step: Node) -> String {
    let infrastructure = step.first("Infrastructure");
    let set = infrastructure.and_then(|i| i.first("SampleReferenceSet"));
    let all: Vec<Node> = set.iter().flat_map(|s| s.all("SampleReference")).collect();
    let test = all.iter().find(|r| r.get("role") == "Test Sample");
    test.or(all.first())
        .map_or_else(String::new, |r| r.get("sampleID"))
}

fn unit(series: Node) -> String {
    series
        .first("Unit")
        .map_or_else(String::new, |u| u.get("label"))
}

/// The numbers of a `Series`: one by one, encoded, or a start and a step.
fn values(series: Node) -> Vec<f64> {
    let kind = match series.get("seriesType").as_str() {
        "Float64" => Kind::F64,
        "Int32" => Kind::I32,
        "Int64" => Kind::I64,
        _ => Kind::F32,
    };
    let mut out = Vec::new();
    for set in series.children() {
        if set.is("EncodedValueSet") {
            out.extend(numbers(set.raw(), kind, true));
        } else if set.is("IndividualValueSet") {
            out.extend(set.children().map_while(Node::number));
        } else if set.is("AutoIncrementedValueSet") {
            let one = |name| set.first(name)?.children().next()?.number();
            let (Some(start), Some(step)) = (one("StartValue"), one("Increment")) else {
                continue;
            };
            let n = length(set, series).min(1 << 26);
            out.extend((0..n).map(|k| start + step * k as f64));
        }
    }
    out
}

/// The points of a set: its own last index, or the length of the table.
fn length(set: Node, series: Node) -> usize {
    let at = |name: &str| set.get(name).parse::<usize>().ok();
    if let Some(end) = at("endIndex") {
        return end.saturating_sub(at("startIndex").unwrap_or(0)) + 1;
    }
    let table = series.parent("SeriesSet");
    table
        .and_then(|t| t.get("length").parse().ok())
        .unwrap_or(0)
}

/// The value of a parameter of `n` or of a category below it.
fn parameter(n: Node, name: &str) -> Option<String> {
    let mut all = n.below("Parameter");
    let p = all.find(|p| p.get("name") == name)?;
    let v = p.children().next()?.text();
    (!v.is_empty()).then_some(v)
}

/// The minutes of the point of the parent step where this one was taken.
fn moment(root: Node, step: Node) -> Option<f64> {
    let infrastructure = step.first("Infrastructure")?;
    let mut all = infrastructure.below("ParentDataPointReference");
    all.find_map(|r| {
        let id = r.get("seriesID");
        let series = root.below("Series").find(|s| s.get("seriesID") == id)?;
        let Axis::Time(f) = Axis::of(&unit(series)) else {
            return None;
        };
        Some(r.first("StartValue")?.children().next()?.number()? * f)
    })
}

fn table(s: &mut Sample, root: Node, (step, r, set): (Node, Node, Node), other: &mut String) {
    let all: Vec<Node> = set.all("Series").collect();
    let x = all.iter().find(|a| a.get("dependency") == INDEPENDENT);
    let Some(x) = x.or(all.first()).copied() else {
        return;
    };
    let ys = all.iter().filter(|y| y.i != x.i).copied();
    let label = unit(x);
    match Axis::of(&label) {
        Axis::Mz => {
            // the first table over m/z is the intensity; the others say it again as a part of the highest peak
            let Some(y) = ys.into_iter().next() else {
                return;
            };
            let (a, b) = (values(x), values(y));
            // the length written on the table is not to be trusted: programs copy that of another one
            let short = a.len() != b.len();
            let mut scan = Scan::of(&points(a, b));
            scan.partial = short;
            scan.time = moment(root, step);
            say(&mut scan, step, r);
            s.one.scans.push(scan);
            s.places.push((x.i, y.i));
        }
        Axis::Time(f) => {
            let time: Vec<f64> = values(x).iter().map(|v| v * f).collect();
            for y in ys.filter(|y| y.get("seriesType") != "String") {
                let unit = unit(y);
                let name = y.get("name");
                trace(&mut s.one, &name, time.clone(), values(y), measured(&unit));
            }
        }
        Axis::Nanometers => {
            let (Some(at), Some(y)) = (moment(root, step), ys.into_iter().next()) else {
                return note(other, step, &x.get("name"));
            };
            let waves = values(x);
            let rows = s.rows.get_or_insert_with(|| (waves, unit(y), Vec::new()));
            rows.2.push((at, values(y)));
        }
        Axis::Other => note(other, step, &x.get("name")),
    }
}

fn note(other: &mut String, step: Node, axis: &str) {
    if other.is_empty() {
        let technique = step.first("Technique").map(|t| t.get("name"));
        let name = technique.filter(|t| !t.is_empty());
        *other = format!("{} ({axis})", name.unwrap_or_else(|| step.get("name")));
    }
}

/// What the step says of its spectrum: the kind of its points, the polarity, the stage and the ion broken for it.
fn say(scan: &mut Scan, step: Node, r: Node) {
    if let Some(kind) = parameter(r, "Type") {
        let kind = kind.to_ascii_lowercase();
        if kind.contains("centroid") || kind.contains("profile") {
            scan.profile = kind.contains("profile");
        }
    }
    scan.polarity = match parameter(r, "Polarity").as_deref() {
        Some("+" | "positive" | "Positive") => 1,
        Some("-" | "negative" | "Negative") => -1,
        _ => 0,
    };
    scan.filter = step.get("name");
    let Some(m) = step.first("Method") else {
        return;
    };
    let stages = parameter(m, "MSn Stages").and_then(|v| v.parse::<u8>().ok());
    let (category, ion) = match stages {
        Some(2) => ("MSMS", "Precursor Mass"),
        Some(3) => ("MS3", "Precursor Mass 2"),
        _ => return,
    };
    let found = m.below("Category").find(|c| c.get("name") == category);
    if let Some(c) = found {
        scan.level = stages.unwrap_or(1);
        scan.precursor = parameter(c, ion).and_then(|v| v.parse().ok());
    }
}

fn about(root: Node, step: Node, id: &str) -> One {
    let mut samples = root.below("Sample");
    let sample = samples.find(|s| s.get("sampleID") == id);
    let name = sample.map(|s| s.get("name")).filter(|n| !n.is_empty());
    let mut one = One {
        name: name.clone().or(Some(id.to_string())),
        ..One::default()
    };
    let a = &mut one.about;
    a.sample = name;
    let infrastructure = step.first("Infrastructure");
    a.acquired = date(infrastructure.map_or_else(String::new, |i| i.text_of("Timestamp")));
    let Some(m) = step.first("Method") else {
        return one;
    };
    if let Some(device) = m.first("Device") {
        let said = |name| Some(device.text_of(name)).filter(|v| !v.is_empty());
        (a.maker, a.model) = (said("Manufacturer"), said("Name"));
        a.fields.extend(
            ["SerialNumber", "FirmwareVersion"]
                .iter()
                .filter_map(|n| Some((n.to_string(), said(n)?, false))),
        );
    }
    if let Some(author) = m.first("Author") {
        let who = author.children().filter(|c| !c.raw().is_empty());
        let named = ["Name", "Phone", "Location", "Email", "Affiliation", "Role"];
        a.fields.extend(who.filter_map(|c| {
            let n = named.iter().find(|n| c.is(n))?;
            Some((format!("Author: {n}"), c.text(), true))
        }));
    }
    for p in m.below("Parameter") {
        let Some(v) = p.children().next() else {
            continue;
        };
        let (name, mut value) = (p.get("name"), v.text());
        if value.is_empty() || v.is("EmbeddedXML") || v.is("PNG") || v.is("SVG") {
            continue;
        }
        let unit = unit(p);
        if !unit.is_empty() {
            value = format!("{value} {unit}");
        }
        let group = p
            .parent("Category")
            .map_or_else(String::new, |c| c.get("name"));
        let name = match group.is_empty() {
            true => name,
            false => format!("{group}: {name}"),
        };
        let who = personal(&name);
        a.fields.push((name, value, who));
    }
    one
}
