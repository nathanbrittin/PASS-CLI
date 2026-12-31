//! The zip UNICORN 6 and 7 export: `Result.xml`, an XML for each chromatogram with the names and the units of its curves, and for each curve a zip in the zip with its
//! values and its volumes. The numbers are an array as .NET writes it, or bare.
use super::{add_volume, curve, mark, minutes, refusal};
use crate::traces::{About, Run, Source};
use mzlab_core::error::{Error, Result};
use mzlab_core::readers::Limits;
use mzlab_core::sortc::SortC as _;
use mzlab_core::spechead::tags::unescape;
use mzlab_core::zipread::{Archive, Entry};

/// The files of a curve.
const VALUES: &str = "CoordinateData.Amplitudes";
const VOLUMES: &str = "CoordinateData.Volumes";
/// What an array of .NET starts with, before the count of its numbers and the type of a number (32 bits); one byte ends it.
const ARRAY: [u8; 22] = [
    0, 1, 0, 0, 0, 0xff, 0xff, 0xff, 0xff, 1, 0, 0, 0, 0, 0, 0, 0, 0x0f, 1, 0, 0, 0,
];
const REAL: u8 = 0x0b;
/// The most the zip of one curve unpacks to.
const CURVE: usize = 1 << 28;

pub struct Export {
    archive: Archive,
    /// The name of each chromatogram and its XML.
    charts: Vec<(String, String)>,
    result: String,
    /// The list of the files of the archive is gone: a cut copy.
    cut: bool,
}

/// What `<name>` holds, as written.
fn inner<'a>(xml: &'a str, name: &str) -> Option<&'a str> {
    let (_, rest) = xml.split_once(&format!("<{name}>"))?;
    Some(rest.split_once(&format!("</{name}>"))?.0)
}

fn value(xml: &str, name: &str) -> Option<String> {
    let v = unescape(inner(xml, name)?, false);
    Some(v.trim().to_string()).filter(|v| !v.is_empty())
}

fn number(xml: &str, name: &str) -> Option<f64> {
    let v: f64 = value(xml, name)?.parse().ok()?;
    v.is_finite().then_some(v)
}

/// The elements `name` with their attributes and what they hold.
fn elements<'a>(xml: &'a str, name: &str) -> Vec<&'a str> {
    let (from, to) = (format!("<{name} "), format!("</{name}>"));
    let starts = xml.split(from.as_str()).skip(1);
    starts
        .map(|e| e.split_once(&to).map_or(e, |e| e.0))
        .collect()
}

/// An array of numbers and whether it is whole.
fn numbers(b: &[u8]) -> (Vec<f64>, bool) {
    let (b, said) = match b.strip_prefix(&ARRAY) {
        Some(b) => {
            let n = b.first_chunk::<4>().map_or(0, |n| u32::from_le_bytes(*n));
            let from = if b.get(4) == Some(&REAL) { 5 } else { b.len() };
            (&b[from..], n as usize)
        }
        None => (b, b.len() / 4),
    };
    let all = b.as_chunks::<4>().0.iter().take(said);
    let all: Vec<f64> = all.map(|v| f64::from(f32::from_le_bytes(*v))).collect();
    let whole = all.len() == said;
    (all, whole)
}

impl Export {
    pub fn read(mut archive: Archive, stem: &str) -> Result<Export> {
        let mut result = String::new();
        let mut charts = Vec::new();
        for e in archive.entries.clone() {
            if !e.name.to_ascii_lowercase().ends_with(".xml") {
                continue;
            }
            let Ok((b, _)) = archive.read(&e) else {
                continue;
            };
            let xml = String::from_utf8_lossy(&b).into_owned();
            if xml.contains("<Chromatogram ") {
                let name = value(&xml, "ChromatogramName").unwrap_or_default();
                charts.push((name, xml));
            } else if e.name.ends_with("Result.xml") {
                result = xml;
            }
        }
        if charts.is_empty() {
            return Err(refusal("the archive holds no chromatogram of UNICORN"));
        }
        charts.sortc_by(|a, b| a.0.cmp(&b.0));
        let one = charts.len() == 1;
        for (name, _) in &mut charts {
            *name = if one {
                stem.into()
            } else {
                format!("{stem} {name}")
            };
        }
        Ok(Export {
            cut: !archive.listed,
            archive,
            charts,
            result,
        })
    }

    /// The values and the volumes of the curve in the file `name`, and whether they are whole.
    fn points(&mut self, name: &str) -> Option<(Vec<f64>, Vec<f64>, bool)> {
        let named = |e: &&Entry| {
            let n = e.name.strip_suffix(".zip").unwrap_or(&e.name);
            n.ends_with(name)
        };
        let e = self.archive.entries.iter().find(named).cloned()?;
        let (b, mut whole) = self.archive.read(&e).ok()?;
        // zeros may follow the end of the archive
        let end = b.iter().rposition(|c| *c != 0)?;
        let b = b[..(end + 23).min(b.len())].to_vec();
        let limits = Limits {
            byte: CURVE as u64,
            ..Limits::desktop()
        };
        let len = b.len() as u64;
        let mut zip = Archive::open(Box::new(b), len, &limits).ok()?;
        whole &= zip.listed;
        let mut get = |name: &str| {
            let e = zip.entries.iter().find(|e| e.name == name).cloned();
            let (b, all) = zip.read(&e?).ok()?;
            let (v, n) = numbers(&b);
            Some((v, all && n))
        };
        let (values, a) = get(VALUES)?;
        // a curve the user made may have no volumes
        let (volumes, b) = get(VOLUMES).unwrap_or((Vec::new(), true));
        Some((values, volumes, whole && a && b))
    }
}

/// `v` on the straight line between the points (`x`, `y`) around it; `x` grows.
fn between(x: &[f64], y: &[f64], v: f64) -> Option<f64> {
    let k = x.partition_point(|p| *p < v).min(x.len().checked_sub(1)?);
    let j = k.saturating_sub(1);
    let (dx, dy) = (x[k] - x[j], y[k] - y[j]);
    Some(if dx > 0.0 {
        y[j] + dy * ((v - x[j]) / dx).clamp(0.0, 1.0)
    } else {
        y[k]
    })
}

impl Source for Export {
    fn names(&self) -> Vec<String> {
        self.charts.iter().map(|c| c.0.clone()).collect()
    }

    fn run(&mut self, c: usize) -> Result<Run> {
        let chart = self.charts.get(c).map(|c| c.1.clone());
        let xml = chart.ok_or_else(|| Error::new("error.badIndex").with("c", c))?;
        let mut run = Run::default();
        let mut volume: Option<(String, Vec<f64>, Vec<f64>)> = None;
        let mut by_volume = Vec::new();
        run.lost += usize::from(self.cut);
        for e in elements(&xml, "Curve") {
            let name = value(e, "Name").unwrap_or_else(|| "Curve".into());
            let file = value(e, "BinaryCurvePointsFileName");
            let Some((values, volumes, whole)) = file.and_then(|f| self.points(&f)) else {
                run.lost += 1;
                continue;
            };
            run.lost += usize::from(!whole);
            if values.is_empty() {
                continue;
            }
            let unit = value(e, "AmplitudeUnit").unwrap_or_default();
            let step = number(e, "DistanceBetweenPoints").unwrap_or(0.0);
            let start = number(e, "DistanceToStartPoint").unwrap_or(0.0);
            let at: Vec<f64> = (0..values.len()).map(|k| start + k as f64 * step).collect();
            let time = value(e, "TimeUnit").and_then(|u| minutes(&u));
            if value(e, "IsoChroneType").as_deref() == Some("Volume") || time.is_none() {
                by_volume.push((name, unit, at, values));
                continue;
            }
            let at: Vec<f64> = at.iter().map(|t| t * time.unwrap_or(1.0)).collect();
            let longer = volume.as_ref().is_none_or(|v| v.1.len() < at.len());
            if longer && volumes.len() == at.len() {
                let ml = value(e, "VolumeUnit").unwrap_or_else(|| "ml".into());
                volume = Some((ml, at.clone(), volumes));
            }
            run.traces.push(curve(&name, &unit, at, values));
        }
        for (name, unit, at, values) in by_volume {
            // the time each volume passed at, from the curves that have both
            let time = volume.as_ref().and_then(|(_, t, v)| {
                at.iter()
                    .map(|x| between(v, t, *x))
                    .collect::<Option<Vec<f64>>>()
            });
            match time {
                Some(time) => run.traces.push(curve(&name, &unit, time, values)),
                None => run.lost += 1,
            }
        }
        if let Some((ml, time, v)) = volume {
            add_volume(&mut run, &ml, time, v);
        }
        Ok(run)
    }

    fn about(&self, c: usize) -> About {
        let xml = self.charts.get(c).map_or("", |c| c.1.as_str());
        let started = value(xml, "MethodStartTime").or_else(|| value(&self.result, "Created"));
        let mut fields = Vec::new();
        for (key, name) in [
            ("Name", "result"),
            ("SystemName", "system"),
            ("SystemTypeName", "type of system"),
            ("BatchId", "batch"),
        ] {
            let v = value(&self.result, key);
            fields.extend(v.map(|v| ("unicorn", name.into(), v, String::new())));
        }
        for e in elements(xml, "EventCurve") {
            let kind = match e.split('"').nth(1) {
                Some("Fraction") => "fraction",
                Some("Injection") => "injection",
                _ => continue,
            };
            for (k, e) in elements(e, "Event").into_iter().enumerate() {
                let get = |n| number(e, n).unwrap_or(0.0);
                let said = value(e, "EventText").unwrap_or_default();
                let name = format!("{kind} {}", k + 1);
                fields.push(mark(name, &said, get("EventTime"), get("EventVolume")));
            }
        }
        About {
            model: value(&self.result, "SystemName"),
            sample: value(&self.result, "Name"),
            // without the milliseconds
            acquired: started.map(|t| t.split('.').next().unwrap_or("").to_string()),
            fields,
            ..About::default()
        }
        .of_akta()
    }
}
