//! `raw profile` (`raw-profile/1`, `docs/agenti/raw-profile.md`): how one mass changes with time in each series. It reads the `raw xic` rows of the
//! files (never measures again), orders them by the `samples/1` time of each file and names the shape of each series (absent, sporadic, flat,
//! rise, decay, rise_fall, irregular) with the numbers and thresholds that decided it (`shape_rule`). The CLI, the app (op `rawprofile`) and
//! the lazy `.wasm` `raw` all call `profile`, so their bytes are one.

use crate::error::{Error, Result};
use crate::json::{parse, round, Out, Value};
use crate::routes::Query;
use crate::samples::Sample;

#[path = "rawprofile_match.rs"]
mod matching;
#[path = "rawprofile_shape.rs"]
mod shape;

use matching::{match_files, Found};
pub use shape::{classify, levels, spearman, Class, Levels};

pub const SCHEMA: &str = "raw-profile/1";

/// The thresholds of the shape classes (`--set`, route keys of the same names).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Shape {
    /// |Spearman rho| of a rise or a decay.
    pub rho_min: f64,
    /// The end value of a rise (the first of a decay) within this share of the maximum.
    pub end_frac: f64,
    /// Both ends of a rise_fall under this share of the maximum.
    pub inner_frac: f64,
    /// max / min over a series with a peak at every point.
    pub flat_ratio: f64,
}

impl Default for Shape {
    fn default() -> Self {
        Shape {
            rho_min: 0.8,
            end_frac: 0.2,
            inner_frac: 0.5,
            flat_ratio: 1.5,
        }
    }
}

/// The question: the quantity of the rows that is profiled and the shape thresholds.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Ask {
    /// `area` (true) or `height`.
    pub area: bool,
    pub s: Shape,
    /// `figure=1`: the route answers the SVG of `rawprofile_fig` instead of the JSON.
    pub figure: bool,
}

fn bad(name: &str, value: &str) -> Error {
    Error::new("err.raw.profile.param")
        .with("name", name)
        .with("value", value)
}

impl Ask {
    /// `[quantity=area|height][&rho_min=..&end_frac=..&inner_frac=..&flat_ratio=..][&figure=1]`; a value out of its range is refused.
    pub fn of(q: &Query) -> Result<Ask> {
        let d = Shape::default();
        let num = |k: &str, d: f64, ok: fn(f64) -> bool| match q.some(k) {
            None => Ok(d),
            Some(v) => v
                .trim()
                .parse::<f64>()
                .ok()
                .filter(|x| x.is_finite() && ok(*x))
                .ok_or_else(|| bad(k, v)),
        };
        let area = match q.some("quantity") {
            None | Some("area") => true,
            Some("height") => false,
            Some(v) => return Err(bad("quantity", v)),
        };
        let figure = match q.some("figure") {
            None => false,
            Some("1") => true,
            Some(v) => return Err(bad("figure", v)),
        };
        Ok(Ask {
            area,
            s: Shape {
                rho_min: num("rho_min", d.rho_min, |x| x > 0.0 && x <= 1.0)?,
                end_frac: num("end_frac", d.end_frac, |x| (0.0..1.0).contains(&x))?,
                inner_frac: num("inner_frac", d.inner_frac, |x| x > 0.0 && x < 1.0)?,
                flat_ratio: num("flat_ratio", d.flat_ratio, |x| x >= 1.0)?,
            },
            figure,
        })
    }

    /// The thresholds as JSON (`shape_set`, and `provenance.params` of the CLI).
    pub fn json(&self) -> String {
        let mut o = Out::default();
        o.raw("{\"rho_min\":")
            .num(self.s.rho_min)
            .raw(",\"end_frac\":")
            .num(self.s.end_frac);
        o.raw(",\"inner_frac\":")
            .num(self.s.inner_frac)
            .raw(",\"flat_ratio\":")
            .num(self.s.flat_ratio)
            .raw("}");
        o.0
    }
}

/// One file's `raw xic` answer: its name, its SHA-256 when known (two files of one name are told apart by it), the members of its sample (`scan_time_s`, `ion_quantum`) and its row of the mass.
pub struct In<'a> {
    pub file: &'a str,
    pub sha256: Option<&'a str>,
    pub members: &'a Value,
    pub row: &'a Value,
}

/// The profile: the members `quantity`, `shape_set`, `rows`, `series` (no braces) and the warnings, each a JSON object.
pub struct Done {
    pub body: String,
    pub warnings: Vec<String>,
}

/// A point of a series: the input index, the sample and the row.
struct Point<'a> {
    i: usize,
    s: &'a Sample,
}

/// The series of a sample: blanks, washes, darks and the other roles are their own series (`role`), samples and time zeros keep `series`.
fn group_of(s: &Sample) -> (&str, &str) {
    let role = match s.role() {
        "t0" | "sample" => "sample",
        "blank" if s.blank_kind.as_deref() == Some("wash") => "wash",
        r => r,
    };
    (role, s.series.as_str())
}

fn warn(key: &str, file: &str) -> String {
    let mut o = Out::default();
    o.raw("{\"key\":")
        .str(key)
        .raw(",\"params\":{\"file\":")
        .str(file)
        .raw("}}");
    o.0
}

fn num(v: &Value, k: &str) -> Option<f64> {
    v.get(k).and_then(|x| x.f64())
}

/// The area of one ion: the quantum over one scan. With `fill_ref_ms` (trap scans filled for different times) an ion of each scan has its own cps,
/// so it is the area of the row over its ions; none without ions.
fn area_per_count(row: &Value, members: &Value) -> Option<f64> {
    let q = members.get("ion_quantum")?;
    if q.get("fill_ref_ms").is_some() {
        let per = num(row, "area")? / num(row, "counts_net").filter(|&n| n > 0.0)?;
        return Some(per).filter(|&p| p > 0.0);
    }
    Some(num(q, "cps")? * num(members, "scan_time_s")?)
}

/// One row of a series: where the file sits, its verdict and value, the counting sigma and the upper limit (area only).
fn row_json(x: &In, s: &Sample, (role, name): (&str, &str), ask: &Ask) -> (String, f64, bool) {
    let (row, m) = (x.row, x.members);
    let qk = if ask.area { "area" } else { "height" };
    let verdict = row
        .get("verdict")
        .and_then(|v| v.str())
        .unwrap_or("no_data");
    let value = num(row, qk);
    let sigma = num(row, "counts_sigma")
        .zip(area_per_count(row, m))
        .filter(|_| ask.area)
        .map(|(c, a)| round(c * a, 3));
    let ul = num(row, "ul_area").filter(|_| ask.area && verdict == "nothing");
    let mut o = Out::default();
    o.raw("{\"series\":").str(name).raw(",\"role\":").str(role);
    o.raw(",\"time\":")
        .opt(s.time_min)
        .raw(",\"order\":")
        .int(i64::from(s.order));
    o.raw(",\"file\":")
        .str(x.file)
        .raw(",\"verdict\":")
        .str(verdict);
    o.raw(",\"value\":")
        .opt(value)
        .raw(",\"sigma\":")
        .opt(sigma);
    o.raw(",\"ul\":")
        .opt(ul)
        .raw(",\"ul_alpha\":")
        .opt(ul.and(num(row, "ul_alpha")));
    o.raw("}");
    let peak = verdict == "peak";
    (o.0, if peak { value.unwrap_or(0.0) } else { 0.0 }, peak)
}

/// The rows of one series in time order and its summary with the class.
fn series_json(
    ins: &[In],
    g: (&str, &str),
    mut v: Vec<Point>,
    ask: &Ask,
    rows: &mut Vec<String>,
) -> String {
    let timed = v.iter().all(|p| p.s.time_min.is_some());
    let x_of = |p: &Point| {
        if timed {
            p.s.time_min.unwrap_or(0.0)
        } else {
            f64::from(p.s.order)
        }
    };
    crate::sortc::slice_by(&mut v, |a, b| {
        x_of(a).total_cmp(&x_of(b)).then(a.i.cmp(&b.i))
    });
    let (mut y, mut peak, mut xs) = (Vec::new(), Vec::new(), Vec::new());
    for p in &v {
        let (r, value, is_peak) = row_json(&ins[p.i], p.s, g, ask);
        rows.push(r);
        y.push(value);
        peak.push(is_peak);
        xs.push(x_of(p));
    }
    let l = levels(&xs, &y, &peak, timed);
    let c = classify(&l, peak.iter().all(|p| *p), &ask.s);
    let max_x = c
        .max_at
        .and_then(|m| l.of.iter().position(|k| *k == m))
        .map(|i| xs[i]);
    let mut o = Out::default();
    o.raw("{\"series\":").str(g.1).raw(",\"role\":").str(g.0);
    o.raw(",\"x\":")
        .str(if timed { "time_min" } else { "injection_order" });
    o.raw(",\"n\":")
        .int(y.len() as i64)
        .raw(",\"n_peak\":")
        .int(peak.iter().filter(|p| **p).count() as i64);
    o.raw(",\"x_values\":")
        .floats(&xs)
        .raw(",\"shape\":")
        .str(c.shape)
        .raw(",\"shape_rule\":")
        .str(&c.rule);
    o.raw(",\"rho\":").opt(c.rho).raw(",\"max\":").opt(c.max);
    o.raw(",\"max_at\":").opt(max_x);
    o.raw(",\"first_frac\":")
        .opt(c.first_frac)
        .raw(",\"last_frac\":")
        .opt(c.last_frac);
    o.raw(",\"max_min_ratio\":")
        .opt(c.max_min_ratio)
        .raw(",\"fold_per_step\":")
        .opt(c.fold_per_step);
    o.raw("}");
    o.0
}

/// The profile of the answers `ins` (file order) with the roles, series and times of `samples`.
pub fn profile(ins: &[In], samples: &[Sample], ask: &Ask) -> Done {
    let mut warnings = Vec::new();
    // series in the order of their first file
    let mut groups: Vec<((&str, &str), Vec<Point>)> = Vec::new();
    for (i, (x, found)) in ins.iter().zip(match_files(ins, samples)).enumerate() {
        let s = match found {
            Found::One(s) => s,
            Found::None => {
                warnings.push(warn("warn.raw.profile.notInSamples", x.file));
                continue;
            }
            Found::Many => {
                warnings.push(warn("warn.raw.profile.sameName", x.file));
                continue;
            }
        };
        let g = group_of(s);
        match groups.iter_mut().find(|(k, _)| *k == g) {
            Some((_, v)) => v.push(Point { i, s }),
            None => groups.push((g, vec![Point { i, s }])),
        }
    }
    let (mut rows, mut series) = (Vec::new(), Vec::new());
    for (g, v) in groups {
        series.push(series_json(ins, g, v, ask, &mut rows));
    }
    let mut o = Out::default();
    o.raw("\"quantity\":")
        .str(if ask.area { "area" } else { "height" });
    o.raw(",\"shape_set\":").raw(&ask.json());
    o.raw(",\"rows\":[")
        .raw(&rows.join(","))
        .raw("],\"series\":[")
        .raw(&series.join(","))
        .raw("]");
    Done {
        body: o.0,
        warnings,
    }
}

/// The site and app entry: `answers` = `[{"file", "answer", "sha256"?}]` with each `answer` the `/api/rawxic` text of one sample (one mass), `samples` a
/// `samples/1` text, `query` the `Ask` keys; the `raw-profile/1` document without the CLI's `query`, `files` and `provenance`. `figure=1` is checked
/// here and drawn by `route_text` (app) or by `figure_text` (site).
pub fn route_json(answers: &str, samples: &str, query: &str) -> Result<String> {
    let ask = Ask::of(&Query::parse(query))?;
    let cs = crate::samples::from_json(samples.as_bytes())?;
    let doc = parse(answers.as_bytes()).map_err(|_| bad("answers", "not JSON"))?;
    let mut ins = Vec::new();
    for a in doc.arr() {
        let file = a
            .get("file")
            .and_then(|f| f.str())
            .ok_or_else(|| bad("answers", "an entry without file"))?;
        let ans = a.get("answer").ok_or_else(|| bad("answers", file))?;
        match ans.get("rows").map(|r| r.arr()) {
            Some([row]) => ins.push(In {
                file,
                sha256: a.get("sha256").and_then(|h| h.str()),
                members: ans,
                row,
            }),
            _ => return Err(Error::new("err.raw.profile.oneMass").with("file", file)),
        }
    }
    let d = profile(&ins, &cs, &ask);
    Ok(format!(
        "{{\"schema\":\"{SCHEMA}\",{},\"warnings\":[{}]}}",
        d.body,
        d.warnings.join(",")
    ))
}

/// The app entry (op `rawprofile`): `route_json`, and with `figure=1` the SVG of its document instead.
pub fn route_text(answers: &str, samples: &str, query: &str) -> Result<String> {
    let doc = route_json(answers, samples, query)?;
    if Ask::of(&Query::parse(query))?.figure {
        return crate::rawprofile_fig::figure_text(&doc);
    }
    Ok(doc)
}

#[cfg(test)]
#[path = "rawprofile_tests.rs"]
mod tests;
