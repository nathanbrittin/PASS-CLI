//! `quant peptides` and `/api/peptide_panel`: the panel list, the runs and the answer (`peptide-panel/1` or CSV). The site, the app and the CLI go
//! through `Session`: it asks for the traces of the panel, takes those of each run and writes one answer.

mod out;

use super::measure::whole_area;
use super::{compare, measure, place, Curve, Group, GroupResult, Panel, Params, Shares};
use crate::calib::{Model, Weight};
use crate::error::{Error, Result};
use crate::json::{Out, Value};
use crate::reflist::{separator, split};
use crate::target_traces::{request, RunTraces};

fn bad(name: &str, value: impl ToString) -> Error {
    Error::new("err.request.badValue")
        .with("name", name)
        .with("value", value)
}

/// What is asked besides the panel, as written in the answer.
struct Asked {
    params: Params,
    /// Half the width a product ion is looked for in an MS2 scan, ppm.
    ppm: f64,
    weight: Weight,
    model: Model,
}

impl Default for Asked {
    fn default() -> Self {
        Asked {
            params: Params::default(),
            ppm: 10.0,
            weight: Weight::InvX,
            model: Model::Linear,
        }
    }
}

impl Asked {
    fn set(&mut self, name: &str, value: &str) -> Result<()> {
        let text = value.trim();
        let number = |low: f64, high: f64| {
            let v = text.parse().ok().filter(|v| (low..=high).contains(v));
            v.ok_or_else(|| bad(name, text))
        };
        let p = &mut self.params;
        match name {
            "mz_tol" => p.mz_tol = number(0.0001, 1.0)?,
            "min_sn" => p.min_sn = number(1.0, 1000.0)?,
            "min_r" => p.min_r = number(0.0, 1.0)?,
            "share_tol" => p.share_tol = number(0.01, 10.0)?,
            "min_points" => {
                let v = text.parse().ok().filter(|v| (3..=100).contains(v));
                p.min_points = v.ok_or_else(|| bad(name, text))?;
            }
            "ppm" => self.ppm = number(0.1, 2000.0)?,
            "weight" => self.weight = Weight::parse(text).ok_or_else(|| bad(name, text))?,
            "model" => {
                self.model = match text {
                    "linear" => Model::Linear,
                    "quadratic" => Model::Quadratic,
                    _ => return Err(bad(name, text)),
                }
            }
            _ => return Err(bad("set", name)),
        }
        Ok(())
    }

    fn json(&self, o: &mut Out) {
        let p = &self.params;
        let numbers = [
            ("mz_tol", p.mz_tol),
            ("min_sn", p.min_sn),
            ("min_r", p.min_r),
            ("share_tol", p.share_tol),
            ("ppm", self.ppm),
        ];
        o.raw("{");
        for (name, v) in numbers {
            o.str(name).raw(":").num(v).raw(",");
        }
        o.raw("\"min_points\":").int(count(p.min_points));
        o.raw(",\"weight\":").str(self.weight.name());
        o.raw(",\"model\":").str(match self.model {
            Model::Linear => "linear",
            Model::Quadratic => "quadratic",
        });
        o.raw("}");
    }
}

/// `file,amount` of each calibration standard. A first row whose amount is no number is the header.
fn levels(text: &str) -> Result<Vec<(String, f64)>> {
    let mut out: Vec<(String, f64)> = vec![];
    let text = crate::csv_safe::past_sep(text.trim_start_matches('\u{feff}'));
    let lines = crate::csv_safe::records(text)
        .map(|(n, l)| (n, l.trim_end_matches(['\r', '\n'])))
        .filter(|(_, l)| !l.trim().is_empty() && !l.trim_start().starts_with('#'));
    for (k, (line, l)) in lines.enumerate() {
        let wrong = || Error::new("err.peptidePanel.standards").with("row", line);
        let sep = separator(l);
        let cells = split(l, sep);
        let [file, amount, ..] = cells.as_slice() else {
            return Err(wrong());
        };
        // `;` or tab: the comma of a number is the decimal one
        let amount: std::result::Result<f64, _> = match sep {
            ',' => amount.parse(),
            _ => amount.replace(',', ".").parse(),
        };
        match amount {
            Ok(v) if (0.0..f64::INFINITY).contains(&v) => {
                if file.is_empty() || out.iter().any(|(f, _)| f == file) {
                    return Err(wrong());
                }
                out.push((file.clone(), v));
            }
            Err(_) if k == 0 => {}
            _ => return Err(wrong()),
        }
    }
    Ok(out)
}

struct Run {
    file: String,
    kind: &'static str,
    groups: Vec<GroupResult>,
}

/// What a version is calibrated on: its ratio to the standard, or its area when it has none.
struct Calibrated {
    curve: std::result::Result<Curve, &'static str>,
    left_out: usize,
}

pub struct Session {
    panel: Panel,
    asked: Asked,
    levels: Vec<(String, f64)>,
    csv: bool,
    runs: Vec<Run>,
}

impl Session {
    /// `{"panel", "standards"?, "set"?: {"min_sn": 5, ...}, "format"?: "json"|"csv"}`; the two lists are the texts of their CSV.
    pub fn new(body: &str) -> Result<Session> {
        let doc = crate::json::parse(body.as_bytes())?;
        let text = |k: &str| doc.get(k).and_then(Value::str);
        let mut asked = Asked::default();
        for (name, v) in doc.get("set").map(Value::entries).unwrap_or_default() {
            match (v.str(), v.f64()) {
                (Some(s), _) => asked.set(name, s)?,
                (None, Some(n)) => asked.set(name, &n.to_string())?,
                _ => return Err(bad(name, "")),
            }
        }
        Ok(Session {
            panel: Panel::parse(text("panel").unwrap_or(""))?,
            asked,
            levels: levels(text("standards").unwrap_or(""))?,
            csv: match text("format") {
                None | Some("json") => false,
                Some("csv") => true,
                Some(v) => return Err(bad("format", v)),
            },
            runs: vec![],
        })
    }

    /// What `target_traces::answer` needs to read the traces of a run.
    pub fn request(&self) -> String {
        request(&self.panel.targets(), self.asked.ppm)
    }

    /// Measures a run from the bytes of `target_traces::answer`. Its traces are not kept.
    pub fn add(&mut self, file: &str, traces: &[u8]) -> Result<()> {
        let run = RunTraces::unpack(traces)?;
        let kind = match run {
            RunTraces::Srm(_) => "srm",
            RunTraces::Prm(_) => "prm",
        };
        let (traces, places) = place(&self.panel, run, &self.asked.params);
        self.runs.push(Run {
            file: file.to_string(),
            kind,
            groups: measure(&self.panel, &traces, &places, &self.asked.params),
        });
        Ok(())
    }

    /// The row of the calibration standards a run is named by, with or without its extension.
    fn row(&self, file: &str) -> Option<usize> {
        let stem = file.rsplit_once('.').map_or(file, |(s, _)| s);
        let of = |name: &str| self.levels.iter().position(|(f, _)| f == name);
        of(file).or_else(|| of(stem))
    }

    fn level(&self, file: &str) -> Option<f64> {
        self.row(file).map(|k| self.levels[k].1)
    }

    fn response(g: &Group, r: &GroupResult, channel: usize) -> Option<f64> {
        match g.standard() {
            Some(s) if s == channel => None,
            Some(_) => r.channels[channel].ratio.map(|x| x.value),
            None => whole_area(g, &r.channels[channel]),
        }
    }

    /// The calibration of each version of a peptide; none without standards or for a labelled standard.
    fn curves(&self, k: usize) -> Vec<Option<Calibrated>> {
        let g = &self.panel.groups[k];
        let runs: Vec<(f64, &GroupResult)> = (self.runs.iter())
            .filter_map(|r| Some((self.level(&r.file)?, r.groups.get(k)?)))
            .collect();
        let one = |c: usize| {
            if self.levels.is_empty() || g.standard() == Some(c) {
                return None;
            }
            let points: Vec<(f64, f64)> = (runs.iter())
                .filter_map(|(x, r)| Some((*x, Self::response(g, r, c)?)))
                .collect();
            let curve = Curve::of(&points, self.asked.weight, self.asked.model);
            let used = curve.as_ref().map_or(0, |c| c.fit.n);
            Some(Calibrated {
                curve: curve.map_err(|e| e.key()),
                left_out: runs.len() - used,
            })
        };
        (0..g.channels.len()).map(one).collect()
    }

    /// The answer, in the format asked.
    pub fn answer(&mut self) -> String {
        let pure: Vec<&[GroupResult]> = (self.runs.iter())
            .filter(|r| self.level(&r.file).is_some_and(|x| x > 0.0))
            .map(|r| r.groups.as_slice())
            .collect();
        if !pure.is_empty() {
            let shares = Shares::of(&pure);
            for r in &mut self.runs {
                compare(&self.panel, &mut r.groups, &shares, &self.asked.params);
            }
        }
        let curves: Vec<Vec<Option<Calibrated>>> = (0..self.panel.groups.len())
            .map(|k| self.curves(k))
            .collect();
        if self.csv {
            self.rows(&curves)
        } else {
            self.json(&curves)
        }
    }
}

fn count(n: usize) -> i64 {
    i64::try_from(n).unwrap_or(i64::MAX)
}

#[cfg(test)]
#[path = "route/tests.rs"]
mod tests;
