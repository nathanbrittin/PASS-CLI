//! The answer of the peptide panel, written: `peptide-panel/1` and its CSV.

use super::super::{
    ChannelResult, Group, GroupFlag, GroupResult, IonFlag, Measured, Peak, Range, State,
};
use super::{count, whole_area, Calibrated, Run, Session};
use crate::csv_out::csv_cell;
use crate::json::{round, Out};

/// Six significant digits: the rest is noise.
fn sig(v: f64) -> f64 {
    format!("{v:.5e}").parse().unwrap_or(v)
}

fn list<T>(o: &mut Out, items: impl IntoIterator<Item = T>, mut one: impl FnMut(&mut Out, T)) {
    o.raw("[");
    for (i, item) in items.into_iter().enumerate() {
        if i > 0 {
            o.raw(",");
        }
        one(o, item);
    }
    o.raw("]");
}

/// `item` or `null`.
fn maybe<T>(o: &mut Out, item: Option<T>, one: impl FnOnce(&mut Out, T)) {
    match item {
        Some(v) => one(o, v),
        None => {
            o.raw("null");
        }
    }
}

fn state(s: State) -> &'static str {
    match s {
        State::Detected => "detected",
        State::Low => "low",
        State::NotMeasured => "not_measured",
    }
}

fn ion_flag(f: IonFlag) -> &'static str {
    match f {
        IonFlag::ShareHigh => "share_high",
        IonFlag::ShareLow => "share_low",
        IonFlag::ShareUnclear => "share_unclear",
        IonFlag::Missing => "missing",
        IonFlag::Shape => "shape",
        IonFlag::Shifted => "shifted",
    }
}

fn group_flag(f: GroupFlag) -> &'static str {
    match f {
        GroupFlag::NotInRun => "not_in_run",
        GroupFlag::NoPeak => "no_peak",
        GroupFlag::WindowCut => "window_cut",
        GroupFlag::PeakCut => "peak_cut",
        GroupFlag::FewPoints => "few_points",
        GroupFlag::SecondPeak => "second_peak",
        GroupFlag::NoStandard => "no_standard",
        GroupFlag::StandardLow => "standard_low",
        GroupFlag::SeveralTraces => "several_traces",
    }
}

/// An amount and where it is in the calibrated range.
struct Amount {
    value: f64,
    range: Option<&'static str>,
}

/// The amount of a version in a run (`level`: the known one of a calibration run): read on the curve, or from the amount of the standard.
fn amount(
    g: &Group,
    r: &GroupResult,
    channel: usize,
    curve: Option<&Calibrated>,
    level: Option<f64>,
) -> Option<Amount> {
    let Some(c) = curve else {
        let value = r.channels[channel].ratio?.amount?;
        return Some(Amount { value, range: None });
    };
    let read = c.curve.as_ref().ok()?;
    let got = read.read(Session::response(g, r, channel)?)?;
    Some(Amount {
        value: got.amount,
        range: Some(match got.range {
            // a standard read a little over its own amount is not outside the calibration it made
            _ if level.is_some_and(|x| (read.lo..=read.hi).contains(&x)) => "inside",
            Range::Inside => "inside",
            Range::Below => "below",
            Range::Above => "above",
        }),
    })
}

fn curve_json(o: &mut Out, c: &Calibrated, response: &str) {
    o.raw("{\"response\":").str(response);
    match &c.curve {
        Ok(k) => {
            o.raw(",\"a\":").num(sig(k.fit.a));
            o.raw(",\"b\":").num(sig(k.fit.b));
            o.raw(",\"c\":").num(sig(k.fit.c));
            o.raw(",\"r2\":").opt(k.fit.r2.map(sig));
            o.raw(",\"points\":").int(count(k.fit.n));
            o.raw(",\"from\":").num(k.lo).raw(",\"to\":").num(k.hi);
        }
        Err(key) => {
            o.raw(",\"error\":").str(key);
        }
    }
    o.raw(",\"left_out\":").int(count(c.left_out)).raw("}");
}

fn peptide_json(o: &mut Out, g: &Group, curves: &[Option<Calibrated>]) {
    o.raw("{\"charge\":").int(i64::from(g.charge));
    o.raw(",\"rt\":")
        .opt(g.rt)
        .raw(",\"window\":")
        .opt(g.window);
    o.raw(",\"ions\":");
    list(o, &g.ions, |o, i| {
        o.str(i);
    });
    let response = if g.standard().is_some() {
        "ratio"
    } else {
        "area"
    };
    o.raw(",\"versions\":");
    list(
        o,
        g.channels.iter().zip(curves).enumerate(),
        |o, (k, (c, curve))| {
            o.raw("{\"peptide\":").str(&c.peptide);
            o.raw(",\"mz\":").num(round(c.mz, 6));
            o.raw(",\"standard\":").raw(if g.standard() == Some(k) {
                "true"
            } else {
                "false"
            });
            o.raw(",\"amount\":").opt(c.amount).raw(",\"transitions\":");
            list(o, &c.transitions, |o, t| {
                maybe(o, t.as_ref(), |o, t| {
                    o.raw("{\"mz\":").num(round(t.mz, 6));
                    o.raw(",\"q1\":").num(round(t.q1, 6));
                    o.raw(",\"q3\":").num(round(t.q3, 6));
                    o.raw(",\"quantifier\":")
                        .raw(if t.quantifier { "true}" } else { "false}" });
                });
            });
            o.raw(",\"curve\":");
            maybe(o, curve.as_ref(), |o, c| curve_json(o, c, response));
            o.raw("}");
        },
    );
    o.raw("}");
}

fn measured_json(o: &mut Out, m: &Measured) {
    o.raw("{\"state\":").str(state(m.state));
    let known = Some(m).filter(|m| m.state != State::NotMeasured);
    let numbers = [
        ("area", known.map(|m| sig(m.area))),
        ("height", known.map(|m| sig(m.height))),
        ("sn", known.map(|m| sig(m.sn))),
        ("counted", known.and_then(Measured::counted).map(f64::round)),
        ("rt", known.map(|m| round(m.rt, 4))),
        ("r", m.r.map(|r| round(r, 4))),
        ("deviation", m.deviation.map(|d| round(d, 4))),
    ];
    for (name, v) in numbers {
        o.raw(",").str(name).raw(":").opt(v);
    }
    o.raw(",\"points\":")
        .int(count(m.points))
        .raw(",\"flags\":");
    list(o, &m.flags, |o, f| {
        o.str(ion_flag(*f));
    });
    o.raw("}");
}

fn version_json(o: &mut Out, g: &Group, c: &ChannelResult, a: Option<Amount>) {
    o.raw("{\"area\":").opt(whole_area(g, c).map(sig));
    o.raw(",\"ratio\":").opt(c.ratio.map(|r| sig(r.value)));
    o.raw(",\"ratio_clean\":")
        .opt(c.ratio.and_then(|r| r.clean).map(sig));
    o.raw(",\"ions_used\":")
        .int(c.ratio.map_or(0, |r| count(r.ions)));
    o.raw(",\"amount\":").opt(a.as_ref().map(|a| sig(a.value)));
    o.raw(",\"range\":");
    maybe(o, a.and_then(|a| a.range), |o, r| {
        o.str(r);
    });
    o.raw(",\"ions\":");
    list(o, &c.ions, |o, m| maybe(o, m.as_ref(), measured_json));
    o.raw("}");
}

impl Session {
    fn run_json(&self, o: &mut Out, r: &Run, curves: &[Vec<Option<Calibrated>>]) {
        o.raw("{\"file\":").str(&r.file);
        o.raw(",\"kind\":").str(r.kind);
        let level = self.level(&r.file);
        o.raw(",\"standard_amount\":").opt(level);
        o.raw(",\"peptides\":");
        let groups = self.panel.groups.iter().zip(&r.groups).zip(curves);
        list(o, groups, |o, ((g, r), curves)| {
            let time = |f: fn(&Peak) -> f64| r.peak.as_ref().map(|p| round(f(p), 4));
            o.raw("{\"rt\":").opt(time(|p| p.rt));
            o.raw(",\"from\":").opt(time(|p| p.lo));
            o.raw(",\"to\":").opt(time(|p| p.hi)).raw(",\"flags\":");
            list(o, &r.flags, |o, f| {
                o.str(group_flag(*f));
            });
            o.raw(",\"versions\":");
            list(
                o,
                r.channels.iter().zip(curves).enumerate(),
                |o, (k, (c, curve))| {
                    version_json(o, g, c, amount(g, r, k, curve.as_ref(), level));
                },
            );
            o.raw("}");
        });
        o.raw("}");
    }

    /// `peptide-panel/1`.
    pub(super) fn json(&self, curves: &[Vec<Option<Calibrated>>]) -> String {
        let mut o = Out::default();
        o.raw("{\"schema\":\"peptide-panel/1\",\"model\":");
        o.str(crate::peptide::MODEL).raw(",\"params\":");
        self.asked.json(&mut o);
        o.raw(",\"peptides\":");
        list(&mut o, self.panel.groups.iter().zip(curves), |o, (g, c)| {
            peptide_json(o, g, c);
        });
        // a standard of the list that no file is: a wrong name would silently take a point off every curve
        let found: Vec<usize> = (self.runs.iter())
            .filter_map(|r| self.row(&r.file))
            .collect();
        let absent = (self.levels.iter().enumerate()).filter(|(k, _)| !found.contains(k));
        o.raw(",\"standards_not_found\":");
        list(&mut o, absent, |o, (_, (f, _))| {
            o.str(f);
        });
        o.raw(",\"runs\":");
        list(&mut o, &self.runs, |o, r| self.run_json(o, r, curves));
        o.raw("}");
        o.0
    }

    /// One row for each transition of each run.
    pub(super) fn rows(&self, curves: &[Vec<Option<Calibrated>>]) -> String {
        let mut out = format!("{COLUMNS}\n");
        for run in &self.runs {
            let level = self.level(&run.file);
            for ((g, r), curves) in self.panel.groups.iter().zip(&run.groups).zip(curves) {
                for (c, (ch, got)) in g.channels.iter().zip(&r.channels).enumerate() {
                    let tail = version_cells(r, got, amount(g, r, c, curves[c].as_ref(), level));
                    for ((ion, t), m) in g.ions.iter().zip(&ch.transitions).zip(&got.ions) {
                        let (Some(t), Some(m)) = (t, m) else {
                            continue;
                        };
                        let head = [
                            csv_cell(&run.file, ','),
                            csv_cell(&ch.peptide, ','),
                            g.charge.to_string(),
                            csv_cell(ion, ','),
                            if t.quantifier { "1" } else { "" }.to_string(),
                        ]
                        .join(",");
                        out.push_str(&format!("{head},{},{tail}\n", ion_cells(m)));
                    }
                }
            }
        }
        out
    }
}

const COLUMNS: &str = "file,peptide,charge,ion,quantifier,state,area,height,sn,counted,rt,points,r,deviation,ion_flags,from,to,peptide_flags,ratio,ratio_clean,amount,range";

fn cell(v: Option<f64>) -> String {
    v.map_or(String::new(), |v| v.to_string())
}

fn ion_cells(m: &Measured) -> String {
    let known = |v: f64| cell((m.state != State::NotMeasured).then_some(v));
    let flags: Vec<&str> = m.flags.iter().map(|f| ion_flag(*f)).collect();
    [
        state(m.state).to_string(),
        known(sig(m.area)),
        known(sig(m.height)),
        known(sig(m.sn)),
        cell(m.counted().map(f64::round)),
        known(round(m.rt, 4)),
        m.points.to_string(),
        cell(m.r.map(|r| round(r, 4))),
        cell(m.deviation.map(|d| round(d, 4))),
        flags.join(" "),
    ]
    .join(",")
}

fn version_cells(r: &GroupResult, c: &ChannelResult, a: Option<Amount>) -> String {
    let flags: Vec<&str> = r.flags.iter().map(|f| group_flag(*f)).collect();
    let peak = r.peak.as_ref();
    [
        cell(peak.map(|p| round(p.lo, 4))),
        cell(peak.map(|p| round(p.hi, 4))),
        flags.join(" "),
        cell(c.ratio.map(|x| sig(x.value))),
        cell(c.ratio.and_then(|x| x.clean).map(sig)),
        cell(a.as_ref().map(|a| sig(a.value))),
        a.and_then(|a| a.range).unwrap_or("").to_string(),
    ]
    .join(",")
}
