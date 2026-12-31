//! LC method extraction (`VendorAppMethod` XML for Shimadzu and Waters Acquity, plus binary `LCPumpStep` streams) for `methodinfo.rs`.

use super::{f32_at, find, round, GPoint, Lc, Pda, Src};
use crate::ole::Ole;
use crate::xmltree::{self, El};

// The helpers below are called many times in code that runs once per file: one copy each keeps the .wasm small (wasm-caps-log.md).
#[inline(never)]
pub(super) fn num(x: &str) -> Option<f64> {
    x.trim().parse().ok()
}

type Cat = (
    String,
    Vec<(String, (String, String))>,
    Vec<(String, Vec<Vec<String>>)>,
);

/// The trimmed text of the child `name`, empty when there is none.
#[inline(never)]
fn text(e: &El, name: &str) -> String {
    e.findtext(name).unwrap_or("").trim().to_string()
}

/// The last category called `title`.
#[inline(never)]
fn cat<'a>(cats: &'a [Cat], title: &str) -> Option<&'a Cat> {
    cats.iter().rev().find(|c| c.0 == title)
}

/// The value of the last parameter `name` of the category `title`, empty when there is none.
#[inline(never)]
fn par<'a>(cats: &'a [Cat], title: &str, name: &str) -> &'a str {
    cat(cats, title)
        .and_then(|c| c.1.iter().rev().find(|p| p.0 == name))
        .map(|p| p.1 .0.as_str())
        .unwrap_or("")
}

fn cats(root: &El) -> Vec<Cat> {
    let mut all = Vec::new();
    root.iter("Category", &mut all);
    all.into_iter()
        .map(|c| {
            let title = text(c, "Title");
            let par = c
                .findall("Parameter")
                .map(|p| (text(p, "Name"), (text(p, "Value"), text(p, "Unit"))))
                .collect();
            let tabs = c
                .findall("Table")
                .map(|t| {
                    let rows: Vec<Vec<String>> = t
                        .findall("row")
                        .chain(t.findall("Row"))
                        .map(|r| {
                            (1..=8)
                                .filter_map(|i| {
                                    r.find(&format!("Field{i}"))
                                        .map(|f| f.text.trim().to_string())
                                })
                                .collect()
                        })
                        .collect();
                    (
                        text(t, "Name"),
                        rows.into_iter().filter(|r| !r.is_empty()).collect(),
                    )
                })
                .collect();
            (title, par, tabs)
        })
        .collect()
}

/// Extracts a Waters Acquity gradient table (`ACQUITY BSM Method` -> `Gradient Table`) when present in `cats`.
fn acquity_lc(cats: &[Cat]) -> Option<Lc> {
    let cat = |title: &str| cat(cats, title);
    let par = |title: &str, name: &str| par(cats, title, name);
    let gt = cat("ACQUITY BSM Method")?
        .2
        .iter()
        .rev()
        .find(|t| t.0 == "Gradient Table")?;
    let mut grad = Vec::new();
    for r in gt.1.iter().skip(1) {
        if r.len() < 4 {
            continue;
        }
        let t = if r[0].eq_ignore_ascii_case("initial") {
            Some(0.0)
        } else {
            num(&r[0])
        };
        let Some(t) = t else { continue };
        grad.push(GPoint {
            t,
            b: num(&r[3]),
            flow: num(&r[1]),
        });
    }
    if grad.is_empty() {
        return None;
    }
    let flow = grad.first().and_then(|g| g.flow);
    let b0 = grad.first().and_then(|g| g.b);
    let run_time = grad.last().map(|g| g.t).filter(|&t| t > 0.0);
    let oven = num(par("ACQUITY SM Method", "Target Column Temperature"));
    Some(Lc {
        gradient: grad,
        flow,
        b0,
        run_time,
        pda: Pda::default(),
        channels: Vec::new(),
        oven,
        src: vec![
            ("gradient", Src::read("VendorAppMethod/ACQUITY BSM Method/Gradient Table (time, flow and %B of each row)")),
            ("run_time", Src::inferred("time of the last row of the Gradient Table")),
            ("flow", Src::read("VendorAppMethod/ACQUITY BSM Method/Gradient Table (flow of the first row)")),
        ]
        .into_iter()
        .chain(oven.map(|_| ("oven", Src::read("VendorAppMethod/ACQUITY SM Method/Target Column Temperature"))))
        .collect(),
    })
}

/// Fallback binary LC pump program from `DeviceMethod1/LCPumpStepK/LCPumpStep` (90-byte records).
fn binary_pump_steps(ole: &Ole, base: &str) -> Option<Lc> {
    let mut grad = Vec::new();
    for k in 0..64 {
        let Some(b) = ole.read(&format!("{base}DeviceMethod1/LCPumpStep{k}/LCPumpStep")) else {
            break;
        };
        if b.len() < 74 {
            continue;
        }
        let (Some(t), Some(flow_ul), Some(pct_b)) =
            (f32_at(&b, 54), f32_at(&b, 58), f32_at(&b, 70))
        else {
            continue;
        };
        grad.push(GPoint {
            t: round(t, 3),
            b: Some(round(pct_b, 2)),
            flow: Some(round(flow_ul / 1000.0, 4)),
        });
    }
    if grad.is_empty() {
        return None;
    }
    let flow = grad.first().and_then(|g| g.flow);
    let b0 = grad.first().and_then(|g| g.b);
    let run_time = grad.last().map(|g| g.t).filter(|&t| t > 0.0);
    Some(Lc {
        gradient: grad,
        flow,
        b0,
        run_time,
        pda: Pda::default(),
        channels: Vec::new(),
        oven: None,
        src: vec![
            ("gradient", Src::read("DeviceMethod1/LCPumpStepK/LCPumpStep (time f32 at byte 54, flow f32 at 58, %B f32 at 70 of each step)")),
            ("run_time", Src::inferred("time of the last pump step")),
            ("flow", Src::read("DeviceMethod1/LCPumpStep0/LCPumpStep (flow of the first step)")),
        ],
    })
}

/// LC method (pump gradient, flow, PDA, oven) from `DeviceMethod1/VendorAppMethod` (Shimadzu or Waters Acquity XML), Analyst's own Shimadzu driver, or binary `LCPumpStep`.
pub(super) fn lc(ole: &Ole, base: &str) -> Option<Lc> {
    let Some(raw) = ole.read(&format!("{base}DeviceMethod1/VendorAppMethod")) else {
        return super::shimadzu_driver::read(ole, base).or_else(|| binary_pump_steps(ole, base));
    };
    let a = find(&raw, 0, raw.len(), b"<SCIEX_ANALYST_ACQUISITION_METHOD")?;
    let end = b"</SCIEX_ANALYST_ACQUISITION_METHOD>";
    let b = find(&raw, 0, raw.len(), end)?;
    let root = xmltree::parse(&String::from_utf8_lossy(raw.get(a..b + end.len())?))?;
    let cats = cats(&root);
    acquity_lc(&cats).or_else(|| shimadzu_lc(&cats))
}

/// The pump program of a Shimadzu Time Program: the point at 0 min from the Pumps category, then one point per B.Conc / T.Flow event (events at the same time merge), and the Stop event.
pub(super) fn pump_program(
    events: Vec<(f64, String, Option<f64>)>,
    flow0: Option<f64>,
    b0: Option<f64>,
) -> (Vec<GPoint>, Option<f64>) {
    let (mut grad, mut flow, mut bconc, mut stop) = (Vec::new(), flow0, b0, None);
    if b0.is_some() {
        grad.push(GPoint {
            t: 0.0,
            b: b0,
            flow,
        });
    }
    for (t, name, val) in events {
        match (name.as_str(), val) {
            ("Pump B Conc." | "B.Conc", Some(v)) => bconc = Some(v),
            ("Total Flow" | "T.Flow", Some(v)) => flow = Some(v),
            ("Stop", _) => {
                stop = Some(t);
                continue;
            }
            _ => continue,
        }
        match grad.last_mut() {
            Some(l) if l.t == t => {
                l.b = bconc;
                l.flow = flow;
            }
            _ => grad.push(GPoint { t, b: bconc, flow }),
        }
    }
    (grad, stop)
}

/// Where each value of a Shimadzu/Analyst XML method was read: `has` = (flow, oven, PDA start) found.
fn shimadzu_sources(
    stop: bool,
    run_pda: bool,
    has: (bool, bool, bool),
) -> Vec<(&'static str, Src)> {
    let mut src = vec![(
        "gradient",
        Src::read("VendorAppMethod/System Controller/Time Program (events B.Conc and T.Flow) with Pumps/B Concentration and Total Flow as the point at 0 min"),
    )];
    if stop {
        src.push((
            "run_time",
            Src::read("VendorAppMethod/System Controller/Time Program (the Stop event)"),
        ));
    } else if run_pda {
        src.push((
            "run_time",
            Src::read("VendorAppMethod/PDA Detector/Run Time"),
        ));
    }
    if has.0 {
        src.push(("flow", Src::read("VendorAppMethod/Pumps/Total Flow")));
    }
    if has.1 {
        src.push(("oven", Src::read("VendorAppMethod/Oven/Temperature")));
    }
    if has.2 {
        src.push(("pda", Src::read("VendorAppMethod/PDA Detector (Start WL, Stop WL, Wave Step, Sampling Frequency, Lamp, Cell Temperature, Slit Width)")));
    }
    src
}

fn shimadzu_lc(cats: &[Cat]) -> Option<Lc> {
    let cat = |title: &str| cat(cats, title);
    let par = |title: &str, name: &str| par(cats, title, name);
    let (flow0, b0) = (
        num(par("Pumps", "Total Flow")),
        num(par("Pumps", "B Concentration")),
    );
    let tp = cat("System Controller")
        .and_then(|c| c.2.iter().rev().find(|t| t.0 == "Time Program"))
        .map(|t| t.1.iter().skip(1).cloned().collect::<Vec<_>>())
        .unwrap_or_default();
    let mut events: Vec<(f64, String, Option<f64>)> = tp
        .iter()
        .filter(|r| r.len() >= 5)
        .filter_map(|r| num(&r[0]).map(|t| (t, r[3].clone(), num(&r[4]))))
        .collect();
    crate::sortc::any_by(&mut events, |a, b| a.0.total_cmp(&b.0));
    let (grad, stop) = pump_program(events, flow0, b0);
    let pv = |k: &str| par("PDA Detector", k);
    let channels = cat("PDA Detector")
        .and_then(|c| c.2.iter().rev().find(|t| t.0 == "DA Channel Array"))
        .map(|t| {
            t.1.iter()
                .skip(1)
                .filter(|r| r.len() >= 2)
                .filter_map(|r| num(&r[0]).map(|w| (w, num(&r[1]))))
                .collect()
        })
        .unwrap_or_default();
    let run_pda = num(pv("Run Time"));
    // the frame alone: Analyst writes it also for the modules whose method it does not hold
    if cats.is_empty() {
        return None;
    }
    let oven = num(par("Oven", "Temperature"));
    let pda_start = num(pv("Start WL"));
    let src = shimadzu_sources(
        stop.is_some(),
        run_pda.is_some(),
        (flow0.is_some(), oven.is_some(), pda_start.is_some()),
    );
    Some(Lc {
        gradient: grad,
        flow: flow0,
        b0,
        run_time: stop.or(run_pda),
        pda: Pda {
            start: pda_start,
            stop: num(pv("Stop WL")),
            step: num(pv("Wave Step")),
            freq: num(pv("Sampling Frequency")),
            lamp: pv("Lamp").to_string(),
            cell: num(pv("Cell Temperature")),
            slit: num(pv("Slit Width")),
        },
        channels,
        oven,
        src,
    })
}
