//! A `.scn`: the collectors while the high voltage or the magnet moves, or against the clock.

use super::cups::{labels, Cup, Label};
use super::flow::{all_points, Points};
use super::parts::{class, f32_at, texts};

pub struct Scan {
    pub points: Points,
    /// `Clock`, `High Voltage`, `MagnetCurrent`.
    pub against: String,
    /// `sec`, `KV`, `Steps`.
    pub unit: String,
    /// The abscissa of each point, in `unit`.
    pub x: Vec<f64>,
    /// The collector of each trace, or only its number.
    pub cups: Vec<Option<Result<Cup, u32>>>,
}

impl Scan {
    pub fn is_time(&self) -> bool {
        self.against == "Clock"
    }
}

pub fn read(b: &[u8]) -> Option<Scan> {
    let points = all_points(b, 0).into_iter().next()?;
    let (from, n) = (points.end.min(b.len()), points.table.rows.y.len());
    let near = (from + 4_000).min(b.len());
    // a font, then the names of the two axes
    let axis = |t: &String| ["Clock", "High Voltage", "MagnetCurrent"].contains(&t.as_str());
    let mut names = texts(b, from, near).map(|t| t.0);
    let against = names.find(axis).unwrap_or_default();
    let cups = match labels(b, from, near, n) {
        Some(v) => (v.into_iter())
            .map(|l| match l {
                Label::Mass(c) => Some(Ok(c)),
                Label::Number(k) => Some(Err(k)),
            })
            .collect(),
        None => vec![None; n],
    };
    let units = ["KV", "Steps", "sec", "V", "A"];
    let unit = texts(b, from, b.len())
        .map(|t| t.0)
        .find(|t| units.contains(&t.as_str()));
    let steps = &points.table.rows.x;
    let range = class(b, "CPlotRange", from).and_then(|p| {
        let (lo, hi) = (f32_at(b, p)?, f32_at(b, p + 4)?);
        (lo.is_finite() && hi > lo).then_some((f64::from(lo), f64::from(hi)))
    });
    let (first, last) = steps
        .iter()
        .fold((f64::MAX, f64::MIN), |(a, z), &x| (a.min(x), z.max(x)));
    let whole = steps.len() == points.table.declared;
    let mut unit = unit.unwrap_or_default();
    let x = match against.as_str() {
        "Clock" => steps.iter().map(|s| s / 1_000.0).collect(),
        // the voltage is written as steps; the range of the plot is the one of the points
        "High Voltage" => match range.filter(|_| whole && last > first) {
            Some((lo, hi)) => {
                let k = (hi - lo) / (last - first);
                steps.iter().map(|s| lo + (s - first) * k).collect()
            }
            None => {
                unit = "Steps".into();
                steps.clone()
            }
        },
        _ => steps.clone(),
    };
    Some(Scan {
        against,
        unit,
        x,
        cups,
        points,
    })
}
