//! `/api/injections` (`spectrum injections`): the plugs of a flow injection run. A sample injected in a stream with no column gives a plug of a few seconds on
//! the signal of the stream, which has ions of its own: the spectrum to read is the mean of the plug minus the mean of the stream before it. A syringe
//! gives a steady signal and has no plug: the list is empty then, and the whole run is the sample.

use crate::error::{Error, Result};
use crate::idxread::ReadAt;
use crate::json::{round, Out};
use crate::routes::{Query, Routes};
use crate::tracestat::{median_of, percentile};

/// Fewer scans than this cannot tell a plug from the stream.
const MIN_SCANS: usize = 10;
/// Scans of a plug above its half height, and of a background.
const MIN_PLUG: usize = 3;
/// A plug rises this many times the noise over the stream, and by this share of it: a syringe that sprays unevenly does neither.
const MIN_SN: f64 = 10.0;
const MIN_RISE: f64 = 0.5;
/// The smallest plug kept, as a share of the highest one.
const MIN_SHARE: f64 = 0.1;
/// Where a plug begins and ends, as a share of its height.
const FOOT: f64 = 0.1;
/// Two plugs are apart when the signal between them falls under this share of the lower one.
const VALLEY: f64 = 0.5;

/// One injection; the times are minutes.
#[derive(Debug, Clone, PartialEq)]
pub(super) struct Plug {
    pub(super) apex: f64,
    pub(super) height: f64,
    /// Above a tenth of the height: the whole plug with its tail.
    pub(super) span: (f64, f64),
    /// Above half the height: the scans to average.
    pub(super) window: (f64, f64),
    pub(super) scans: usize,
    /// The stream before the plug, or after it when nothing comes before.
    pub(super) background: Option<(f64, f64)>,
}

/// The median of each point and its two neighbours: a single scan is no plug.
fn smooth(y: &[f64]) -> Vec<f64> {
    (0..y.len())
        .map(|i| {
            let (a, b) = (y[i.saturating_sub(1)], y[(i + 1).min(y.len() - 1)]);
            a.min(b).max(a.max(b).min(y[i]))
        })
        .collect()
}

/// The plugs of a trace in order of time, and the level of the stream.
pub(super) fn plugs(rt: &[f64], y: &[f64]) -> (Vec<Plug>, f64) {
    if y.len() < MIN_SCANS {
        return (Vec::new(), 0.0);
    }
    let s = smooth(y);
    let base = percentile(&s, 10.0);
    let top = s.iter().fold(0.0f64, |a, b| a.max(*b)) - base;
    // the noise of the stream: the spray of a plug is not in it. The median step of a normal noise is 0.954 of its standard deviation
    let steps: Vec<f64> = (1..y.len())
        .filter(|&i| s[i].max(s[i - 1]) <= base + 0.5 * top)
        .map(|i| (y[i] - y[i - 1]).abs())
        .collect();
    let noise = if steps.is_empty() {
        0.0
    } else {
        median_of(&steps) / 0.954
    };
    if top <= MIN_SN * noise || top <= MIN_RISE * base {
        return (Vec::new(), base);
    }
    let least = (MIN_SHARE * top).max(MIN_SN * noise).max(MIN_RISE * base);
    let net = |i: usize| s[i] - base;
    let mut found = Vec::new();
    for (a, b) in tops(&s, base, least) {
        let apex = (a..=b).fold(a, |m, i| if s[i] > s[m] { i } else { m });
        let reach = |share: f64| {
            let level = share * net(apex);
            let from = (a..=apex).rev().take_while(|&i| net(i) >= level).last();
            let to = (apex..=b).take_while(|&i| net(i) >= level).last();
            (from.unwrap_or(apex), to.unwrap_or(apex))
        };
        let (half, foot) = (reach(0.5), reach(FOOT));
        if half.1 - half.0 + 1 >= MIN_PLUG {
            found.push((apex, half, foot));
        }
    }
    let plug = |k: usize, &(apex, half, foot): &(usize, (usize, usize), (usize, usize))| {
        let after = |k: usize| found.get(k).map_or(s.len(), |p| p.2 .0);
        let before = k.checked_sub(1).map_or(0, |p| found[p].2 .1 + 1);
        // no more of the stream than twice the plug, the nearest part before it, the farthest from its tail after it
        let most = 2 * (half.1 - half.0 + 1);
        let stretch =
            |from: usize, to: usize| (to >= from + MIN_PLUG).then(|| (rt[from], rt[to - 1]));
        let gap = foot.0.saturating_sub(1);
        Plug {
            apex: rt[apex],
            height: net(apex),
            span: (rt[foot.0], rt[foot.1]),
            window: (rt[half.0], rt[half.1]),
            scans: half.1 - half.0 + 1,
            background: stretch(before.max(gap.saturating_sub(most)), gap).or_else(|| {
                let end = after(k + 1);
                stretch((foot.1 + 2).max(end.saturating_sub(most)), end)
            }),
        }
    };
    (
        found.iter().enumerate().map(|(k, p)| plug(k, p)).collect(),
        base,
    )
}

/// The stretches that hold one plug each: the runs above `least`, cut at the lowest point between two tops that are far enough apart in height from it.
fn tops(s: &[f64], base: f64, least: f64) -> Vec<(usize, usize)> {
    let mut out: Vec<(usize, usize)> = Vec::new();
    // the start of the plug, its highest point so far, the lowest point after it
    let mut now: Option<(usize, usize, usize)> = None;
    let mut free = 0;
    for i in 0..s.len() {
        let v = s[i] - base;
        now = match now {
            None if v >= least => Some((free, i, i)),
            None => None,
            Some((from, top, low)) => {
                let (high, floor) = (s[top] - base, s[low] - base);
                if v > high && floor > VALLEY * high {
                    Some((from, i, i))
                } else if floor <= VALLEY * high.min(v) && v >= least {
                    out.push((from, low));
                    free = low;
                    Some((low, i, i))
                } else if s[i] < s[low] {
                    Some((from, top, i))
                } else {
                    now
                }
            }
        };
    }
    if let Some((from, ..)) = now {
        out.push((from, s.len() - 1));
    }
    out
}

impl<R: ReadAt> Routes<R> {
    /// `/api/injections?[level=N][&precursor=P]`: the plugs of the total ion current of the level.
    pub fn injections_route(&mut self, q: &Query) -> Result<Option<String>> {
        let level = q.level();
        let (found, base) = self.injections_of(level, q.num("precursor")?)?;
        let pair = |o: &mut Out, k: &str, p: Option<(f64, f64)>| {
            o.raw(",\"").raw(k).raw("\":");
            match p {
                Some((a, b)) => o
                    .raw("[")
                    .num(round(a, 4))
                    .raw(",")
                    .num(round(b, 4))
                    .raw("]"),
                None => o.raw("null"),
            };
        };
        let mut o = Out::default();
        o.raw("{\"ms_level\":").int(i64::from(level));
        o.raw(",\"base\":").num(round(base, 1));
        o.raw(",\"injections\":[");
        for (i, p) in found.iter().enumerate() {
            o.raw(if i > 0 { ",{\"n\":" } else { "{\"n\":" })
                .int(i as i64 + 1);
            o.raw(",\"apex\":").num(round(p.apex, 4));
            o.raw(",\"height\":").num(round(p.height, 1));
            pair(&mut o, "span", Some(p.span));
            pair(&mut o, "window", Some(p.window));
            o.raw(",\"scans\":").int(p.scans as i64);
            pair(&mut o, "background", p.background);
            o.raw("}");
        }
        Ok(Some(o.raw("]}").0.clone()))
    }

    pub(super) fn injections_of(
        &mut self,
        level: u8,
        precursor: Option<f64>,
    ) -> Result<(Vec<Plug>, f64)> {
        let (rt, y) = self.level_trace(level, precursor)?;
        if rt.is_empty() {
            let id = format!("at MS level {level}");
            return Err(Error::new("err.scan.unknown").with("id", id));
        }
        Ok(plugs(&rt, &y))
    }
}

#[cfg(test)]
#[path = "injections_tests.rs"]
mod tests;
