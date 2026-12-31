//! One channel of a file as the manual-integration table reads it: the `Trace`, its group key across files and the channel's label.

use super::snr::Drifting;
use crate::json::Value;
use std::cell::OnceCell;
use std::collections::{HashMap, HashSet};

/// One channel of a file: its place in the file's list, Q1 / Q3 (absent when the reader gives none), name, times (min) and intensities. `dup`: how
/// many earlier channels of the file round to the same Q1 / Q3 and name, so that two transitions closer than 0.005 Da stay two channels.
pub(super) struct Trace {
    pub(super) pos: usize,
    pub(super) dup: usize,
    pub(super) q1: Option<f64>,
    pub(super) q3: Option<f64>,
    pub(super) name: String,
    /// +1 or -1, 0 when the file does not say.
    pub(super) pol: i8,
    /// `pol` when the files hold this channel in both polarities (`split_polarities`), else 0.
    pub(super) side: i8,
    /// Set by a page-supplied trace: the panel, the channel's own label, the unit of its area, the concentration of the sample and its unit.
    pub(super) panel: Option<String>,
    pub(super) label: Option<String>,
    pub(super) unit: String,
    pub(super) conc: Option<f64>,
    pub(super) conc_unit: String,
    pub(super) t: Vec<f64>,
    pub(super) y: Vec<f64>,
    /// What `manint_snr` reads off a trace with a unit, once.
    pub(super) drift: OnceCell<Drifting>,
}

/// The group of a channel across files: Q1 and Q3 at 0.01 (or the place in the list without Q1), the name the method gives it, `Trace::dup` and `Trace::side`.
pub(super) type Key = (i64, i64, String, usize, i8);

pub(super) fn nums(v: Option<&Value>) -> Vec<f64> {
    v.map_or(Vec::new(), |a| {
        a.arr().iter().map(|x| x.f64().unwrap_or(0.0)).collect()
    })
}

/// The channels of one `/api/mrm` transition list.
pub(super) fn traces(list: &Value, conc: Option<f64>, conc_unit: &str) -> Vec<Trace> {
    let items = list.arr();
    let mut out: Vec<Trace> = Vec::with_capacity(items.len());
    let mut seen: HashMap<Key, usize> = HashMap::with_capacity(items.len());
    for (pos, t) in items.iter().enumerate() {
        let (rt, y) = (nums(t.get("rt")), nums(t.get("y")));
        let mut tr = Trace {
            pos,
            dup: 0,
            q1: t.get("q1").and_then(Value::f64),
            q3: t.get("q3").and_then(Value::f64),
            name: t.get("name").and_then(Value::str).unwrap_or("").to_string(),
            pol: match t.get("polarity").and_then(Value::str) {
                Some("positive") => 1,
                Some("negative") => -1,
                _ => 0,
            },
            side: 0,
            panel: t.get("panel").and_then(Value::str).map(str::to_string),
            label: t.get("label").and_then(Value::str).map(str::to_string),
            unit: t.get("unit").and_then(Value::str).unwrap_or("").to_string(),
            conc,
            conc_unit: conc_unit.to_string(),
            t: rt,
            y,
            drift: OnceCell::new(),
        };
        let count = seen.entry(key_of(&tr)).or_insert(0);
        tr.dup = *count;
        *count += 1;
        out.push(tr);
    }
    out
}

pub(super) fn key_of(tr: &Trace) -> Key {
    let c = |v: f64| (v * 100.0).round() as i64;
    // a trace with its own label is one channel by that label (and panel), whatever its place in its file's list
    if let Some(l) = &tr.label {
        return (
            i64::MIN,
            0,
            format!("{}\u{1}{l}", tr.panel.as_deref().unwrap_or("")),
            tr.dup,
            0,
        );
    }
    (
        tr.q1.map_or(-1 - tr.pos as i64, c),
        tr.q3.map_or(-1, c),
        tr.name.clone(),
        tr.dup,
        tr.side,
    )
}

/// One m/z (or transition) of the same name measured in positive and in negative, in one file or in two, is two channels: another ion, another response.
/// Files of one polarity keep their keys, and so does a trace that does not say its polarity.
pub(super) fn split_polarities(files: &mut [super::Sample]) {
    let bare = |t: &Trace| {
        let mut k = key_of(t);
        k.3 = 0;
        k
    };
    // each channel with the polarities it was seen in: 1 positive, 2 negative
    let mut seen: HashMap<Key, u8> = HashMap::new();
    for t in files.iter().flat_map(|f| &f.1) {
        if t.pol == 0 || t.q1.is_none() || t.label.is_some() {
            continue;
        }
        let bit = if t.pol > 0 { 1 } else { 2 };
        *seen.entry(bare(t)).or_insert(0) |= bit;
    }
    let both: HashSet<Key> = seen
        .into_iter()
        .filter_map(|(k, b)| (b == 3).then_some(k))
        .collect();
    if both.is_empty() {
        return;
    }
    for (_, trs, ..) in files {
        let mut dups: HashMap<Key, usize> = HashMap::new();
        for tr in trs.iter_mut() {
            let k = bare(tr);
            if both.contains(&k) {
                tr.side = tr.pol;
                let mut sk = k;
                sk.4 = tr.side;
                let count = dups.entry(sk).or_insert(0);
                tr.dup = *count;
                *count += 1;
            }
        }
    }
}

/// The channel as the page names it: the m/z of a SIM ion, «q1>q3» of a transition, `ion N` without Q1; ` (+)` or ` (-)` after it when the files hold it in both.
pub(super) fn label_of(tr: &Trace) -> String {
    if let Some(l) = &tr.label {
        return l.clone();
    }
    let side = match tr.side {
        1 => " (+)",
        -1 => " (-)",
        _ => "",
    };
    match (tr.q1, tr.q3) {
        (Some(q1), Some(q3)) => format!("{q1}>{q3}{side}"),
        (Some(q1), None) => format!("{q1}{side}"),
        _ => format!("ion {}", tr.pos + 1),
    }
}
