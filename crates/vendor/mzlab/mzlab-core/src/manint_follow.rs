//! The windows of `manint` applied to the other samples: where a window drawn on one sample lands on the same channel of the others (the apex searched
//! within the window's width on each side, an apex outside moves the window, none leaves it), the items of the table (drawn + applied, grouped by peak)
//! and `follow_text`, the page's `api/manfollow` and `mzlab-cli peak table --set shifts=true`. A followed row also says how much its peak looks like
//! the source's (`Found::shape`), so an interference that keeps the apex in place still shows.

use super::{
    channel_of, edges_area, key_of,
    level::baseline_on,
    parse, peak_area, samples_and_keys,
    snr::{drifting, peak_near},
    Baseline, Error, Item, Key, Result, Sample, Trace, Value,
};
use crate::json::{each_element, Out};
use crate::peakq_lr::near_idx;
use std::collections::{HashMap, HashSet};

/// The points under which `Found::shape` is left empty (the count is still given).
pub(super) const SHAPE_MIN: usize = 5;

/// What the apex search of a followed window found: the shift (min) against the source's apex and how much the peak looks like the source's:
/// `shape` is the correlation (Pearson r, clipped at 0) of the two traces inside the target window, apexes aligned, so a height or a flat baseline
/// does not count; `points` are the target scans it used (`shape` empty under `SHAPE_MIN`). Evidence only: no threshold.
#[derive(Clone, Copy, Debug)]
pub(super) struct Found {
    pub shift: f64,
    pub shape: Option<f64>,
    pub points: usize,
}

/// The shape similarity of `dst` inside `a..b` (its own window) to `src`, the source apex `sa` moved onto the target apex `ta`: the source is read at
/// `t - (ta - sa)` by linear interpolation; a target scan outside the source trace is not used.
fn shape_of(
    src: &Trace,
    dst: &Trace,
    (a, b): (f64, f64),
    (sa, ta): (f64, f64),
) -> (Option<f64>, usize) {
    let shift = ta - sa;
    let d_lo = dst.t.partition_point(|&x| x < a);
    let d_hi = dst.t.partition_point(|&x| x <= b);
    let src_len = src.t.len();
    let interp = |s: f64, j: &mut usize| -> Option<f64> {
        while *j < src_len && src.t[*j] < s {
            *j += 1;
        }
        if *j == 0 || *j >= src_len {
            return (*j < src_len && src.t[*j] == s).then(|| src.y[*j]);
        }
        let (t0, t1) = (src.t[*j - 1], src.t[*j]);
        let w = if t1 > t0 { (s - t0) / (t1 - t0) } else { 0.0 };
        Some(src.y[*j - 1] + w * (src.y[*j] - src.y[*j - 1]))
    };
    let (mut n, mut mx, mut my, mut sxy, mut sxx, mut syy) = (0usize, 0.0, 0.0, 0.0, 0.0, 0.0);
    let mut j = 0usize;
    for i in d_lo..d_hi {
        if let Some(x) = interp(dst.t[i] - shift, &mut j) {
            n += 1;
            let (dx, dy) = (x - mx, dst.y[i] - my);
            mx += dx / n as f64;
            my += dy / n as f64;
            sxy += dx * (dst.y[i] - my);
            sxx += dx * (x - mx);
            syy += dy * (dst.y[i] - my);
        }
    }
    if n < SHAPE_MIN {
        return (None, n);
    }
    let r = sxy / (sxx * syy).sqrt();
    (r.is_finite().then(|| crate::json::round(r.max(0.0), 3)), n)
}

/// The window `a..b` of the channel `src` applied to the same channel `dst` of another sample: the apex is searched within the window's width on each
/// side (`snr::peak_near`, S/N ≥ `FOLLOW_SN`); an apex inside the window keeps its edges (`applied`), one outside moves the window by the apex's offset
/// from the source's (`shifted`), none leaves it where it was (`no_peak`). With `max_shift` a move longer than it is refused: the window stays where it was
/// (`too_far`, rigid mode at 0). `off` (min) is what the internal RT reference already explains (target shift - source shift, `manint_rtref`): the
/// search starts from the edges moved by it and the shift found, the one `max_shift` judges, is only the rest. Returns the shift applied (min, `off`
/// included), the shift the search found (the evidence, also of a refused one) with the shape of the peak there, and the origin.
fn follow(
    src: &Trace,
    dst: &Trace,
    (a0, b0): (f64, f64),
    off: f64,
    max_shift: Option<f64>,
) -> (f64, Option<Found>, &'static str) {
    let width = b0 - a0;
    let sy = drifting(src).map_or(&src.y, |d| &d.above);
    let sa = (near_idx(&src.t, a0)..=near_idx(&src.t, b0))
        .fold(None::<usize>, |m, j| match m {
            Some(k) if sy[k] >= sy[j] => Some(k),
            _ => Some(j),
        })
        .map_or((a0 + b0) / 2.0, |k| src.t[k]);
    let at_src = sa + off;
    let (a, b) = (a0 + off, b0 + off);
    // the shape inside the window as it is placed in the target (moved by `shift`), the source apex on the apex found
    let with_shape = |shift: f64, d: f64, apex: f64| {
        let (shape, points) = shape_of(src, dst, (a0 + shift, b0 + shift), (sa, apex));
        Some(Found {
            shift: d,
            shape,
            points,
        })
    };
    match peak_near(dst, (a + b) / 2.0, width / 2.0 + width) {
        None => (off, None, "no_peak"),
        Some(f) if f.apex_rt >= a && f.apex_rt <= b => (
            off,
            with_shape(off, f.apex_rt - at_src, f.apex_rt),
            "applied",
        ),
        Some(f) => {
            let d = f.apex_rt - at_src;
            match max_shift {
                Some(m) if d.abs() > m => (off, with_shape(off, d, f.apex_rt), "too_far"),
                _ => (off + d, with_shape(off + d, d, f.apex_rt), "shifted"),
            }
        }
    }
}

/// The part of the area a window of another sample leaves out from which it counts as cut.
const CUT_MIN: f64 = 0.10;

/// The part (0..1) of the peak that the window `it`, applied to another sample with its edges kept, leaves out there: against the same window moved by
/// the shift the search found, from `CUT_MIN` on. A wide window holds the same area in both places, and a window that already cuts the peak it was
/// drawn on loses nothing more.
fn cut_of(it: &Item, w: &Value, samples: &[Sample], base: Baseline) -> Result<Option<f64>> {
    let Some(d) = it.found.map(|f| f.shift).filter(|&d| d != 0.0) else {
        return Ok(None);
    };
    if it.origin == "shifted" {
        return Ok(None);
    }
    let tr = &samples[it.file].1[it.tr];
    let area = |a: f64, b: f64, base: Baseline| {
        peak_area(&tr.t, &tr.y, a, b, base)
            .map_or_else(|| edges_area(&tr.t, &tr.y, a, b)[0], |v| v[0])
    };
    let to = Item {
        a: it.a + d,
        b: it.b + d,
        shift: it.shift + d,
        origin: "shifted",
        ..*it
    };
    let moved = area(to.a, to.b, baseline_on(w, &to, samples)?);
    Ok((moved > 0.0)
        .then(|| (1.0 - area(it.a, it.b, base) / moved).min(1.0))
        .filter(|&c| c >= CUT_MIN))
}

/// The baseline the item `it` of the window `w` is measured on, and what the window leaves out of the peak there (`cut_of`).
pub(super) fn base_and_cut(
    it: &Item,
    w: &Value,
    samples: &[Sample],
) -> Result<(Baseline, Option<f64>)> {
    let base = baseline_on(w, it, samples)?;
    Ok((base, cut_of(it, w, samples, base)?))
}

/// The `max_shift` of a window or of the windows document (min, a number ≥ 0): absent = a window moves as far as its apex is.
fn limit_of(v: &Value) -> Result<Option<f64>> {
    match v.get("max_shift") {
        None | Some(Value::Null) => Ok(None),
        Some(m) => m
            .f64()
            .filter(|m| m.is_finite() && *m >= 0.0)
            .map(Some)
            .ok_or_else(|| Error::new("err.manint.maxShift")),
    }
}

/// The reference shift of every sample (min, by sample) that `manint_rtref::windows_text` writes into a window (`rt_ref_shifts`); none without it.
fn ref_shifts(v: &Value) -> Vec<f64> {
    v.get(crate::manint_rtref::KEY)
        .map_or(&[][..], Value::arr)
        .iter()
        .map(|x| x.f64().filter(|x| x.is_finite()).unwrap_or(0.0))
        .collect()
}

/// The default `max_shift` of the windows document (`{"windows": [...], "max_shift": MIN}`); an array of windows has none.
pub(super) fn max_shift(doc: &Value) -> Result<Option<f64>> {
    limit_of(doc)
}

/// The windows the source `src` gives the other samples that hold its channel and have no window of their own on it (`own`).
/// Appends one item per sample, in the order of the samples. `refs`: the reference shift of each sample (`ref_shifts`, may be empty).
fn followers(
    src: &Item,
    samples: &[Sample],
    own: &HashSet<(usize, Key)>,
    sample_ch: &[HashMap<Key, usize>],
    max_shift: Option<f64>,
    refs: &[f64],
    out: &mut Vec<Item>,
) {
    let tr = &samples[src.file].1[src.tr];
    let k = key_of(tr);
    let r = |i: usize| refs.get(i).copied().unwrap_or(0.0);
    for (f, (_, trs, _, _, _)) in samples.iter().enumerate() {
        let Some(&dst_i) = sample_ch[f].get(&k) else {
            continue;
        };
        let dst = &trs[dst_i];
        if f == src.file || dst.t.len() < 2 || own.contains(&(f, k.clone())) {
            continue;
        }
        // `+ 0.0` keeps a zero offset positive, so the bytes without a reference stay the same
        let off = crate::json::round(r(f) - r(src.file), 6) + 0.0;
        let (shift, found, origin) = follow(tr, dst, (src.a, src.b), off, max_shift);
        // a reference offset is rounded as the windows it moved are (`manint_rtref`); without one the edges stay as they always were
        let at = |x: f64| {
            if off == 0.0 {
                x + shift
            } else {
                crate::json::round(x + shift, 6)
            }
        };
        out.push(Item {
            file: f,
            tr: dst.pos,
            a: at(src.a),
            b: at(src.b),
            shift,
            found,
            origin,
            ..*src
        });
    }
}

fn channel_maps(samples: &[Sample]) -> Vec<std::collections::HashMap<Key, usize>> {
    samples
        .iter()
        .map(|(_, trs, ..)| {
            trs.iter()
                .enumerate()
                .map(|(i, t)| (key_of(t), i))
                .collect()
        })
        .collect()
}

// Explicit null Q3 is SIM. Missing Q3 gives no evidence of the acquisition mode.
fn masses(t: &Value) -> Option<(f64, Option<f64>)> {
    let mz = |v: &Value| v.f64().filter(|x| x.is_finite() && *x > 0.0);
    let q1 = mz(t.get("q1")?)?;
    let q3 = match t.get("q3")? {
        Value::Null => None,
        v => Some(mz(v)?),
    };
    Some((q1, q3))
}

// Block every copy, including a sibling with incomplete metadata. Method settings,
// labels and array order cannot resolve duplicate masses or acquisition IDs.
fn ambiguous(traces: &[Value]) -> Vec<bool> {
    let mut blocked = vec![false; traces.len()];
    let mut keys = Vec::new();
    for (i, t) in traces.iter().enumerate() {
        if let Some((q1, q3)) = masses(t) {
            keys.push(((q1.to_bits(), q3.unwrap_or_default().to_bits()), i));
        }
        if let Some(id) = t.get("id") {
            match id.f64() {
                Some(n) if (0.0..=9_007_199_254_740_991.0).contains(&n) && n.fract() == 0.0 => {
                    keys.push(((0, n as u64), i));
                }
                _ => blocked[i] = true,
            }
        }
    }
    crate::sortc::slice_ord(&mut keys);
    for pair in keys.windows(2) {
        if pair[0].0 == pair[1].0 {
            blocked[pair[0].1] = true;
            blocked[pair[1].1] = true;
        }
    }
    blocked
}

fn sign(v: &Value) -> Option<&'static str> {
    match v.str()? {
        "+" | "positive" => Some("+"),
        "-" | "negative" => Some("-"),
        _ => None,
    }
}

fn descriptor(file: &Value, t: &Value) -> Option<String> {
    let (q1, q3) = masses(t)?;
    // a run that switches polarity says "mixed": the channel tells its own
    let of_file = file.get("polarity").and_then(sign);
    let polarity = match t.get("polarity") {
        Some(own) => sign(own).filter(|p| of_file.is_none_or(|f| f == *p))?,
        None => of_file?,
    };
    // The manual trace's unit is an area unit. Never substitute it for intensity.
    let unit = t.get("intensity_unit")?.str()?.trim();
    if !matches!(
        unit,
        "counts" | "number of detector counts" | "counts per second" | "cps"
    ) {
        return None;
    }
    let (channel, key) = match q3 {
        Some(m) => ("MRM", format!("{q1}>{m}")),
        None => ("SIM", q1.to_string()),
    };
    let mut transition = Out::default();
    transition.raw("[").str(&key);
    for k in ["ce", "dwell"] {
        transition.raw(",");
        match t.get(k) {
            None | Some(Value::Null) => transition.raw("null"),
            Some(v) => transition.num(v.f64().filter(|n| n.is_finite())?),
        };
    }
    transition.raw("]");
    let mut out = Out::default();
    out.raw("{\"channel\":")
        .str(channel)
        .raw(",\"transition\":")
        .str(&transition.0)
        .raw(",\"polarity\":")
        .str(polarity)
        .raw(",\"unit\":")
        .str(unit)
        .raw("}");
    Some(out.0)
}

// One sample at a time, without building Trace arrays. Callers may omit rt and y.
fn identities(files: &str) -> Result<String> {
    let mut out = Out::default();
    out.raw("[");
    let mut file = 0;
    each_element(files.as_bytes(), |sample| {
        let traces = sample.get("transitions").map_or(&[][..], Value::arr);
        let blocked = ambiguous(traces);
        for (tr, t) in traces.iter().enumerate() {
            if out.0.len() > 1 {
                out.raw(",");
            }
            let identity = if blocked[tr] {
                None
            } else {
                descriptor(sample, t)
            };
            out.raw(&format!("{{\"file\":{file},\"tr\":{tr},\"identity\":"))
                .raw(identity.as_deref().unwrap_or("null"))
                .raw("}");
        }
        file += 1;
        Ok(())
    })?;
    out.raw("]");
    Ok(out.0)
}

/// The other samples' windows for one window of the request (`{"file", "tr", "a", "b"}`) as JSON, `[{"file", "tr", "a", "b", "shift", "origin"}]` in the
/// order of the samples: the edges and the origin `table_text` gives the rows of a window with `follow`, and `found_shift` (min, `null` without a peak):
/// the shift the apex search found, also when `max_shift` (a key of the window) refused it (`too_far`, `shift` 0), `shape` (`null` without a peak or under
/// `SHAPE_MIN` points) and `shape_points` (0 without a peak); a window with a `line` also gets `"line": [t0, y0, t1, y1]`, the one that measures it on
/// that sample (`baseline_on`). A sample with no such channel is left out.
/// A request with `batch_identity: true` instead reports every {file, tr, identity}, including the source.
/// Identity is null for missing or ambiguous evidence. No window is applied in this mode.
pub fn follow_text(files: &str, window: &str) -> Result<String> {
    let w = parse(window.as_bytes())?;
    if w.get("batch_identity").and_then(Value::bool) == Some(true) {
        return identities(files);
    }
    let (samples, _) = samples_and_keys(files)?;
    let (file, tr, a, b) = channel_of(&w, &samples)?;
    let src = Item {
        w: 0,
        file,
        tr: tr.pos,
        a,
        b,
        shift: 0.0,
        origin: "manual",
        gkey: a,
        found: None,
    };
    let mut out = Vec::new();
    let mut found = Vec::new();
    let own = HashSet::new();
    followers(
        &src,
        &samples,
        &own,
        &channel_maps(&samples),
        limit_of(&w)?,
        &ref_shifts(&w),
        &mut found,
    );
    for f in found {
        let line = match baseline_on(&w, &f, &samples)? {
            Baseline::Line { t0, y0, t1, y1 } => format!(",\"line\":[{t0},{y0},{t1},{y1}]"),
            _ => String::new(),
        };
        out.push(format!(
            "{{\"file\":{},\"tr\":{},\"a\":{},\"b\":{},\"shift\":{},\"found_shift\":{},\"origin\":\"{}\",\"shape\":{},\"shape_points\":{}{line}}}",
            f.file,
            f.tr,
            f.a,
            f.b,
            f.shift,
            f.found.map_or("null".to_string(), |d| d.shift.to_string()),
            f.origin,
            f.found.and_then(|d| d.shape).map_or("null".to_string(), |v| v.to_string()),
            f.found.map_or(0, |d| d.points)
        ));
    }
    Ok(format!("[{}]", out.join(",")))
}

/// The items of the table: the windows drawn (`list`, as `table_text` reads them) and, for those with `follow`, the windows the engine applies to the
/// other samples; a window drawn on another sample over the peak of a source joins that peak's group (it overrides the applied one there).
pub(super) fn items_of(
    list: &Value,
    samples: &[Sample],
    default_max: Option<f64>,
) -> Result<Vec<Item>> {
    let mut items = Vec::with_capacity(list.arr().len());
    for (i, w) in list.arr().iter().enumerate() {
        let (file, tr, a, b) = channel_of(w, samples)?;
        // a window of the automatic mode (`manint_auto`) says its group (`grp`, the mean apex) and whether it has a counterpart in another file
        let origin = match w.get("origin").and_then(Value::str) {
            Some("auto") => "auto",
            Some("unmatched") => "unmatched",
            _ => "manual",
        };
        let gkey = w.get("grp").and_then(Value::f64).unwrap_or(a);
        items.push(Item {
            w: i,
            file,
            tr: tr.pos,
            a,
            b,
            shift: 0.0,
            origin,
            gkey,
            found: None,
        });
    }
    // a sample with a window of its own on a channel keeps it: the ones applied from another sample skip that channel there
    let own: HashSet<(usize, Key)> = items
        .iter()
        .map(|it| (it.file, key_of(&samples[it.file].1[it.tr])))
        .collect();
    let sample_ch = channel_maps(samples);
    let drawn = items.clone();
    let sources: Vec<&Item> = drawn
        .iter()
        .filter(|it| list.arr()[it.w].get("follow").and_then(Value::bool) == Some(true))
        .collect();
    for it in &sources {
        let w = &list.arr()[it.w];
        followers(
            it,
            samples,
            &own,
            &sample_ch,
            limit_of(w)?.or(default_max),
            &ref_shifts(w),
            &mut items,
        );
    }
    let mut by_key: std::collections::HashMap<Key, Vec<&Item>> = std::collections::HashMap::new();
    for &s in &sources {
        by_key
            .entry(key_of(&samples[s.file].1[s.tr]))
            .or_default()
            .push(s);
    }
    // a window drawn in another sample over the peak of a source is a row of that peak's group (it overrides the applied one there)
    for it in items.iter_mut().filter(|it| it.origin == "manual") {
        let k = key_of(&samples[it.file].1[it.tr]);
        if let Some(s) = by_key.get(&k).and_then(|cands| {
            cands.iter().find(|s| {
                let w = s.b - s.a;
                s.file != it.file && it.a <= s.b + w && it.b >= s.a - w
            })
        }) {
            it.gkey = s.gkey;
        }
    }
    Ok(items)
}

#[cfg(test)]
#[path = "manint_shape_tests.rs"]
mod shape_tests;
