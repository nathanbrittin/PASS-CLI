//! «Integrate peaks in all selected files»: the engine finds every peak of every SIM/MRM channel of every file (`peakq_lrauto::lr_auto_integrate`), puts the
//! peaks of one channel that fall at the same time in different files into one group (apex within `rt_tol_min` of the group's mean) and returns them as the windows
//! `manint::table_text` reads, plus a log per file. A peak alone in its group, while another file holds the channel, is marked `unmatched`. The page's
//! `api/manauto`, the app op `auto` and `mzlab-cli peak table --set auto=true` (plus `--set params=PATH`) are these bytes.

use super::{key_of, parse, samples_and_keys_of, Error, Key, Result, Value};
use crate::peak1d::smooth;
use crate::peakq::half_width;
use crate::peakq_lrauto::{lr_auto_integrate, End, LrAuto, LrAutoParams, LrAutoPeak};
use crate::samevalley::{centre, common, dip, past, Limit};
use crate::shape_gates::{checks_json, Check, ShapeGates};

/// Two peaks of one channel are the same peak when their apexes are this close (min).
pub const RT_TOL: f64 = 0.10;

/// The cause of a file with no channel and no spectrum: it holds nothing to integrate, which is not the same as no peak.
pub const NO_CHANNEL: &str = "warn.file.noChannel";

/// `,"partial":[{"file", "name", "cause", "channels"}]`: the files that were read only in part, or not at all (`channels` 0), so that no reader takes them
/// for samples without peaks; nothing when every file is whole. A file says what was not read in its `read` member `{"scans": N, "cause": KEY}`.
fn partial_json(list: &Value) -> String {
    let mut out = Vec::new();
    for (file, f) in list.arr().iter().enumerate() {
        let Some(read) = f.get("read") else { continue };
        let channels = f.get("transitions").map_or(0, |t| t.arr().len());
        let cause = match read.get("cause").and_then(Value::str) {
            Some(c) if !c.is_empty() => c,
            _ if channels == 0 && read.get("scans").and_then(Value::f64) == Some(0.0) => NO_CHANNEL,
            _ => continue,
        };
        let mut o = crate::json::Out::default();
        o.raw(&format!("{{\"file\":{file},\"name\":"))
            .str(f.get("name").and_then(Value::str).unwrap_or(""))
            .raw(",\"cause\":")
            .str(cause)
            .raw(&format!(",\"channels\":{channels}}}"));
        out.push(o.0);
    }
    if out.is_empty() {
        return String::new();
    }
    format!(",\"partial\":[{}]", out.join(","))
}

/// One peak found in one file: where it is in the request and what the window needs.
struct Found {
    file: usize,
    tr: usize,
    a: f64,
    b: f64,
    apex: f64,
    line: [f64; 4],
    sn: f64,
    /// The shape checks of the peak (empty while every gate is off).
    checks: Vec<Check>,
    group: usize,
}

/// The engine's numbers from the request `{"rt_tol_min", "half", "valley" (%), "sn", "min_pts", "despike", "split": "drop"|"valley", "min_half",
/// "max_fwhm", "max_asym"}`; a missing one keeps its default (the shape gates off); a gate out of range is `err.peak.shapeGate`.
pub(super) fn params_of(p: &Value) -> Result<(LrAutoParams, f64, ShapeGates)> {
    let num = |k: &str| p.get(k).and_then(Value::f64).unwrap_or(-1.0);
    let split = match p.get("split").and_then(Value::str) {
        Some("valley") => 1.0,
        _ => 0.0,
    };
    let tol = num("rt_tol_min");
    let despike = p
        .get("despike")
        .and_then(Value::bool)
        .map_or(-1.0, f64::from);
    let lr = LrAutoParams::from_slice(&[
        num("half"),
        num("valley"),
        num("sn"),
        num("min_pts"),
        despike,
        split,
    ]);
    let mut gates = ShapeGates::default();
    for k in ["min_half", "max_fwhm", "max_asym"] {
        if let Some(v) = p.get(k) {
            let text = v
                .f64()
                .map_or("not a number".to_string(), |x| x.to_string());
            if gates.set(k, &text) != Some(true) {
                return Err(Error::new("err.peak.shapeGate")
                    .with("name", k)
                    .with("value", text));
            }
        }
    }
    Ok((lr, if tol > 0.0 { tol } else { RT_TOL }, gates))
}

/// The peaks of one channel, from every file that holds it, in groups of apexes within `tol` of the group's mean (a file gives a group one peak).
fn group(found: &mut [Found], tol: f64) -> Vec<f64> {
    let mut order: Vec<usize> = (0..found.len()).collect();
    crate::sortc::by(&mut order, |&i, &j| found[i].apex.total_cmp(&found[j].apex));
    let mut groups: Vec<Vec<usize>> = Vec::new();
    for i in order {
        let fits = |g: &Vec<usize>| {
            let mean = g.iter().map(|&k| found[k].apex).sum::<f64>() / g.len() as f64;
            (found[i].apex - mean).abs() <= tol && g.iter().all(|&k| found[k].file != found[i].file)
        };
        match groups.iter().rposition(fits) {
            Some(g) => groups[g].push(i),
            None => groups.push(vec![i]),
        }
    }
    groups
        .iter()
        .enumerate()
        .map(|(n, g)| {
            for &i in g {
                found[i].group = n;
            }
            g.iter().map(|&k| found[k].apex).sum::<f64>() / g.len() as f64
        })
        .collect()
}

/// One channel of one file and its peaks.
struct Run<'a> {
    file: usize,
    tr: &'a super::Trace,
    r: LrAuto,
    /// The times where a peak was cut because the other files have a valley there.
    split: Vec<f64>,
}

impl Run<'_> {
    /// The entry of the log: the apexes, and the times where the other files cut a peak.
    fn log(&self) -> String {
        let times = |v: &[f64]| (v.iter().map(f64::to_string).collect::<Vec<_>>()).join(",");
        let peaks: Vec<f64> = (self.r.peaks.iter()).map(|p| self.tr.t[p.apex]).collect();
        let cut = match self.split.len() {
            0 => String::new(),
            _ => format!(",\"split\":[{}]", times(&self.split)),
        };
        let (file, tr) = (self.file, self.tr.pos);
        format!(
            "{{\"file\":{file},\"tr\":{tr},\"peaks\":[{}]{cut}}}",
            times(&peaks)
        )
    }
}

/// The files that hold one channel split two touching peaks at the same valley (`samevalley`): each peak is compared with the peak of every other file
/// whose apex is the nearest to its own within `tol`, and cut where it goes past the common valley.
fn same_split(runs: &mut [&mut Run], tol: f64) {
    let width = |r: &Run, p: &LrAutoPeak| half_width(&r.tr.t, &r.tr.y, p.lo, p.hi).1;
    let mut cuts: Vec<(usize, usize, f64, f64)> = Vec::new();
    for (n, run) in runs.iter().enumerate() {
        for (k, p) in run.r.peaks.iter().enumerate() {
            let apex = run.tr.t[p.apex];
            let near: Vec<(&Run, &LrAutoPeak)> = (runs.iter())
                .filter_map(|r| {
                    let off = |q: &&LrAutoPeak| (r.tr.t[q.apex] - apex).abs();
                    let q = (r.r.peaks.iter())
                        .filter(|q| off(q) <= tol)
                        .min_by(|a, b| off(a).total_cmp(&off(b)))?;
                    Some((&**r, q))
                })
                .collect();
            let tops: Vec<(f64, f64)> = (near.iter())
                .map(|(r, q)| (r.tr.t[q.apex], width(r, q)))
                .collect();
            let Some((_, reach)) = centre(&tops) else {
                continue;
            };
            for up in [false, true] {
                let limit = |r: &Run, q: &LrAutoPeak| -> Limit {
                    let (i, end) = if up {
                        (q.hi, q.end_hi)
                    } else {
                        (q.lo, q.end_lo)
                    };
                    ((r.tr.t[i] - r.tr.t[q.apex]).abs(), end == End::Valley)
                };
                let limits: Vec<Limit> = (near.iter())
                    .filter(|(r, q)| (r.tr.t[q.apex] - apex).abs() <= 2.0 * reach)
                    .map(|(r, q)| limit(r, q))
                    .collect();
                if let Some(far) =
                    common(&limits, reach, near.len()).filter(|f| past(&limit(run, p), *f, reach))
                {
                    cuts.push((n, k, if up { apex + far } else { apex - far }, reach));
                }
            }
        }
    }
    // from the last one: a cut moves only the peaks after it
    let mut smoothed: Vec<Option<Vec<f64>>> = vec![None; runs.len()];
    for (n, k, goal, reach) in cuts.into_iter().rev() {
        let Run { tr, r, split, .. } = &mut *runs[n];
        let ys = smoothed[n].get_or_insert_with(|| smooth(&tr.y, 3));
        let i = dip(&tr.t, ys, goal, reach);
        if r.cut(&tr.t, &tr.y, ys, k, i) {
            split.push(tr.t[i]);
        }
    }
    for (n, ys) in smoothed.into_iter().enumerate() {
        if ys.is_some() {
            runs[n].split.reverse();
        }
    }
}

fn collect_runs<'a>(
    samples: &'a [super::Sample],
    key_idx: &std::collections::HashMap<Key, usize>,
    n_keys: usize,
    lr: LrAutoParams,
) -> (Vec<Run<'a>>, Vec<Vec<usize>>, Vec<usize>) {
    let mut runs = Vec::new();
    let mut by_key = vec![Vec::new(); n_keys];
    let mut held = vec![0usize; n_keys];
    for (file, (_, trs, _, _, _)) in samples.iter().enumerate() {
        let mut seen = std::collections::HashSet::new();
        for tr in trs {
            let Some(&ch) = key_idx.get(&key_of(tr)) else {
                continue;
            };
            if seen.insert(ch) {
                held[ch] += 1;
            }
            if tr.t.len() >= 2 {
                let r = lr_auto_integrate(&tr.t, &tr.y, tr.t[0], tr.t[tr.t.len() - 1], lr);
                by_key[ch].push(runs.len());
                runs.push(Run {
                    file,
                    tr,
                    r,
                    split: Vec::new(),
                });
            }
        }
    }
    (runs, by_key, held)
}

fn split_channels(runs: &mut [Run], runs_by_key: &[Vec<usize>], tol: f64) {
    let mut wanted = vec![false; runs.len()];
    for indices in runs_by_key {
        if indices.len() < 2 {
            continue;
        }
        wanted.fill(false);
        for &i in indices {
            wanted[i] = true;
        }
        let mut same: Vec<&mut Run> = runs
            .iter_mut()
            .enumerate()
            .filter_map(|(i, r)| wanted[i].then_some(r))
            .collect();
        same_split(&mut same, tol);
    }
}

/// The windows of every peak of every channel of every file, grouped, and the log of each file, as JSON:
/// `{"tol", "windows": [{"file", "tr", "a", "b", "baseline": "line", "line": [t0, y0, t1, y1], "grp", "origin": "auto"|"unmatched", "sn", "state": "detected" (`forced` when a shape gate
/// misses), "shape_checks" (only while a gate is on)}], "log": [{"file", "tr", "peaks": [apex...], "split": [t...] (only when the other files cut a peak there, `same_split`)}], "groups", "unmatched", "partial" (`partial_json`)}`.
/// `grp` is the mean apex of the group (min): the table orders the rows of a channel by it.
/// While a gate is on, the three limits follow `tol`.
pub fn auto_text(files: &str, params: &str) -> Result<String> {
    let list = parse(files.as_bytes())?;
    let (samples, keys) = samples_and_keys_of(&list)?;
    let key_idx: std::collections::HashMap<Key, usize> = keys
        .iter()
        .enumerate()
        .map(|(i, (k, _, _))| (k.clone(), i))
        .collect();
    let ptext = if params.trim().is_empty() {
        "{}"
    } else {
        params
    };
    let (lr, tol, gates) = params_of(&parse(ptext.as_bytes())?)?;
    let (mut runs, runs_by_key, held_by_key) = collect_runs(&samples, &key_idx, keys.len(), lr);
    split_channels(&mut runs, &runs_by_key, tol);
    let mut found_by_key: Vec<Vec<Found>> = (0..keys.len()).map(|_| Vec::new()).collect();
    let mut log: Vec<String> = Vec::with_capacity(runs.len());
    for run in &runs {
        log.push(run.log());
        let Run { file, tr, r, .. } = run;
        let Some(&ch) = key_idx.get(&key_of(tr)) else {
            continue;
        };
        for (p, checks) in r.peaks.iter().zip(gates.lr_checks(&tr.t, &tr.y, r)) {
            found_by_key[ch].push(Found {
                file: *file,
                tr: tr.pos,
                a: tr.t[p.lo],
                b: tr.t[p.hi],
                apex: tr.t[p.apex],
                line: [tr.t[p.lo], p.base_lo, tr.t[p.hi], p.base_hi],
                sn: p.sn,
                checks,
                group: 0,
            });
        }
    }
    let mut out: Vec<String> = Vec::new();
    let (mut n_groups, mut n_alone) = (0, 0);
    for (ch, mut mine) in found_by_key.into_iter().enumerate() {
        let means = group(&mut mine, tol);
        n_groups += means.len();
        let mut sizes = vec![0usize; means.len()];
        mine.iter().for_each(|f| sizes[f.group] += 1);
        for f in &mine {
            let alone = held_by_key[ch] > 1 && sizes[f.group] == 1;
            n_alone += usize::from(alone);
            out.push(window(f, means[f.group], alone, gates.on()));
        }
    }
    Ok(format!(
        "{{\"schema\":\"peak-windows/1\",\"tol\":{tol}{},\"windows\":[{}],\"log\":[{}],\"groups\":{n_groups},\"unmatched\":{n_alone}{}}}",
        gates.params_json(),
        out.join(","),
        log.join(","),
        partial_json(&list)
    ))
}

/// One window of the answer: a peak that misses a shape gate stays a window, its numbers kept, `forced`, with every check (`shape_checks` only
/// while a gate is on).
fn window(f: &Found, grp: f64, alone: bool, gated: bool) -> String {
    let origin = if alone { "unmatched" } else { "auto" };
    let state = if f.checks.iter().any(|c| !c.pass) {
        crate::value_word::FORCED
    } else {
        crate::value_word::origin_state(origin)
    };
    let checks = if gated {
        format!(",\"shape_checks\":{}", checks_json(&f.checks))
    } else {
        String::new()
    };
    format!(
        "{{\"file\":{},\"tr\":{},\"a\":{},\"b\":{},\"baseline\":\"line\",\"line\":[{},{},{},{}],\"grp\":{grp},\"origin\":\"{origin}\",\"sn\":{},\"state\":\"{state}\"{checks}}}",
        f.file, f.tr, f.a, f.b, f.line[0], f.line[1], f.line[2], f.line[3], f.sn
    )
}
