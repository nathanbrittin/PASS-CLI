//! The internal RT reference of the integrations table (`peak table --rt-ref MZ@RT[:SPAN]`, `rtref=` of `api/manint` and `api/mantraces`): in each
//! sample the channel of the reference ion (a SIM ion, a transition by its Q1, an XIC by its m/z) gives the shift of that sample (`rtref::measure`), and
//! every window drawn on that sample moves by it (edges, line, noise zone, drop lines); a `follow` window reaches each other sample moved again by the
//! two shifts' difference (`rt_ref_shifts`), so its apex search measures only the rest. The table gains one last column `rt_shift_min`. Opt-in.

use crate::error::{Error, Result};
use crate::json::{parse, round, write_value, Out, Value};
use crate::rtref::{measure, Shift, Spec};

/// The farthest the Q1 of a channel may be from the reference m/z to be its channel (Da, unit resolution); the nearest one wins.
pub const MATCH_DA: f64 = 0.5;
/// The column the table gains: the shift of the sample of each row (min), empty in a `sum` row.
pub const COLUMN: &str = "rt_shift_min";
/// The key `windows_text` adds to every window: the reference shift of each sample (min, by sample), read by `manint_follow` for a `follow` window.
pub const KEY: &str = "rt_ref_shifts";

/// What the reference said in one sample: its file name, the Q1 of the channel taken (none: no channel near the reference m/z) and the shift.
pub struct Ref {
    pub file: String,
    pub channel: Option<f64>,
    pub shift: Shift,
}

/// The reference of every sample of `files` (the JSON the table takes), in their order; a sample without the channel is `not_found` (shift 0).
pub fn measure_all(files: &str, spec: Spec) -> Result<Vec<Ref>> {
    let list = parse(files.as_bytes())?;
    Ok(list
        .arr()
        .iter()
        .map(|f| {
            let (channel, shift) = sample_shift(f, spec);
            let name = f.get("name").and_then(Value::str).unwrap_or("");
            let file = crate::manint::source_of(f, name).to_string();
            Ref {
                file,
                channel,
                shift,
            }
        })
        .collect())
}

/// `[{"sample_id","file","channel","match_da","rt_shift_min","rt_ref":{..}}]` of the references, `channel` null where none was near.
pub fn evidence_json(refs: &[Ref]) -> String {
    let mut o = Out::default();
    o.raw("[");
    for (i, r) in refs.iter().enumerate() {
        o.raw(if i > 0 { ",{" } else { "{" });
        o.raw("\"sample_id\":").int(i as i64);
        o.raw(",\"file\":").str(&r.file);
        o.raw(",\"channel\":").opt(r.channel);
        o.raw(",\"match_da\":").num(MATCH_DA);
        o.raw(",").raw(&r.shift.members()).raw("}");
    }
    o.raw("]").0.to_string()
}

/// `evidence_json` of `measure_all` for the spec text `MZ@RT[:SPAN]` (`err.rt.ref.spec`, `err.rt.ref.span`): the site's first call.
pub fn evidence_text(files: &str, spec: &str) -> Result<String> {
    Ok(evidence_json(&measure_all(files, Spec::parse(spec)?)?))
}

/// The channel nearest the reference m/z within `MATCH_DA` and what its trace says. Of channels at one m/z (isomers in scheduled windows, a quantifier and
/// its qualifier) the first that was measured at the expected RT, else the first.
fn sample_shift(f: &Value, spec: Spec) -> (Option<f64>, Shift) {
    let trs = f.get("transitions").map_or(&[][..], Value::arr);
    let there = |t: &Value| {
        let rt = t.get("rt").map_or(&[][..], Value::arr);
        let end = |v: Option<&Value>| v.and_then(Value::f64);
        end(rt.first()).is_some_and(|x| x <= spec.rt)
            && end(rt.last()).is_some_and(|x| x >= spec.rt)
    };
    let mut best: Option<(f64, &Value)> = None;
    for t in trs {
        let Some(q1) = t.get("q1").and_then(Value::f64) else {
            continue;
        };
        let d = (q1 - spec.mz).abs();
        let nearer = |(b, held): (f64, &Value)| {
            d < (b - spec.mz).abs() || q1 == b && !there(held) && there(t)
        };
        if d <= MATCH_DA && best.is_none_or(nearer) {
            best = Some((q1, t));
        }
    }
    let Some((q1, t)) = best else {
        return (None, measure(&[], &[], spec));
    };
    let nums = |k: &str| -> Vec<f64> {
        t.get(k)
            .map_or(&[][..], Value::arr)
            .iter()
            .map(|x| x.f64().unwrap_or(0.0))
            .collect()
    };
    let (rt, y) = (nums("rt"), nums("y"));
    let n = rt.len().min(y.len());
    (Some(q1), measure(&rt[..n], &y[..n], spec))
}

/// The shift of each sample of an evidence text, by `sample_id`.
fn shifts_of(evidence: &str) -> Result<Vec<f64>> {
    let ev = parse(evidence.as_bytes())?;
    let mut out = Vec::new();
    for e in ev.arr() {
        let i = e.get("sample_id").and_then(Value::f64).unwrap_or(-1.0);
        let s = e.get("rt_shift_min").and_then(Value::f64).unwrap_or(0.0);
        if i >= 0.0 {
            let i = i as usize;
            if out.len() <= i {
                out.resize(i + 1, 0.0);
            }
            out[i] = s;
        }
    }
    Ok(out)
}

/// The windows document (either shape) with every window moved by the shift of its sample (`file`): `a`, `b`, `t0` and `t1` of `line`, `noise`,
/// `splits`. A window of a sample with no shift is written as it came. When any sample has a shift, every window also gains `KEY` (all the shifts).
pub fn windows_text(windows: &str, evidence: &str) -> Result<String> {
    let shifts = shifts_of(evidence)?;
    let mut doc = parse(windows.as_bytes())
        .map_err(|_| Error::new("err.manint.windows").with("file", "windows"))?;
    let list = match &mut doc {
        Value::Obj(m) => m.iter_mut().find(|(k, _)| k == "windows").map(|(_, v)| v),
        v => Some(v),
    };
    let any = shifts.iter().any(|s| *s != 0.0);
    if let Some(Value::Arr(ws)) = list {
        for w in ws.iter_mut() {
            if let (true, Value::Obj(m)) = (any, &mut *w) {
                m.retain(|(k, _)| k != KEY);
                m.push((
                    KEY.to_string(),
                    Value::Arr(shifts.iter().map(|s| Value::Num(*s)).collect()),
                ));
            }
            let f = w.get("file").and_then(Value::f64).unwrap_or(-1.0);
            let s = if f >= 0.0 {
                shifts.get(f as usize).copied().unwrap_or(0.0)
            } else {
                0.0
            };
            if s != 0.0 {
                move_window(w, s);
            }
        }
    }
    let mut o = Out::default();
    write_value(&mut o, &doc);
    Ok(o.0)
}

fn move_window(w: &mut Value, s: f64) {
    let Value::Obj(m) = w else { return };
    let mv = |v: &mut Value| {
        if let Value::Num(x) = v {
            *x = round(*x + s, 6);
        }
    };
    for (k, v) in m.iter_mut() {
        match (k.as_str(), v) {
            ("a" | "b", v) => mv(v),
            ("noise" | "splits", Value::Arr(a)) => a.iter_mut().for_each(mv),
            ("line", Value::Arr(a)) => {
                // [t0, y0, t1, y1]: only the times move
                for (j, x) in a.iter_mut().enumerate() {
                    if j % 2 == 0 {
                        mv(x);
                    }
                }
            }
            _ => {}
        }
    }
}

/// The table (`manint::table_text` CSV, with or without the ion columns) with the last column `rt_shift_min`: the shift of the row's sample
/// (`sample_id`), empty where there is none (a `sum` row).
pub fn column_text(csv: &str, evidence: &str) -> Result<String> {
    let shifts = shifts_of(evidence)?;
    let mut lines = csv.split_inclusive('\n');
    let Some(head) = lines.next() else {
        return Ok(String::new());
    };
    let at = head
        .trim_end()
        .split(',')
        .position(|c| c == "sample_id")
        .ok_or_else(|| Error::new("err.manint.channel"))?;
    let mut out = format!("{},{COLUMN}\n", head.trim_end_matches(['\r', '\n']));
    for l in lines {
        let body = l.trim_end_matches(['\r', '\n']);
        let cell = field(body, at)
            .parse::<usize>()
            .ok()
            .and_then(|i| shifts.get(i))
            .map_or(String::new(), |s| format!("{s}"));
        out += &format!("{body},{cell}\n");
    }
    Ok(out)
}

/// The `n`-th field of a CSV line (quotes respected).
fn field(line: &str, n: usize) -> &str {
    let (mut k, mut start, mut quoted) = (0, 0, false);
    for (i, c) in line.char_indices() {
        match c {
            '"' => quoted = !quoted,
            ',' if !quoted => {
                if k == n {
                    return &line[start..i];
                }
                k += 1;
                start = i + 1;
            }
            _ => {}
        }
    }
    if k == n {
        &line[start..]
    } else {
        ""
    }
}

/// The table the app's op `manint` answers: `manint::table_text` (with the ion scale when `ions` is not empty), its windows moved by the reference
/// `rtref` (`MZ@RT[:SPAN]`) and its column `rt_shift_min` when that is not empty. The site makes the same three calls across its modules.
pub fn table_any(
    files: &str,
    windows: &str,
    sums: bool,
    ions: &str,
    rtref: &str,
) -> Result<String> {
    let table = |w: &str| match ions {
        "" => crate::manint::table_text(files, w, sums),
        i => crate::manint::table_text_ions(files, w, sums, i),
    };
    if rtref.is_empty() {
        return table(windows);
    }
    let ev = evidence_text(files, rtref)?;
    column_text(&table(&windows_text(windows, &ev)?)?, &ev)
}

#[cfg(test)]
#[path = "manint_rtref_tests.rs"]
mod tests;
