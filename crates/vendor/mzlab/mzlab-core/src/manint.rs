//! The table of the integrations the user drew by hand on transition / SIM traces: one row per integration window (sample × channel × peak), grouped
//! by channel so a column of areas pastes into a sheet, an optional `sum` row of the areas per channel. The columns are the ones on screen (the method's
//! name of the channel is not written: the channel is its m/z); the apex RT and the area sit right after the name the user gave (apex first). The engine measures every window again from
//! the traces, so the site (`mzlab-wasm` `manual_table`), the app (`rpc.rs` op `manint`) and `mzlab-cli peak table` write the same bytes.
//! Baselines as the Data view draws them: `zero`, `line` (`baseline::peak_area`) and `edges` (the page's line between the 3-point means of the edges).
//! `time_min` (right after the sample) is the time point of the sample in minutes: the file's `time` when the list gives one (`null` = none, as a user
//! who emptied the cell), else the one the name carries (`samples::role_and_minutes`, none for a blank); empty when unknown.
//! Traces the page supplies itself (a chromatogram, an XIC, a DAD trace) may carry `panel`, `label`, `unit` and, per file, `conc` / `conc_unit`, and a window
//! `corr`: then the five columns `EXT_HEAD` follow `origin` (otherwise the bytes are the ones above, unchanged).
//! A window with `splits` gives one row per part (`valley::parts`, drop lines on the window's line, `overlap` = `drop`, `pv` = Hp/Hv).

use crate::baseline::{peak_area, Baseline};
use crate::error::{Error, Result};
use crate::json::{parse, Value};
use crate::numfmt::sci;
use crate::peakq_lr::near_idx;
use crate::valley;

#[path = "manint_snr.rs"]
mod snr;
use snr::snr_of;
pub use snr::FOLLOW_SN;

/// The baselines a window can name (`baseline::MODES`).
pub const BASELINES: [&str; 3] = ["zero", "edges", "line"];
/// The header of the table.
pub const HEAD: &str =
    "channel,sample,time_min,label,apex_rt_min,area,start_min,end_min,height,snr,baseline,overlap,pv,origin,sample_id,file,shift_min\n";
/// The longest name the user gives a window (characters), as the page's input allows.
pub const LABEL_MAX: usize = 40;

/// One measured window.
#[derive(Clone, Copy)]
struct Row {
    tr: usize,
    below: Option<f64>,
    /// The baseline as `[t0, y0, t1, y1]` (`None`: `edges`) and the noise zone the window names, for the optional figure columns.
    bl: Option<[f64; 4]>,
    zone: Option<[f64; 2]>,
    file: usize,
    a: f64,
    b: f64,
    apex: f64,
    area: f64,
    height: f64,
    snr: Option<f64>,
    eng: (Option<f64>, bool), // the `sn` an `--auto` window carries; whether a shape gate forced it
    base: &'static str,
    /// A part of a window split at its valleys, with its Hp/Hv.
    drop: bool,
    pv: Option<f64>,
    /// The name of the row (the window's, or the one given for this sample alone), a place in the names of the table.
    label: usize,
    /// How the row came to be: `manual` (drawn there), `applied` (the window of another sample, same edges), `shifted` (the same window moved so the apex
    /// found there falls in it), `no_peak` (applied, but no peak at the apex search: hidden nothing, blocked nothing).
    origin: &'static str,
    /// The `ionratio` group of the row (`manint_ionratio`), filled once all the rows are measured.
    ion: ionratio::Ion,
    /// The start of the window all the rows of a peak come from: rows are ordered by channel, this, then sample.
    gkey: f64,
    /// What the apex search found for a window applied to another sample (empty otherwise): the shift, also a refused one (`too_far`), and the shape.
    found: Option<follow::Found>,
    /// The window kept its edges and cuts the peak of this sample: the part left out, 0..1 (`follow::cut_of`).
    cut: Option<f64>,
}

impl Row {
    /// Whether the row can be an ion of a ratio: a window without a peak (`no_peak`) holds only background, and `quant targets` judges none either.
    fn has_peak(&self) -> bool {
        self.area > 0.0 && self.origin != "no_peak"
    }
}

/// A sample: its name without `.mzML`, its channels, its time point in minutes, the file name as given (the `file` column) and its role (`kind` of the
/// file, else the one its name carries: `samples::table_kind_of_name`).
type Sample = (String, Vec<Trace>, Option<f64>, String, String);
/// A channel group with its label and name.
type Channel = (Key, String, String);

/// The name of a sample: its file name without `.mzML`.
pub fn sample_of(name: &str) -> &str {
    let n = name.len();
    if n > 5 && name.is_char_boundary(n - 5) && name[n - 5..].eq_ignore_ascii_case(".mzml") {
        &name[..n - 5]
    } else {
        name
    }
}

/// The baseline of a window: `baseline` (absent = `baseline::DEFAULT`) and, for `line`, `line` = `[t0, y0, t1, y1]`.
fn baseline_of(w: &Value, shift: f64) -> Result<Baseline> {
    let name = w
        .get("baseline")
        .and_then(Value::str)
        .unwrap_or(crate::baseline::DEFAULT.name());
    let bad = || Error::new("err.manint.baseline").with("baseline", name);
    match name {
        "zero" => Ok(Baseline::Zero),
        "edges" => Ok(Baseline::Edges),
        "line" => match nums(w.get("line"))[..] {
            [t0, y0, t1, y1] if [t0, y0, t1, y1].iter().all(|v| v.is_finite()) => {
                Ok(Baseline::Line {
                    t0: t0 + shift,
                    y0,
                    t1: t1 + shift,
                    y1,
                })
            }
            _ => Err(bad()),
        },
        _ => Err(bad()),
    }
}

/// The time point of a sample in minutes: the `time` of the file (a number, or `null` for none), else the one its name carries.
fn time_of(f: &Value, name: &str) -> Option<f64> {
    match f.get("time") {
        Some(t) => t.f64().filter(|m| m.is_finite() && *m >= 0.0),
        None => crate::samples::role_and_minutes(name).1,
    }
}

/// What the `file` column says of the file `f`: its `source` (the file or folder the user opened, when `name` is the mzML name its sample is listed under), else `name`.
pub(crate) fn source_of<'a>(f: &'a Value, name: &'a str) -> &'a str {
    let given = f.get("source").and_then(Value::str);
    given.filter(|s| !s.is_empty()).unwrap_or(name)
}

/// Minutes as written in the table: three decimals at most, no trailing zeros (`90`, `1.5`), empty when unknown.
fn minutes_text(m: Option<f64>) -> String {
    m.map_or(String::new(), |v| crate::specwrite::rounded(v, 3))
}

/// The samples of `files` (name without `.mzML`, channels) and the channels in the order they first appear, with their label and name.
fn samples_and_keys(files: &str) -> Result<(Vec<Sample>, Vec<Channel>)> {
    samples_and_keys_of(&parse(files.as_bytes())?)
}

fn samples_and_keys_of(list: &Value) -> Result<(Vec<Sample>, Vec<Channel>)> {
    let mut samples = Vec::with_capacity(list.arr().len());
    for (file, f) in list.arr().iter().enumerate() {
        let name = f.get("name").and_then(Value::str).unwrap_or("");
        let channels = f.get("transitions").unwrap_or(&Value::Null);
        // Validate before nums can turn a missing observation into a measured zero.
        // Reject the request as a unit: skipping a channel would renumber later windows.
        for (tr, channel) in channels.arr().iter().enumerate() {
            match (channel.get("rt"), channel.get("y")) {
                (Some(Value::Arr(rt)), Some(Value::Arr(y)))
                    if rt.len() == y.len()
                        && rt
                            .iter()
                            .chain(y)
                            .all(|x| x.f64().is_some_and(f64::is_finite)) => {}
                _ => {
                    return Err(Error::new("err.manint.channel")
                        .with("file", file)
                        .with("tr", tr))
                }
            }
        }
        let conc = f.get("conc").and_then(Value::f64).filter(|v| v.is_finite());
        let unit = f.get("conc_unit").and_then(Value::str).unwrap_or("");
        samples.push((
            sample_of(name).to_string(),
            traces(channels, conc, unit),
            time_of(f, name),
            source_of(f, name).to_string(),
            f.get("kind").and_then(Value::str).map_or_else(
                || crate::samples::table_kind_of_name(name).to_string(),
                str::to_string,
            ),
        ));
    }
    trace::split_polarities(&mut samples);
    let mut keys: Vec<Channel> = Vec::new();
    let mut key_idx: std::collections::HashMap<Key, usize> = std::collections::HashMap::new();
    for (_, trs, _, _, _) in &samples {
        for tr in trs {
            let k = key_of(tr);
            if !key_idx.contains_key(&k) {
                key_idx.insert(k.clone(), keys.len());
                keys.push((k, label_of(tr), tr.name.clone()));
            }
        }
    }
    Ok((samples, keys))
}

/// The name the user gave a window: no control characters, trimmed, at most `LABEL_MAX` characters.
fn label_of_window(w: &Value) -> String {
    clean_label(w.get("label").and_then(Value::str).unwrap_or(""))
}

/// The name of a window cleaned as `label_of_window` does.
fn clean_label(s: &str) -> String {
    let s: String = s.chars().filter(|c| !c.is_control()).collect();
    s.trim()
        .chars()
        .take(LABEL_MAX)
        .collect::<String>()
        .trim_end()
        .to_string()
}

/// The channel of a window and its edges (in order): (file, trace, a, b).
fn channel_of<'a>(w: &Value, samples: &'a [Sample]) -> Result<(usize, &'a Trace, f64, f64)> {
    let num = |k: &str| w.get(k).and_then(Value::f64);
    let (fi, ti, a, b) = (num("file"), num("tr"), num("a"), num("b"));
    let tr = fi
        .zip(ti)
        .and_then(|(f, t)| samples.get(f as usize).and_then(|s| s.1.get(t as usize)));
    match (tr, a, b) {
        (Some(tr), Some(a), Some(b)) if tr.t.len() >= 2 && a.is_finite() && b.is_finite() => {
            Ok((fi.unwrap_or(0.0) as usize, tr, a.min(b), a.max(b)))
        }
        _ => Err(Error::new("err.manint.channel")),
    }
}

/// Where one row's window sits: the sample, the channel's place in its list, and the edges in order, with how it came to be and the start of the
/// window its peak group comes from.
#[derive(Clone, Copy)]
struct Item {
    w: usize,
    file: usize,
    tr: usize,
    a: f64,
    b: f64,
    shift: f64,
    origin: &'static str,
    gkey: f64,
    found: Option<follow::Found>,
}

/// One window measured on its channel: (the place of the channel in `keys`, a row, or a row per part when `splits` cuts it). `w` is the window
/// the item comes from (the source's, for a window applied to another sample: its baseline and name, never its drop lines).
fn measure(
    it: &Item,
    w: &Value,
    label: usize,
    samples: &[Sample],
    key_idx: &std::collections::HashMap<Key, usize>,
) -> Result<Vec<(usize, Row)>> {
    let (file, tr, a, b) = (it.file, &samples[it.file].1[it.tr], it.a, it.b);
    let (base, cut) = follow::base_and_cut(it, w, samples)?;
    let (bl, zone) = fig::inputs(base, w, it.file);
    let ch = key_idx.get(&key_of(tr)).copied().unwrap_or(0);
    let row =
        |a: f64, b: f64, apex: f64, area: f64, height: f64, pv: Option<f64>, drop: bool| Row {
            tr: it.tr,
            below: None,
            bl,
            zone,
            file,
            a,
            b,
            apex,
            area,
            height,
            snr: snr_of(tr, a, b),
            eng: fig::engine_of(w),
            base: base.name(),
            drop,
            pv,
            label,
            origin: it.origin,
            gkey: it.gkey,
            found: it.found,
            cut,
            ion: ionratio::Ion::default(),
        };
    let (lo, hi) = (near_idx(&tr.t, a), near_idx(&tr.t, b));
    // Measure S/N and export the same sample limits used by the area integrator.
    let (a, b) = (tr.t[lo], tr.t[hi]);
    let cuts: Vec<usize> = if it.origin == "manual" {
        nums(w.get("splits"))
            .iter()
            .filter(|s| s.is_finite())
            .map(|&s| near_idx(&tr.t, s))
            .filter(|&k| k > lo && k < hi)
            .collect()
    } else {
        Vec::new()
    };
    if cuts.is_empty() {
        let (area, height, apex, below) = match peak_area(&tr.t, &tr.y, a, b, base) {
            Some([area, below, height, apex]) => (area, height, apex, Some(below)),
            None => {
                let [area, height, apex] = edges_area(&tr.t, &tr.y, a, b);
                (area, height, apex, None)
            }
        };
        let mut r = row(a, b, apex, area, height, None, false);
        r.below = below;
        return Ok(vec![(ch, r)]);
    }
    let line = drop_line(base, tr, lo, hi);
    let parts = valley::parts_on(&tr.t, &tr.y, lo, hi, &cuts, line);
    let n = parts.len();
    Ok(parts
        .iter()
        .enumerate()
        .map(|(j, p)| {
            let (pa, pb) = (
                if j == 0 { a } else { tr.t[p.lo] },
                if j + 1 == n { b } else { tr.t[p.hi] },
            );
            (
                ch,
                row(pa, pb, tr.t[p.apex], p.area * 60.0, p.height, p.pv, true),
            )
        })
        .collect())
}

/// The valleys where the window `window` (JSON, as one window of `table_text`) splits at `depth` (`valley::valleys` on the trace minus the line the
/// parts would share): `{"splits":[MIN,...]}`, times of the points of the trace.
pub fn valleys_text(files: &str, window: &str, depth: f64) -> Result<String> {
    let (samples, _) = samples_and_keys(files)?;
    let w = parse(window.as_bytes())?;
    let (_, tr, a, b) = channel_of(&w, &samples)?;
    let (lo, hi) = (near_idx(&tr.t, a), near_idx(&tr.t, b));
    let line = drop_line(baseline_of(&w, 0.0)?, tr, lo, hi);
    let z = crate::baseline::floor(&tr.y);
    let d: Vec<f64> =
        tr.t.iter()
            .zip(&tr.y)
            .map(|(&t, &y)| y - line.at(t, z).unwrap_or(0.0))
            .collect();
    let at: Vec<String> = valley::valleys(&d, lo, hi, depth)
        .iter()
        .map(|&k| format!("{}", tr.t[k]))
        .collect();
    Ok(format!("{{\"splits\":[{}]}}", at.join(",")))
}

#[path = "manint_trace.rs"]
mod trace;
use trace::{key_of, label_of, nums, traces, Key, Trace};
#[path = "manint_doc.rs"]
mod doc;
pub use doc::{windows_doc, windows_list};
/// The table for `files` (JSON `[{"name", "source"?, "transitions"}]`, `source` as in `source_of`, `transitions` as `/api/mrm` gives them) and `windows` (JSON `[{"file", "tr", "a", "b",
/// "baseline"?, "line"?, "label"?, "splits"?}]`: index of the file, index of its transition, the edges in min, the name the user gave the window, last
/// column, the times of its drop lines; `follow` windows may carry `max_shift`, min). `windows` may also be `{"windows": [...], "columns": [...],
/// "max_shift": MIN}`: `max_shift` is then the default of every `follow` window that has none of its own.
/// Channels in the order they first appear in the files, the windows of a channel by file then start; `sums` adds after each channel a row `sum` with the sum of its areas. `err.manint.channel` for a window
/// that names no channel or no times, `err.manint.baseline` for an unknown baseline or a `line` without its four numbers.
pub fn table_text(files: &str, windows: &str, sums: bool) -> Result<String> {
    table_with(files, windows, sums, &csv::NoExtra)
}

/// `table_text` with the ion scale of `ions` (`manint_ions`: `{"samples":[{"scan_type"?, method values?, "traces"?}]}`): the columns `IONS_HEAD` are
/// appended after every other column; the cps columns are the bytes of `table_text`. In the site it is in the `.wasm` `raw` (`mzlab-raw-wasm`).
pub fn table_text_ions(files: &str, windows: &str, sums: bool, ions: &str) -> Result<String> {
    table_with(files, windows, sums, &ions::Ions::parse(ions)?)
}

/// The rows, the name of each window (by place) and its correction note.
type Measured = (Vec<(usize, Row)>, Vec<String>, Vec<String>);

/// Every window measured, with the name of each (by place) and its correction note.
fn measure_all(
    list: &Value,
    items: &[Item],
    samples: &[Sample],
    keys: &[Channel],
) -> Result<Measured> {
    let key_idx: std::collections::HashMap<Key, usize> = keys
        .iter()
        .enumerate()
        .map(|(i, (k, _, _))| (k.clone(), i))
        .collect();
    let mut rows: Vec<(usize, Row)> = Vec::with_capacity(items.len());
    let mut labels: Vec<String> = Vec::with_capacity(items.len());
    // the correction note of each window, by the same place as its name
    let mut corrs: Vec<String> = Vec::with_capacity(items.len());
    for it in items {
        let w = &list.arr()[it.w];
        // the name of the window, or the one given for this sample alone (`names`: {"<sample>": name})
        let own_name = w
            .get("names")
            .and_then(|n| n.get(&it.file.to_string()))
            .and_then(Value::str);
        let label = own_name.map_or_else(|| label_of_window(w), clean_label);
        labels.push(label);
        corrs.push(clean_label(
            w.get("corr").and_then(Value::str).unwrap_or(""),
        ));
        rows.extend(measure(it, w, labels.len() - 1, samples, &key_idx)?);
    }
    Ok((rows, labels, corrs))
}

fn table_with<X: csv::Extra>(files: &str, windows: &str, sums: bool, extra: &X) -> Result<String> {
    let (samples, keys) = samples_and_keys(files)?;
    let doc = parse(windows.as_bytes())?;
    let (list, cols) = fig::split(&doc, X::AUTO)?;
    let items = follow::items_of(list, &samples, follow::max_shift(&doc)?)?;
    let (mut rows, labels, corrs) = measure_all(list, &items, &samples, &keys)?;
    crate::sortc::by(&mut rows, |x, y| {
        x.0.cmp(&y.0)
            .then(x.1.gkey.total_cmp(&y.1.gkey))
            .then(x.1.file.cmp(&y.1.file))
            .then(x.1.a.total_cmp(&y.1.a))
    });
    if cols.ion {
        ionratio::fill(&mut rows, &samples, &keys);
        simratio::fill(&mut rows, &labels, &samples, &keys);
    }
    let names: (&[String], &[String]) = (&labels, &corrs);
    Ok(csv_text(&rows, names, &keys, &samples, sums, cols, extra))
}

#[path = "manint_edges.rs"]
mod edges;
use edges::{drop_line, edge3, edges_area};
pub use edges::{edges_json, edges_measure, EdgesMeasure};
#[path = "manint_csv.rs"]
mod csv;
use csv::csv_text;
pub use csv::{EXT_HEAD, SHAPE_HEAD};
#[path = "manint_ions.rs"]
mod ions;
pub use ions::{choices_text, IONS_HEAD};
#[cfg(test)]
#[path = "manint_ionratio_tests.rs"]
mod ionratio_tests;
#[cfg(test)]
#[path = "manint_ions_tests.rs"]
mod ions_tests;
pub use fig::{auto_summary, AUTO_HEAD};
pub use fig::{
    CUT_EDGE, DEFINITIONS_JSON, FIG_HEAD, NEGATIVE_AREA, QUALITY_HEAD, SN_HEAD, STATE_HEAD,
};
#[path = "compound.rs"]
mod compound;
#[path = "manint_fig.rs"]
mod fig;
#[path = "manint_ionratio.rs"]
mod ionratio;
#[path = "manint_simratio.rs"]
mod simratio;
pub use compound::{role_rank, same_compound};
use fig::Cols;
pub use ionratio::{eu_tol, IONRATIO_HEAD, TOL_2021_808};
#[path = "manint_follow.rs"]
mod follow;
#[path = "manint_level.rs"]
mod level;
pub use follow::follow_text;
#[path = "manint_auto.rs"]
mod auto;
pub use auto::{auto_text, NO_CHANNEL};
#[cfg(test)]
#[path = "manint_auto_tests.rs"]
mod auto_tests;
#[cfg(test)]
#[path = "manint_bounds_tests.rs"]
mod bounds_tests;
#[cfg(test)]
#[path = "manint_edges_tests.rs"]
mod edges_tests;
#[cfg(test)]
#[path = "manint_ext_tests.rs"]
mod ext_tests;
#[cfg(test)]
#[path = "manint_nopeak_tests.rs"]
mod nopeak_tests;
#[cfg(test)]
#[path = "manint_shift_tests.rs"]
mod shift_tests;
#[cfg(test)]
#[path = "manint_tests.rs"]
mod tests;
#[cfg(test)]
#[path = "manint_time_tests.rs"]
mod time_tests;
