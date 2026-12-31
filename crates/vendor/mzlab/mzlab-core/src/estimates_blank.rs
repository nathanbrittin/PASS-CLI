//! The blank level per m/z band of `estimate` (`blank` member of `estimate/1`). The files whose role is `blank` (from a `samples/1` document or, without
//! one, proposed from the file names) each carry `bands` (`mzlab_feat::params_bands`: count and median height of their features per band of `width` Da);
//! per band the median over the blank files of those medians is the blank level, with the lowest and highest file, the files and the features behind it.
//! Evidence only: no plan step has a per-band parameter, so nothing is proposed for `--set` and `choices` says so. Same bytes in the CLI, the app and the site.

use crate::error::{Error, Result};
use crate::json::{self, Value};
use crate::jsonb::{text, write, Obj};
use crate::samples;

fn median(v: &mut [f64]) -> f64 {
    crate::sortc::by(v, |a, b| crate::sortc::asc_nan_last(*a, *b));
    let n = v.len();
    if n % 2 == 1 {
        v[n / 2]
    } else {
        (v[n / 2 - 1] + v[n / 2]) / 2.0
    }
}

/// A name without folders and the extension, for matching a file of the estimates to a sample.
fn stem(name: &str) -> &str {
    let base = name.rsplit(['/', '\\']).next().unwrap_or(name);
    base.rsplit_once('.').map_or(base, |(s, _)| s)
}

/// The names of the blank files among `names` and where the roles came from (`samples` or `names`).
fn blank_names<'a>(
    names: &[&'a str],
    given: Option<&Value>,
) -> Result<(Vec<&'a str>, &'static str)> {
    let (roles, source): (Vec<(String, String)>, _) = match given.filter(|g| !g.is_null()) {
        Some(g) => {
            let list = samples::from_json(write(g).as_bytes())?;
            (
                list.into_iter().map(|s| (s.file, s.kind)).collect(),
                "samples",
            )
        }
        None => {
            let files: Vec<(String, String, String)> = names
                .iter()
                .map(|n| (n.to_string(), String::new(), String::new()))
                .collect();
            (
                samples::propose(&files)
                    .into_iter()
                    .map(|s| (s.file, s.kind))
                    .collect(),
                "names",
            )
        }
    };
    let is_blank = |n: &str| {
        roles
            .iter()
            .find(|(f, _)| f == n)
            .or_else(|| roles.iter().find(|(f, _)| stem(f) == stem(n)))
            .is_some_and(|(_, k)| k == "blank")
    };
    Ok((
        names.iter().copied().filter(|n| is_blank(n)).collect(),
        source,
    ))
}

/// Per band (lower edge in thousandths of a Da, to key it): the median of each blank file and the features behind them.
type Bands = std::collections::BTreeMap<i64, (Vec<f64>, f64)>;

/// The rows of the `bands` of the blank files of `list`, put together per band.
fn gather(list: &[Value], blanks: &[&str]) -> Bands {
    let mut by = Bands::new();
    for e in list {
        let name = e.get("file").and_then(Value::str).unwrap_or("");
        let Some(b) = e.get("bands").filter(|_| blanks.contains(&name)) else {
            continue;
        };
        for r in b.get("rows").map_or(&[][..], Value::arr) {
            if let [lo, n, m] = r.arr().iter().filter_map(Value::f64).collect::<Vec<_>>()[..] {
                let slot = by.entry((lo * 1000.0).round() as i64).or_default();
                slot.0.push(m);
                slot.1 += n;
            }
        }
    }
    by
}

/// The band objects: median over the files with the range, then how far each sits above the typical band (the median of the medians).
fn band_values(by: Bands, width: f64) -> Vec<Value> {
    let rows: Vec<(f64, f64, usize, f64, f64, f64)> = by
        .into_iter()
        .map(|(k, (mut ms, n))| {
            let lo = k as f64 / 1000.0;
            let min = ms.iter().copied().fold(f64::MAX, f64::min);
            let max = ms.iter().copied().fold(f64::MIN, f64::max);
            (lo, n, ms.len(), median(&mut ms), min, max)
        })
        .collect();
    let mut all: Vec<f64> = rows.iter().map(|r| r.3).collect();
    let typical = if all.is_empty() {
        0.0
    } else {
        median(&mut all)
    };
    rows.into_iter()
        .map(|(lo, n, files, med, min, max)| {
            let ratio = if typical > 0.0 {
                (med / typical * 100.0).round() / 100.0
            } else {
                0.0
            };
            Obj::new()
                .n("lo", lo)
                .n("hi", lo + width)
                .i("files", files as i64)
                .n("features", n)
                .n("median", med)
                .n("min", min)
                .n("max", max)
                .n("vs_typical", ratio)
                .done()
        })
        .collect()
}

/// `{"files": [estimates/1 ...], "samples": samples/1 or null}` -> the `blank` member (text, one line).
pub fn route(body: &str) -> Result<String> {
    let v = json::parse(body.as_bytes())?;
    let list = match v.get("files") {
        Some(Value::Arr(a)) if !a.is_empty() => a,
        _ => {
            return Err(Error::new("err.flow.shape")
                .with("path", "files")
                .with("expected", "a non-empty array"))
        }
    };
    let names: Vec<&str> = list
        .iter()
        .filter_map(|e| e.get("bands").and(e.get("file")).and_then(Value::str))
        .collect();
    let (blanks, source) = blank_names(&names, v.get("samples"))?;
    // the width the files were cut with (they all carry the same), blank or not
    let width = list
        .iter()
        .find_map(|e| e.get("bands")?.get("width")?.f64())
        .unwrap_or(0.0);
    let bands = band_values(gather(list, &blanks), width);
    let choice = |what: &str, why: &str| {
        Obj::new()
            .put("what", text(what))
            .put("why", text(why))
            .done()
    };
    let mut choices = vec![choice(
        "blank bands",
        "evidence only: no step of a plan has a per-band blank level or floor, so no --set line is proposed; vs_typical is the band median over the median of the bands",
    )];
    if blanks.is_empty() {
        choices.push(choice(
            "blank files",
            "no file has the role blank (samples file or names): there are no bands",
        ));
    }
    let doc = Obj::new()
        .n("width", width)
        .put("roles", text(source))
        .put(
            "files",
            Value::Arr(blanks.iter().map(|n| text(n)).collect()),
        )
        .put("bands", Value::Arr(bands))
        .put("choices", Value::Arr(choices))
        .done();
    Ok(write(&doc) + "\n")
}
