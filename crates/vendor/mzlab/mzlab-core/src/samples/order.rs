//! Puts the files of a samples document (`samples/1`) in the order of the files of a table, matched by file name: the readers of the
//! roles pair the samples with the files by position, so every step that holds a table calls `order_like` first (`docs/agenti/samples.md`).
//! Also the order of the injections from the start times (`Sample::follow_start`): an order nobody gave is 0, never the order of the names.

use super::json::bad;
use super::Sample;
use crate::error::Result;
use crate::json::{parse, write_value, Out, Value};
pub(super) use crate::runname::{base, stem};

/// Which sample (by index of `files`) each table name takes (`usize::MAX` = none) and which samples were taken: the exact names first, so that `S1` never
/// takes the place of `S1.5`, then the names without the extensions of `runname::EXT`.
pub(super) fn pair(files: &[String], names: &[String]) -> (Vec<usize>, Vec<bool>) {
    let mut used = vec![false; files.len()];
    let mut pick = vec![usize::MAX; names.len()];
    for exact in [true, false] {
        for (i, n) in names.iter().enumerate() {
            if pick[i] != usize::MAX {
                continue;
            }
            let n = base(n);
            let hit = (0..files.len()).find(|&k| {
                !used[k]
                    && if exact {
                        files[k] == n
                    } else {
                        stem(&files[k]) == stem(n)
                    }
            });
            if let Some(k) = hit {
                used[k] = true;
                pick[i] = k;
            }
        }
    }
    (pick, used)
}

/// `text` with its files in the order of `names` (the files of the table, with or without folders and the extensions of `runname::EXT`); the other fields are kept.
/// The same text when the order is already that one, or when `names` is empty or has an empty name (a table that does not record its files).
/// A name with no sample, or a sample naming no file of the table, is `error.badSamples` with the name in `file`.
pub fn order_like(text: &str, names: &[String]) -> Result<String> {
    if names.is_empty() || names.iter().any(|n| base(n).is_empty()) {
        return Ok(text.to_string());
    }
    let mut doc = parse(text.as_bytes())?;
    let Value::Obj(fields) = &mut doc else {
        return Err(bad());
    };
    let Some((_, Value::Arr(rows))) = fields.iter_mut().find(|(k, _)| k == "samples") else {
        return Err(bad());
    };
    let file = |v: &Value| base(v.get("file").and_then(|x| x.str()).unwrap_or("")).to_string();
    let files: Vec<String> = rows.iter().map(file).collect();
    let (pick, used) = pair(&files, names);
    if let Some(i) = pick.iter().position(|&k| k == usize::MAX) {
        return Err(bad().with("file", base(&names[i])));
    }
    if let Some(k) = used.iter().position(|u| !u) {
        return Err(bad().with("file", &files[k]));
    }
    if pick.iter().enumerate().all(|(i, &k)| i == k) {
        return Ok(text.to_string());
    }
    let mut old = std::mem::take(rows);
    *rows = pick
        .iter()
        .map(|&k| std::mem::replace(&mut old[k], Value::Null))
        .collect();
    let mut o = Out::default();
    write_value(&mut o, &doc);
    Ok(o.0)
}

/// Seconds of an ISO 8601 date and time, and whether it says its distance from UTC (then the seconds are UTC); None for any other text.
fn instant(t: &str) -> Option<(f64, bool)> {
    let t = t.trim();
    let (date, rest) = (t.get(..10)?, t.get(11..)?);
    if !matches!(t.as_bytes()[10], b'T' | b' ') {
        return None;
    }
    let whole = |s: &str, lo: i64, hi: i64| -> Option<i64> {
        let digits = !s.is_empty() && s.bytes().all(|c| c.is_ascii_digit());
        let n = digits.then(|| s.parse().ok()).flatten()?;
        (lo..=hi).contains(&n).then_some(n)
    };
    let part = |s: &str, sep: char| s.split(sep).map(String::from).collect::<Vec<_>>();
    let [y, m, d] = part(date, '-').try_into().ok()?;
    let (y, m, d) = (whole(&y, 1, 9999)?, whole(&m, 1, 12)?, whole(&d, 1, 31)?);
    let at = rest.find(['Z', '+', '-']).unwrap_or(rest.len());
    let (clock, zone) = rest.split_at(at);
    let clock = part(clock, ':');
    let (h, min) = (whole(clock.first()?, 0, 23)?, whole(clock.get(1)?, 0, 59)?);
    let sec = match clock.get(2) {
        None => 0.0,
        Some(s) if s.starts_with(|c: char| c.is_ascii_digit()) => {
            s.parse::<f64>().ok().filter(|x| *x < 61.0)?
        }
        Some(_) => return None,
    };
    let offset = match zone {
        "" | "Z" => 0,
        z => {
            let digits: String = z[1..].chars().filter(|c| *c != ':').collect();
            let (h, m) = (digits.get(..2)?, digits.get(2..).filter(|m| !m.is_empty()));
            let away = whole(h, 0, 14)? * 60 + m.map_or(Some(0), |m| whole(m, 0, 59))?;
            if z.starts_with('-') {
                -away
            } else {
                away
            }
        }
    };
    // days since 1970-01-01 of the Gregorian calendar, with the year starting in March
    let (y, m) = if m > 2 { (y, m - 3) } else { (y - 1, m + 9) };
    let days = y * 365 + y / 4 - y / 100 + y / 400 + (m * 153 + 2) / 5 + d - 1 - 719_468;
    let seconds = days * 86_400 + h * 3600 + (min - offset) * 60;
    Some((seconds as f64 + sec, !zone.is_empty()))
}

/// Why the start times give no order, with the files it is about.
pub type NoOrder = (&'static str, Vec<String>);

impl Sample {
    /// Whether every file has a place of its own in the run: 0 is a place nobody knows.
    pub fn in_run_order(list: &[Sample]) -> bool {
        let mut places: Vec<u32> = list.iter().map(|s| s.order).collect();
        crate::sortc::slice_ord(&mut places);
        places.first().is_some_and(|p| *p > 0) && places.windows(2).all(|w| w[0] != w[1])
    }

    /// Numbers the files by their start time (`acquired`), 1 for the first. When the times cannot say it, every place is 0 and the answer says why:
    /// `missing` (files without a time), `zone` (some say their distance from UTC and these do not) or `equal` (files with one time).
    pub fn follow_start(list: &mut [Sample]) -> Option<NoOrder> {
        let times: Vec<Option<(f64, bool)>> = list
            .iter()
            .map(|s| s.acquired.as_deref().and_then(instant))
            .collect();
        let named = |f: &dyn Fn(usize) -> bool| -> Vec<String> {
            let of = (0..times.len()).filter(|&k| f(k));
            of.map(|k| list[k].file.clone()).collect()
        };
        let missing = named(&|k| times[k].is_none());
        let known: Vec<(f64, bool)> = times.iter().flatten().copied().collect();
        let local = named(&|k| times[k].is_some_and(|t| !t.1));
        let twice = |t: f64| known.iter().filter(|o| o.0 == t).count() > 1;
        let equal = named(&|k| times[k].is_some_and(|t| twice(t.0)));
        let why = if !missing.is_empty() {
            Some(("missing", missing))
        } else if !local.is_empty() && local.len() < list.len() {
            Some(("zone", local))
        } else {
            Some(("equal", equal)).filter(|w| !w.1.is_empty())
        };
        for (s, t) in list.iter_mut().zip(&times) {
            s.order = match (&why, t) {
                (None, Some(t)) => 1 + known.iter().filter(|o| o.0 < t.0).count() as u32,
                _ => 0,
            };
        }
        why
    }
}
