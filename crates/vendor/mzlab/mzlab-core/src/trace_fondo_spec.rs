//! The text form of a background correction (`--background SPEC` of the CLI, the same words the site shows) and its application to a list of samples
//! (`[{"name","transitions":[{"rt":[..],"y":[..],..}]}]`, the input of `peak table`). Every automatic choice is returned as a log line.
use crate::json::{parse, write_value, Out, Value};
use crate::trace_fondo::{apply, Fondo, Stat, ZONE_MIN};
use crate::trace_fondo_arpls::{DEFAULT_LAM, DEFAULT_RATIO};

/// SPEC grammar: `auto[:w=MIN][,zd=MIN]` (SNIP, default w=1, zone=0.5), `mean:A-B`, `median:A-B`, `line:A-B,C-D` (times in minutes).
pub const GRAMMAR: &str =
    "auto[:w=MIN,zd=MIN] | poly[:order=N,below=PCT,tol=T] | arpls[:lam=L,ratio=R] | mean:A-B | median:A-B | line:A-B,C-D";

fn num(s: &str, what: &str) -> Result<f64, String> {
    s.trim()
        .parse::<f64>()
        .ok()
        .filter(|v| v.is_finite() && *v >= 0.0)
        .ok_or_else(|| {
            format!("background {what} needs a number of minutes, 0 or more, not \"{s}\"")
        })
}

fn stretch(s: &str) -> Result<(f64, f64), String> {
    let (a, b) = s
        .split_once('-')
        .ok_or_else(|| format!("background stretch \"{s}\" needs the form A-B (minutes)"))?;
    let (a, b) = (num(a, "stretch start")?, num(b, "stretch end")?);
    if b < a {
        return Err(format!("background stretch {a}-{b} ends before it starts"));
    }
    Ok((a, b))
}

/// `poly[:order=N,below=PCT,tol=T]`: defaults order 3, 10 percent below, tolerance 0.001.
fn parse_poly(rest: &str) -> Result<Fondo, String> {
    let (mut order, mut below, mut tol) = (3u8, 10.0, 0.001);
    for kv in rest.split(',').filter(|s| !s.is_empty()) {
        let bad =
            || format!("background poly takes order=1..8, below=0..100 and tol>0, not \"{kv}\"");
        match kv.split_once('=') {
            Some(("order", v)) => {
                order = v
                    .trim()
                    .parse()
                    .ok()
                    .filter(|o| (1..=8).contains(o))
                    .ok_or_else(bad)?
            }
            Some(("below", v)) => {
                below = v
                    .trim()
                    .parse()
                    .ok()
                    .filter(|b| (0.0..=100.0).contains(b))
                    .ok_or_else(bad)?
            }
            Some(("tol", v)) => {
                tol = v
                    .trim()
                    .parse()
                    .ok()
                    .filter(|t: &f64| t.is_finite() && *t > 0.0)
                    .ok_or_else(bad)?
            }
            _ => return Err(bad()),
        }
    }
    Ok(Fondo::Poly { order, below, tol })
}

/// `arpls[:lam=L,ratio=R]`: defaults stiffness 1e5 (for a trace of 1000 points), stop 1e-6.
fn parse_arpls(rest: &str) -> Result<Fondo, String> {
    let (mut lam, mut ratio) = (DEFAULT_LAM, DEFAULT_RATIO);
    for kv in rest.split(',').filter(|s| !s.is_empty()) {
        let bad = || format!("background arpls takes lam>0 and ratio>0, not \"{kv}\"");
        let (k, v) = kv.split_once('=').ok_or_else(bad)?;
        let v = v.trim().parse().ok();
        let v = v
            .filter(|t: &f64| t.is_finite() && *t > 0.0)
            .ok_or_else(bad)?;
        match k {
            "lam" => lam = v,
            "ratio" => ratio = v,
            _ => return Err(bad()),
        }
    }
    Ok(Fondo::Arpls { lam, ratio })
}

/// Parses a SPEC (see `GRAMMAR`); the error names what is wrong.
pub fn parse_spec(spec: &str) -> Result<Fondo, String> {
    let (mode, rest) = spec.split_once(':').map_or((spec, ""), |(m, r)| (m, r));
    match mode {
        "auto" => {
            let (mut w, mut zd) = (1.0, None);
            for kv in rest.split(',').filter(|s| !s.is_empty()) {
                match kv.split_once('=') {
                    Some(("w", v)) => {
                        w = num(v, "w").and_then(|v| {
                            if v > 0.0 {
                                Ok(v)
                            } else {
                                Err("background w must be above 0".to_string())
                            }
                        })?
                    }
                    Some(("zd", v)) => zd = Some(num(v, "zd")?),
                    _ => {
                        return Err(format!(
                            "background auto takes w=MIN and zd=MIN, not \"{kv}\""
                        ))
                    }
                }
            }
            Ok(Fondo::Auto { w, zd })
        }
        "poly" => parse_poly(rest),
        "arpls" => parse_arpls(rest),
        "mean" | "median" => Ok(Fondo::Tract {
            stat: if mode == "mean" {
                Stat::Mean
            } else {
                Stat::Median
            },
            a: stretch(rest)?,
            b: None,
        }),
        "line" => {
            let (a, b) = rest
                .split_once(',')
                .ok_or("background line needs two stretches: line:A-B,C-D")?;
            Ok(Fondo::Tract {
                stat: Stat::Line,
                a: stretch(a)?,
                b: Some(stretch(b)?),
            })
        }
        _ => Err(format!("unknown background \"{spec}\": use {GRAMMAR}")),
    }
}

/// The wasm form of a background: `[mode, w, zd (NaN = default), a0, a1, b0, b1]` with mode 1 = auto, 2 = mean, 3 = median, 4 = line, 5 = poly (`[5, order, below, tol]`), 6 = arpls (`[6, lam, ratio]`); `None` for any other mode.
pub fn from_slice(p: &[f64]) -> Option<Fondo> {
    let g = |i: usize| p.get(i).copied().unwrap_or(f64::NAN);
    let a = (g(3), g(4));
    match g(0) as i64 {
        1 => Some(Fondo::Auto {
            w: if g(1) > 0.0 { g(1) } else { 1.0 },
            zd: Some(g(2)).filter(|z| z.is_finite()),
        }),
        2 => Some(Fondo::Tract {
            stat: Stat::Mean,
            a,
            b: None,
        }),
        3 => Some(Fondo::Tract {
            stat: Stat::Median,
            a,
            b: None,
        }),
        5 => Some(Fondo::Poly {
            order: g(1).clamp(1.0, 8.0) as u8,
            below: if g(2).is_finite() {
                g(2).clamp(0.0, 100.0)
            } else {
                10.0
            },
            tol: if g(3) > 0.0 { g(3) } else { 0.001 },
        }),
        6 => Some(Fondo::Arpls {
            lam: if g(1) > 0.0 { g(1) } else { DEFAULT_LAM },
            ratio: if g(2) > 0.0 { g(2) } else { DEFAULT_RATIO },
        }),
        4 => Some(Fondo::Tract {
            stat: Stat::Line,
            a,
            b: Some((g(5), g(6))),
        }),
        _ => None,
    }
}

/// The parameters as the CLI prints them back (defaults filled in), as JSON text.
pub fn params_json(fo: &Fondo) -> String {
    let mut o = Out::default();
    match *fo {
        Fondo::Auto { w, zd } => {
            o.raw("{\"mode\":\"auto\",\"w_min\":")
                .num(w)
                .raw(",\"zone_min\":")
                .num(zd.unwrap_or(ZONE_MIN))
                .raw("}");
        }
        Fondo::Poly { order, below, tol } => {
            o.raw("{\"mode\":\"poly\",\"order\":")
                .num(order as f64)
                .raw(",\"below_pct\":")
                .num(below)
                .raw(",\"tol\":")
                .num(tol)
                .raw("}");
        }
        Fondo::Arpls { lam, ratio } => {
            o.raw("{\"mode\":\"arpls\",\"lam\":")
                .num(lam)
                .raw(",\"ratio\":")
                .num(ratio)
                .raw("}");
        }
        Fondo::Tract { stat, a, b } => {
            let m = match stat {
                Stat::Mean => "mean",
                Stat::Median => "median",
                Stat::Line => "line",
            };
            o.raw("{\"mode\":\"")
                .raw(m)
                .raw("\",\"stretch_min\":")
                .floats(&[a.0, a.1])
                .raw(",\"stretch2_min\":");
            match b {
                Some(b) => o.floats(&[b.0, b.1]),
                None => o.raw("null"),
            };
            o.raw("}");
        }
    }
    o.0
}

fn key<'a>(v: &'a mut Value, k: &str) -> Option<&'a mut Value> {
    match v {
        Value::Obj(m) => m.iter_mut().find(|(n, _)| n == k).map(|(_, x)| x),
        _ => None,
    }
}

fn nums(v: Option<&Value>) -> Vec<f64> {
    v.map_or(Vec::new(), |a| {
        a.arr().iter().map(|n| n.f64().unwrap_or(0.0)).collect()
    })
}

/// One transition: its `y` becomes the corrected values; the log line says what was found, or why nothing was applied (too short: kept raw).
fn correct_trace(t: &mut Value, fo: &Fondo, what: &str) -> String {
    let (x, y) = (nums(t.get("rt")), nums(t.get("y")));
    let Some(c) = apply(&x, &y, fo) else {
        return format!("{what}: no background applied (trace too short), left raw");
    };
    if let Some(slot) = key(t, "y") {
        *slot = Value::Arr(c.y.iter().map(|v| Value::Num(*v)).collect());
    }
    match (c.baseline, c.levels) {
        (Some((lo, hi)), _) => format!("{what}: automatic baseline {lo:.1} to {hi:.1}"),
        (_, Some((l, Some(l2)))) => format!("{what}: line from level {l:.1} to {l2:.1}"),
        (_, Some((l, None))) => format!("{what}: level {l:.1}"),
        _ => format!("{what}: corrected"),
    }
}

/// Applies `fo` to the `rt`/`y` of every transition of the samples in `text`; returns the new text and one log line per trace.
/// The traces keep their other members.
pub fn correct_samples(text: &str, fo: &Fondo) -> Result<(String, Vec<String>), String> {
    let mut doc = parse(text.as_bytes()).map_err(|_| "traces are not JSON".to_string())?;
    let mut log = Vec::new();
    let Value::Arr(samples) = &mut doc else {
        return Err("traces are not a list of samples".into());
    };
    for s in samples {
        let name = s.get("name").and_then(Value::str).unwrap_or("").to_string();
        let Some(Value::Arr(trs)) = key(s, "transitions") else {
            continue;
        };
        for (k, t) in trs.iter_mut().enumerate() {
            log.push(correct_trace(t, fo, &format!("{name} trace {k}")));
        }
    }
    let mut o = Out::default();
    write_value(&mut o, &doc);
    Ok((o.0, log))
}

#[cfg(test)]
#[path = "trace_fondo_spec_tests.rs"]
mod tests;
