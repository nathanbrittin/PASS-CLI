//! The "Method Summary" text of the newer Orbitrap instruments (Fusion, Exploris): `Experiment N`, then one `Scan <Type>` block per scan event with tab-indented
//! `Label = value` lines (level, resolution, range, isolation, collision energies). Each block is an experiment of `ms.periods[0]`; the lines of its `Filter ...` and
//! `Data Dependent Properties` sections are not read here (the text stays whole in `raw`). A text without a `Scan` block gives no experiment.

use super::inclusion::number_list;
use super::settings::Setting;
use crate::method::{num, obj, text, V};

/// The `Label = value` of a line (`Label= value` too), the label with its unit apart: `("Maximum Injection Time", Some("ms"), "118")`.
fn pair(line: &str) -> Option<(String, Option<String>, String)> {
    let (l, v) = line.split_once('=')?;
    let (l, v) = (l.trim(), v.trim());
    if l.is_empty() {
        return None;
    }
    match l
        .rsplit_once(" (")
        .and_then(|(a, b)| Some((a, b.strip_suffix(')')?)))
    {
        Some((a, u)) => Some((a.trim().to_string(), Some(u.to_string()), v.to_string())),
        None => Some((l.to_string(), None, v.to_string())),
    }
}

/// A number of the text: `118`, `1E+20`, `60K` (thousands), `22500`.
fn number(v: &str) -> Option<f64> {
    let (body, k) = v.strip_suffix(['K', 'k']).map_or((v, 1.0), |b| (b, 1000.0));
    body.trim()
        .replace(',', ".")
        .parse::<f64>()
        .ok()
        .map(|x| x * k)
}

/// `100-700` as a range.
fn range(v: &str) -> Option<V> {
    let (a, b) = v.split_once('-')?;
    Some(V::Arr(vec![V::Num(number(a)?), V::Num(number(b)?)]))
}

/// The collision energies of a line (`30`, `20, 35, 60`).
fn energies(v: &str) -> Vec<V> {
    v.split([',', ';'])
        .filter_map(|x| number(x).map(V::Num))
        .collect()
}

#[derive(Default)]
struct Block {
    kind: String,
    pairs: Vec<(String, Option<String>, String)>,
}

fn blocks(t: &str) -> Vec<Block> {
    let mut out: Vec<Block> = Vec::new();
    let mut reading = false;
    for line in t.lines() {
        let s = line.trim();
        if s.is_empty() || s.contains('|') {
            continue;
        }
        let head = !s.contains('=');
        if head && let Some(k) = s.strip_prefix("Scan ").filter(|k| !k.starts_with("Event")) {
            out.push(Block {
                kind: k.trim().to_string(),
                ..Default::default()
            });
            reading = true;
        } else if head {
            // `Filter ...`, `Data Dependent Properties`, `Scan Event N`, `Experiment N`: what follows is not the scan itself
            reading = false;
        } else if reading && let (Some(b), Some(p)) = (out.last_mut(), pair(s)) {
            b.pairs.push(p);
        }
    }
    out
}

fn experiment(i: usize, b: &Block) -> Option<V> {
    let get = |label: &str| b.pairs.iter().find(|p| p.0 == label).map(|p| p.2.as_str());
    let ce = b
        .pairs
        .iter()
        .find(|p| p.0.contains("Collision Energy") || p.0.contains("Collision Energies"))
        .map(|p| energies(&p.2))
        .filter(|e| !e.is_empty());
    let iso = b
        .pairs
        .iter()
        .find(|p| p.0 == "Isolation Window" && p.1.as_deref() == Some("m/z"))
        .and_then(|p| number(&p.2));
    let params: Vec<V> = b
        .pairs
        .iter()
        .filter(|p| p.0 != "Scan Range")
        .filter_map(|(l, u, v)| {
            let n = number(v)?;
            obj(vec![
                ("id", text(l)),
                ("value", num(Some(n))),
                ("unit", u.as_deref().and_then(text)),
            ])
        })
        .collect();
    obj(vec![
        ("index", num(Some(i as f64))),
        ("type", text(&b.kind)),
        ("ms_level", num(get("MSn Level").and_then(number))),
        ("mz", get("Scan Range").and_then(range)),
        (
            "resolution",
            num(get("Orbitrap Resolution").and_then(number)),
        ),
        ("isolation_mz", num(iso)),
        ("polarity", get("Polarity").and_then(text)),
        ("nce", ce.map(V::Arr)),
        ("parameters", Some(V::Arr(params))),
    ])
}

/// The experiments of the first text that is a method summary with scan blocks.
pub fn experiments(texts: &[&str]) -> Vec<V> {
    texts
        .iter()
        .filter(|t| t.contains("Method Summary"))
        .map(|t| blocks(t))
        .find(|b| !b.is_empty())
        .map(|bs| {
            bs.iter()
                .enumerate()
                .filter_map(|(i, b)| experiment(i + 1, b))
                .collect()
        })
        .unwrap_or_default()
}

/// `Method Duration (min)` → `method_duration`.
fn id_of(label: &str) -> String {
    let mut out = String::new();
    for c in label.chars() {
        match c {
            c if c.is_ascii_alphanumeric() => out.push(c.to_ascii_lowercase()),
            _ if !out.is_empty() && !out.ends_with('_') => out.push('_'),
            _ => {}
        }
    }
    out.trim_end_matches('_').to_string()
}

/// The `Label = value` lines of `Global Settings` (up to the first `Experiment`), as settings: numbers when the value is a list of numbers, text otherwise.
/// A line without `=` ends nothing; a table row (`|`) is not a setting. Settings of the text already read (`known`) are not repeated.
pub fn global_settings(texts: &[&str], known: &[Setting]) -> (Vec<Setting>, bool) {
    let Some(t) = texts.iter().find(|t| t.contains("Method Summary")) else {
        return (Vec::new(), false);
    };
    let mut out: Vec<Setting> = Vec::new();
    let mut cut = false;
    let mut inside = false;
    for line in t.lines().take(20_000) {
        let s = line.trim();
        if s == "Global Settings" {
            inside = true;
        } else if inside && s.starts_with("Experiment") && !s.contains('=') {
            break;
        } else if inside
            && !s.contains('|')
            && let Some((label, unit, value)) = pair(s)
        {
            let id = id_of(&label);
            if id.is_empty()
                || value.is_empty()
                || known.iter().chain(out.iter()).any(|k| k.id == id)
            {
                continue;
            }
            // a bounded section: more than 64 settings or a very long value stays only in `raw`, and the caller says so
            if out.len() >= 64 || value.len() > 256 || s.len() > 400 {
                cut = true;
                continue;
            }
            let numbers = number_list(&value);
            out.push(Setting {
                id,
                // the label as written, unit included
                label: s
                    .split_once('=')
                    .map_or(label.clone(), |(l, _)| l.trim().to_string()),
                text: if numbers.is_empty() {
                    value
                } else {
                    String::new()
                },
                numbers,
                unit: unit.unwrap_or_default(),
            });
        }
    }
    (out, cut)
}

#[cfg(test)]
#[path = "summary_tests.rs"]
mod tests;
