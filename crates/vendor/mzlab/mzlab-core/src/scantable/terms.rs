//! What the terms, the components and the Thermo filter string of a scan say: scan type, mobility, precursor, activation, analyzer.

use std::sync::Arc;

use super::resolution::{FROM_DATA, IMAGE_CURRENT};
use super::{Prec, Row};

/// The scan type of a spectrum, from the CV term of its header (`MS:1000341` precursor ion, `MS:1000326` constant neutral loss, `MS:1000325`
/// constant neutral gain, `MS:1000789` enhanced multiply charged `EMC`, `MS:1000790` time-delayed fragmentation `TDF`, `MS:1000791` enhanced resolution `ER`) or, when the
/// header says nothing, from a Thermo filter token (`pr`, `cnl`, `cng`). Never from a name.
pub(super) fn kind_of(has: impl Fn(&str) -> bool, filter: &str) -> Option<&'static str> {
    const TERMS: [(&str, &str); 6] = [
        ("MS:1000341", "PREC"),
        ("MS:1000326", "NL"),
        ("MS:1000325", "NG"),
        ("MS:1000789", "EMC"),
        ("MS:1000790", "TDF"),
        ("MS:1000791", "ER"),
    ];
    if let Some((_, k)) = TERMS.iter().find(|(acc, _)| has(acc)) {
        return Some(k);
    }
    filter
        .split_whitespace()
        .find_map(|w| match w.to_ascii_lowercase().as_str() {
            "pr" => Some("PREC"),
            "cnl" => Some("NL"),
            "cng" => Some("NG"),
            _ => None,
        })
}

/// The mobility of a scan from its header: the scan attribute `MS:1002815` (inverse reduced, `k0`) or `MS:1002476` (drift time, `ms`).
pub(crate) fn mobility_of_terms(t: &crate::spechead::Terms) -> Option<(f64, &'static str)> {
    [("MS:1002815", "k0"), ("MS:1002476", "ms")]
        .into_iter()
        .find_map(|(acc, u)| t.float(acc).map(|v| (v, u)))
}

/// The ion injection time of a scan in ms (`MS:1000927`): a positive, finite number, else none (a zero or negative time states nothing).
pub(crate) fn fill_of_terms(t: &crate::spechead::Terms) -> Option<f32> {
    t.float("MS:1000927")
        .filter(|v| *v > 0.0 && v.is_finite())
        .map(|v| v as f32)
}

pub(super) fn float(s: &str) -> Option<f64> {
    s.trim().parse().ok()
}

/// `value="..."` of the first attribute of that name in a tag-like text.
pub(super) fn attr<'a>(t: &'a str, name: &str) -> Option<&'a str> {
    let pat = format!("{name}=\"");
    let s = t.find(&pat)? + pat.len();
    let e = t[s..].find('"')?;
    Some(&t[s..s + e])
}

pub(super) fn precursor_of(st: &crate::spechead::Stage, refer: Option<Arc<str>>) -> Prec {
    let (lo, hi) = st.edges();
    Prec {
        target: st.target(),
        lo,
        hi,
        selected: st.selected(),
        charge: st.charge().filter(|c| *c != 0.0).map(|c| c as i64),
        refer,
        act: st.method(),
        ce: st.energy(),
        pint: st.intensity(),
    }
}

/// `_filter_path`: `(\d+\.\d+)@([a-z]+)(\d+\.\d+)` (case-insensitive) in a Thermo filter string.
/// A collision added to an electron transfer (`sa`) has a clause of its own with the same m/z: one stage, `ETHCD` or `ETCID`, with the energy of the collision.
pub(crate) fn filter_path(f: &str) -> Option<Vec<(f64, String, f64)>> {
    if !f.contains('@') {
        return None;
    }
    let b = f.as_bytes();
    let num = |mut i: usize| -> Option<(usize, usize)> {
        // \d+\.\d+ starting at i
        let s = i;
        while i < b.len() && b[i].is_ascii_digit() {
            i += 1;
        }
        if i == s || b.get(i) != Some(&b'.') {
            return None;
        }
        i += 1;
        let d = i;
        while i < b.len() && b[i].is_ascii_digit() {
            i += 1;
        }
        if i == d {
            return None;
        }
        Some((s, i))
    };
    let mut out = Vec::new();
    let mut i = 0;
    while i < b.len() {
        if b[i].is_ascii_digit()
            && let Some((s, e)) = num(i)
        {
            if b.get(e) == Some(&b'@') {
                let mut j = e + 1;
                while j < b.len() && b[j].is_ascii_alphabetic() {
                    j += 1;
                }
                if j > e + 1
                    && let Some((s2, e2)) = num(j)
                {
                    out.push((
                        f[s..e].parse().unwrap_or(0.0),
                        f[e + 1..j].to_ascii_uppercase(),
                        f[s2..e2].parse().unwrap_or(0.0),
                    ));
                    i = e2;
                    continue;
                }
            }
            i = e;
            continue;
        }
        i += 1;
    }
    if f.contains(" sa ") {
        out.dedup_by(|added, step| {
            let same = added.0 == step.0;
            if same {
                (step.1, step.2) = (format!("ET{}", added.1), added.2);
            }
            same
        });
    }
    if out.is_empty() {
        None
    } else {
        Some(out)
    }
}

pub(super) fn path_key(p: &[(f64, String, f64)]) -> Vec<(i64, String, u64)> {
    p.iter()
        .map(|(m, a, ce)| (m.round_ties_even() as i64, a.clone(), ce.to_bits()))
        .collect()
}

pub(super) fn activation_in_filter(f: &str) -> Option<String> {
    let lo = f.to_ascii_lowercase();
    let mut from = 0;
    while let Some(i) = lo[from..].find('@') {
        let at = from + i + 1;
        for a in ["hcd", "cid", "etd", "ecd", "pqd", "uvpd"] {
            if lo[at..].starts_with(a) {
                return Some(a.to_ascii_uppercase());
            }
        }
        from = at;
    }
    None
}

/// The immediate precursor among `precs` (`spechead::immediate`).
pub(super) fn immediate<'a>(
    precs: &'a [Prec],
    path: &Option<Vec<(f64, String, f64)>>,
    level: u8,
    level_of: &std::collections::HashMap<Arc<str>, u8>,
) -> Option<&'a Prec> {
    let stages: Vec<_> = precs
        .iter()
        .map(|e| (e.target, e.selected, e.refer.as_deref()))
        .collect();
    let last = path.as_ref().map(|p| p[p.len() - 1].0);
    crate::spechead::immediate(&stages, level, last, &|r| level_of.get(r).copied())
        .map(|i| &precs[i])
}

pub(super) fn analyzer_from_components(names: &[String]) -> &'static str {
    let low = names
        .iter()
        .map(|n| n.to_ascii_lowercase())
        .collect::<Vec<_>>()
        .join(" ");
    if names.iter().any(|n| n == FROM_DATA) {
        return FROM_DATA;
    }
    let n_q = low.matches("quadrupole").count();
    // an FT-ICR cell (MS:1000079 "fourier transform ion cyclotron resonance mass spectrometer") is high resolution like the Orbitrap,
    // also behind a quadrupole (Q-FT-ICR) or a linear trap
    if low.contains("orbitrap") || low.contains("cyclotron") {
        "FTMS"
    } else if low.contains("time-of-flight") || low.contains("time of flight") {
        "TOFMS"
    } else if low.contains(IMAGE_CURRENT) {
        "FTMS"
    } else if n_q >= 2 {
        "TQMS"
    } else if low.contains("ion trap") {
        "ITMS"
    } else if n_q > 0 {
        "SQMS"
    } else {
        "?"
    }
}

/// `mass_profile(scans)["hr"]` of the survey scans.
pub(super) fn is_hr(rows: &[&Row]) -> bool {
    hr_of(&rows.iter().map(|r| (r.an, r.res)).collect::<Vec<_>>())
}

/// `is_hr` on the analyzer and resolving power of each survey row: what `readerxic` keeps of the rows it does not hold.
pub(crate) fn hr_of(rows: &[(&'static str, Option<f64>)]) -> bool {
    if rows.is_empty() {
        return false;
    }
    let mut counts: Vec<(&str, usize)> = Vec::new();
    for r in rows {
        let a = if r.0.is_empty() { "?" } else { r.0 };
        match counts.iter_mut().find(|(k, _)| *k == a) {
            Some(c) => c.1 += 1,
            None => counts.push((a, 1)),
        }
    }
    let mut best = counts[0];
    for c in &counts[1..] {
        if c.1 > best.1 {
            best = *c;
        }
    }
    match best.0 {
        "FTMS" | "TOFMS" | "ASTMS" | FROM_DATA => true,
        "?" => {
            let mut res: Vec<f64> = rows
                .iter()
                .filter_map(|r| r.1)
                .filter(|v| *v != 0.0)
                .collect();
            crate::sortc::by(&mut res, |a, b| a.total_cmp(b));
            !res.is_empty() && res[res.len() / 2] >= 10000.0
        }
        _ => false,
    }
}
