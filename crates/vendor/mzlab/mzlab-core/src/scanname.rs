//! The maker's name of the experiment of a scan, as the instrument software calls it: SCIEX `Q1 MS`, `EMS`, `EPI`; Thermo `Full ms`,
//! `SIM ms`; Agilent `Scan`, `Product Ion`; Bruker `TOF MS`, `PASEF`; Shimadzu `Q1 Scan`. Read from the scan-type tag of the scan table or
//! from the filter text; `None` when the file does not name it (a lock mass, a plain mzML), so the page shows only the generic kind.

use crate::idxread::{Scan, KINDS, SPECIAL};

/// The Thermo scan types of a filter string (`FTMS + p ESI Full ms [..]`): the word, then its `ms`, `ms2`, `msx`, `pr`, `cnl` words.
const THERMO: [&str; 7] = ["Full", "SIM", "SRM", "CRM", "Z", "Q1MS", "Q3MS"];
/// At most this many names per item: a list longer than that says nothing on one line.
const MAX: usize = 6;
/// The Analyst name of each scan type of `idxread::KINDS`, in its order (an index, not a lookup by tag: a smaller engine .wasm).
const ANALYST: [&str; KINDS.len()] = [
    "Precursor Ion",
    "Neutral Loss",
    "Neutral Gain",
    "EMC",
    "TDF",
    "ER",
    "EPI",
    "Product Ion",
    "EMS",
    "Q1 MS",
    "MS3",
    "Lock mass",
];

/// A Thermo stage word after the scan type: `ms`, `ms2`.., `msx`, `pr`, `cnl`, `cng` (Thermo writes them lower case).
#[inline(never)]
fn stage(x: &str) -> bool {
    matches!(x, "msx" | "pr" | "cnl" | "cng")
        || x.strip_prefix("ms")
            .is_some_and(|d| d.bytes().all(|b| b.is_ascii_digit()))
}

/// The maker's name in a filter text, `None` when the text is not one a reader of a known maker writes.
#[inline(never)]
pub fn from_filter(f: &str) -> Option<String> {
    let f = f.trim();
    // Agilent (`agilent::run::filter_of`): `Scan`, `SIM 123.1,..`, `MRM`, `Product ion`; a GC run starts with `EI `
    let a = f.strip_prefix("EI ").unwrap_or(f);
    let fixed = match a {
        "Scan" | "MRM" => Some(a),
        "Product ion" => Some("Product Ion"),
        _ if a.starts_with("SIM ") && !a.contains(" ms") => Some("SIM"),
        _ => None,
    };
    if let Some(n) = fixed {
        return Some(n.into());
    }
    let w: Vec<&str> = f.split_whitespace().collect();
    let scan = |t: &str| if t == "SIM" { "SIM" } else { "Scan" };
    let mut out = String::new();
    match w.as_slice() {
        // Bruker (`bruker::spectra`): `TOF MS`, `TOF MS2 ..`, `TOF PASEF MS2 ..`, `TOF diaPASEF MS2 ..`, `TOF PRM MS2 ..`; `brukerbaf`: `TOF bbCID MS2 ..`, `FTICR MS`; `brukeryep`: `ITMS MS`, `ITMS MS2 ..`
        [a @ ("TOF" | "FTICR"), k, ..] | [a @ "ITMS", k, ..]
            if *a != "ITMS" || k.starts_with("MS") =>
        {
            if k.starts_with("MS") {
                out.push_str(a);
                out.push(' ');
            }
            out.push_str(k);
        }
        // Shimadzu (`shimadzu::load`): `Q1 event 2 scan`, `Q1 event 2 SIM`, GC `EI scan`
        [q, "event", _, t] => {
            out.push_str(q);
            out.push(' ');
            out.push_str(scan(t));
        }
        ["EI", t] => out.push_str(scan(t)),
        // Waters (`waters::scans`): `function 1 MS`, `function 2 MSe`, `function 3 MS/MS`; a lock mass or an unknown function names nothing
        ["function", _, t] if matches!(*t, "MS" | "MSe" | "MS/MS") => out.push_str(t),
        // Thermo: the text from the scan-type word through at most two stage words after it
        _ => {
            let (mut at, mut n) = (None, 0);
            for x in f.split(' ') {
                let end = x.as_ptr() as usize - f.as_ptr() as usize + x.len();
                match at {
                    None if THERMO.contains(&x) => at = Some((end - x.len(), end)),
                    Some((a, _)) if n < 2 && stage(x) => (at, n) = (Some((a, end)), n + 1),
                    Some(_) => break,
                    None => {}
                }
            }
            let (a, e) = at?;
            out.push_str(&f[a..e]);
        }
    }
    Some(out)
}

/// The maker's name of one scan: the SCIEX experiment first (the file names it), then the filter text, then the special kind of the scan.
pub fn of_scan(s: &Scan) -> Option<String> {
    let k = usize::from(s.kind).checked_sub(1);
    let analyst = k.and_then(|i| ANALYST.get(i)).map(|n| n.to_string());
    if k.is_some_and(|i| i >= SPECIAL) {
        return analyst;
    }
    from_filter(&s.filter).or(analyst)
}

/// The number of the Waters MS1 function of a scan (`function 3 MS`): `waters::scans` and `scantable::undeclared` write it.
pub fn ms1_function(s: &Scan) -> Option<&str> {
    let n = s.filter.strip_prefix("function ")?.strip_suffix(" MS")?;
    (s.level <= 1 && n.bytes().all(|b| b.is_ascii_digit())).then_some(n)
}

/// The distinct maker's names of `scans`, in the order they first appear, at most `MAX`; more than one Waters MS1 function is said with the numbers
/// (`MS (functions 1, 3)`), because one trace of them all mixes the acquisitions. Scans with the filter and tag of the one
/// before are not read again (a run repeats a handful of them).
pub fn names<'a>(scans: impl IntoIterator<Item = &'a Scan>) -> Vec<String> {
    let mut out: Vec<String> = vec![];
    let mut last: Option<(&str, u8)> = None;
    let mut functions: Vec<&str> = vec![];
    for s in scans {
        if last == Some((s.filter.as_str(), s.kind)) {
            continue;
        }
        last = Some((s.filter.as_str(), s.kind));
        if let Some(n) = ms1_function(s).filter(|n| s.kind == 0 && !functions.contains(n)) {
            functions.push(n);
        }
        if let Some(n) = of_scan(s)
            && !out.contains(&n)
        {
            out.push(n);
            if out.len() == MAX {
                break;
            }
        }
    }
    if functions.len() > 1
        && let Some(ms) = out.iter_mut().find(|n| *n == "MS")
    {
        *ms = format!("MS (functions {})", functions.join(", "));
    }
    out
}

#[cfg(test)]
mod tests;
