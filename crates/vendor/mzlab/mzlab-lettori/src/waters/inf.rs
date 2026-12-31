//! The text files of the folder: `_HEADER.TXT` (`$$ key: value`, the sample and the calibrations), `_extern.inf` (the instrument parameters, global and by function) and
//! `_INLET.INF` (the LC method). Every line is kept as a (section, key, value) so that nothing is lost; the fields that the reader uses are also parsed.

use super::dat::Calibration;
use std::collections::BTreeMap;

/// The most lines kept from one text file.
const ENTRIES_MAX: usize = 5000;

#[derive(Debug, Clone, Default)]
pub(super) struct Entry {
    pub(super) section: String,
    pub(super) key: String,
    pub(super) valore: String,
}

fn number(v: &str) -> Option<f64> {
    v.split_whitespace()
        .next()?
        .parse::<f64>()
        .ok()
        .filter(|x| x.is_finite())
}

/// The polarity of an ion mode: `ES+`, `Positive`, or a mode word ending in the sign (`ESCi+`, `APCI-`).
fn polarity(v: &str) -> Option<i8> {
    let v = v.trim().to_ascii_uppercase();
    let word = v.split_whitespace().next().unwrap_or("");
    if v.starts_with("ES+") || v.starts_with("POS") || word.ends_with('+') {
        Some(1)
    } else if v.starts_with("ES-") || v.starts_with("NEG") || word.ends_with('-') {
        Some(-1)
    } else {
        None
    }
}

// ---- _HEADER.TXT ----

#[derive(Debug, Default)]
pub(super) struct WatersHeader {
    pub(super) entries: Vec<(String, String)>,
    pub(super) tarature: BTreeMap<u32, Calibration>,
    /// The functions with a `Cal Modification` line that cannot be read: their m/z would be wrong, so they have no entry in `tarature` and are left out.
    pub(super) unread: Vec<u32>,
}

impl WatersHeader {
    /// The value of `key` when the file gives one.
    pub(super) fn get(&self, key: &str) -> Option<&str> {
        self.entries
            .iter()
            .find(|(k, v)| k == key && !v.trim().is_empty())
            .map(|(_, v)| v.trim())
    }
}

pub(super) fn file_header(t: &str) -> WatersHeader {
    let mut h = WatersHeader::default();
    // lists, and no `remove` from the map: a run has few functions, and more kinds of map are 8 KB of the module
    let mut first: Vec<(u32, Calibration)> = Vec::new();
    let mut later: Vec<(u32, Option<Calibration>)> = Vec::new();
    // how many of each were read at the last `Cal Modification` line without its number
    let mut cut = (0, 0);
    for row in t.lines() {
        let Some(r) = row.trim().strip_prefix("$$") else {
            continue;
        };
        let Some((k, v)) = r
            .split_once(": ")
            .or_else(|| r.trim_end().strip_suffix(':').map(|k| (k, "")))
        else {
            // cut before the number of its function: it may change the m/z of any of them
            if r.trim_start().starts_with("Cal Mod") {
                cut = (first.len(), later.len());
            }
            continue;
        };
        if h.entries.len() >= ENTRIES_MAX {
            break;
        }
        let (k, v) = (k.trim(), v.trim());
        let of = |key| k.strip_prefix(key)?.trim().parse::<u32>().ok();
        if let Some(n) = of("Cal Function ")
            && let Some(t) = Calibration::from_text(v)
        {
            first.push((n, t));
        }
        if let Some(n) = of("Cal Modification ") {
            later.push((n, Calibration::from_text(v)));
        }
        h.entries.push((k.to_string(), v.to_string()));
    }
    // the last line of a function counts
    let last = |n: u32| later.iter().rposition(|(m, _)| *m == n);
    for &n in first
        .iter()
        .map(|(n, _)| n)
        .chain(later.iter().map(|(n, _)| n))
    {
        let row = last(n);
        let cut_off = row.is_none_or(|i| i < cut.1) && first[..cut.0].iter().any(|(m, _)| *m == n);
        if cut_off || row.is_some_and(|i| later[i].1.is_none()) {
            h.unread.push(n);
        }
    }
    for (n, mut t) in first {
        if !h.unread.contains(&n) {
            t.later = last(n).and_then(|i| later[i].1.clone()).map(Box::new);
            h.tarature.insert(n, t);
        }
    }
    h
}

// ---- _extern.inf ----

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub(super) enum Mode {
    Ms,
    /// «TOF PARENT»: the survey function of MSe or SONAR.
    Parent,
    Msms,
    Figlie,
    Riferimento,
    #[default]
    Altro,
}

#[derive(Debug, Clone, Default)]
pub(super) struct FunctionExt {
    pub(super) label: String,
    pub(super) mode: Mode,
    /// The label or the parameters say ion mobility (`drift.rs`).
    pub(super) mobilita: bool,
    /// SONAR: the quadrupole moves over a range during the scan (positions not decoded).
    pub(super) sonar: bool,
    pub(super) polarita: Option<i8>,
    pub(super) set_mass: Option<f64>,
    /// Its own lines say `MSMSMode MSMS`.
    pub(super) msms: bool,
    /// Collision energy ramp (start, end) in eV.
    pub(super) rampa: Option<(f64, f64)>,
    pub(super) ce: Option<f64>,
    /// The energy of the MS/MS mode, which a triple quadrupole writes next to the one of its MS mode.
    pub(super) ce_msms: Option<f64>,
}

#[derive(Debug, Default)]
pub(super) struct Extern {
    pub(super) voci: Vec<Entry>,
    pub(super) funzioni: BTreeMap<u32, FunctionExt>,
    /// The polarity of the global section (functions without their own).
    pub(super) polarita: Option<i8>,
    /// Pushes of the flight tube added in one drift bin.
    pub(super) pushes: Option<f64>,
    /// The text stops inside a line: MassLynx ends each one, the last too.
    pub(super) cut: bool,
}

fn yes(v: &str) -> bool {
    ["YES", "TRUE"]
        .iter()
        .any(|y| v.trim().eq_ignore_ascii_case(y))
}

fn mode_of(tail: &str) -> Mode {
    let t = tail.to_ascii_uppercase();
    if t.contains("REFERENCE") {
        Mode::Riferimento
    } else if t.contains("DAUGHTER") {
        Mode::Figlie
    } else if t.contains("MSMS") {
        Mode::Msms
    } else if t.contains("PARENT") {
        Mode::Parent
    } else if t.contains("TOF MS") {
        Mode::Ms
    } else {
        Mode::Altro
    }
}

/// «Function Parameters - Function 2 - TOF MS FUNCTION» → (2, «TOF MS FUNCTION»).
fn function_header(r: &str) -> Option<(u32, &str)> {
    let rest = r.strip_prefix("Function Parameters - Function ")?;
    let (n, tail) = rest.split_once('-').unwrap_or((rest, ""));
    Some((n.trim().parse().ok()?, tail.trim()))
}

/// The key and value of a line: split at the first tab, else at « - », else the whole line is a key.
fn pair(r: &str) -> (String, String) {
    let (k, v) = match r.split_once('\t') {
        Some((k, v)) => (k, v),
        None => r.split_once(" - ").unwrap_or((r, "")),
    };
    let v: Vec<&str> = v
        .split('\t')
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .collect();
    (
        k.trim().trim_end_matches(':').trim().to_string(),
        v.join("; "),
    )
}

/// The highest energy (eV) a ramp can end at: MassLynx writes uninitialised memory in the ramp fields of a function that has none.
const ENERGY_MAX: f64 = 1000.0;

type Ramps = BTreeMap<u32, (Option<f64>, Option<f64>)>;

/// One "Collision Energy" line of function `n`: an end of a ramp or a fixed value.
fn energy(e: &mut Extern, ramps: &mut Ramps, n: u32, b: &str, v: &str) {
    if b.ends_with("Collision Energy Ramp Start") || b.ends_with("Collision Energy Low") {
        ramps.entry(n).or_default().0 = number(v);
    } else if b.ends_with("Collision Energy Ramp End") || b.ends_with("Collision Energy High") {
        ramps.entry(n).or_default().1 = number(v);
    } else if let Some((a, z)) = v.split_once("(Ramping to") {
        // a Cyclic IMS in negative mode writes the voltages with their sign
        let of = |t: &str| number(t).map(f64::abs);
        ramps.insert(n, (of(a), of(z.trim_end_matches(')'))));
    } else if !b.contains("Use ") && !b.contains("Manual") && !b.contains("Ramp ") {
        // the other lines of a ramp are its masses (Da) and its ends at those masses; a zero is a field the method left empty
        let f = e.funzioni.entry(n).or_default();
        let ce = number(v).map(f64::abs).filter(|&x| x > 0.0);
        f.ce = f.ce.or(ce);
        if b == "MSMS Mode Collision Energy" {
            f.ce_msms = ce;
        }
    }
}

/// What only the whole file tells: the energy ramps and which functions belong to a SONAR pair.
fn settle(e: &mut Extern, ramps: Ramps) {
    for (n, (a, z)) in ramps {
        if let (Some(f), Some(a), Some(z)) = (e.funzioni.get_mut(&n), a, z)
            && z > a
            && z <= ENERGY_MAX
        {
            f.rampa = Some((a, z));
        }
    }
    // a "TOF MS" function can isolate a mass too: its own line says so. The survey of a Cyclic IMS says it and has no mass
    for f in e.funzioni.values_mut() {
        if f.mode == Mode::Ms && f.msms && f.set_mass.is_some() {
            f.mode = Mode::Msms;
        }
    }
    // only the first function of the low and high energy pair says SONAR: the other moves the quadrupole with it
    if e.funzioni.values().any(|f| f.sonar) {
        let parents = e.funzioni.values_mut().filter(|f| f.mode == Mode::Parent);
        parents.for_each(|f| f.sonar = true);
    }
}

pub(super) fn extern_inf(t: &str) -> Extern {
    let mut e = Extern {
        cut: !t.is_empty() && (!t.ends_with('\n') || t.contains('\0')),
        ..Extern::default()
    };
    let (mut sezione, mut funz) = (String::new(), None::<u32>);
    let mut ramps = Ramps::new();
    for row in t.lines() {
        let r = row.trim();
        if r.is_empty() {
            continue;
        }
        if let Some((n, tail)) = function_header(r) {
            funz = Some(n);
            sezione = r.to_string();
            let f = e.funzioni.entry(n).or_default();
            f.mode = mode_of(tail);
            f.mobilita = tail.to_ascii_uppercase().contains("MOBILITY");
            f.label = tail.to_string();
            continue;
        }
        if r.ends_with(':') && !r.contains('\t') {
            let title = r.trim_end_matches(':').trim();
            funz = title
                .strip_prefix("Instrument Parameters - Function ")
                .and_then(|n| n.trim().parse().ok());
            sezione = title.to_string();
            if let Some(n) = funz {
                e.funzioni.entry(n).or_default();
            }
            continue;
        }
        let (k, v) = pair(r);
        let base = k.split('(').next().unwrap_or(&k).trim_end().to_string();
        match (base.as_str(), funz) {
            ("Polarity", f) => {
                let p = polarity(&v);
                match f {
                    Some(n) => e.funzioni.entry(n).or_default().polarita = p,
                    None => e.polarita = e.polarita.or(p),
                }
            }
            ("MSMSMode", Some(n)) if v.trim().eq_ignore_ascii_case("MSMS") => {
                e.funzioni.entry(n).or_default().msms = true;
            }
            // the title of an HDMSe function does not name the mobility
            ("Maintain Mobility Separation", Some(n)) if yes(&v) => {
                e.funzioni.entry(n).or_default().mobilita = true;
            }
            // the second name is that of a Cyclic IMS
            ("ADC Pushes Per IMS Increment" | "TofADC.PPIMSInc.Setting", _) => {
                e.pushes = e.pushes.or(number(&v).filter(|&n| n > 0.0));
            }
            ("UseSONARMode", Some(n)) if yes(&v) => {
                e.funzioni.entry(n).or_default().sonar = true;
            }
            ("Set Mass", Some(n)) => {
                e.funzioni.entry(n).or_default().set_mass = number(&v).filter(|&m| m > 0.0);
            }
            // a Quattro writes `Collision`, the value set and the value read back
            ("Collision", Some(n)) => {
                let set = v.split(';').next().unwrap_or("");
                energy(&mut e, &mut ramps, n, "Collision", set);
            }
            (b, Some(n)) if b.contains("Collision Energy") => {
                energy(&mut e, &mut ramps, n, b, &v);
            }
            _ => {}
        }
        if e.voci.len() < ENTRIES_MAX {
            e.voci.push(Entry {
                section: sezione.clone(),
                key: k,
                valore: v,
            });
        }
    }
    settle(&mut e, ramps);
    e
}

// ---- _INLET.INF ----

#[derive(Debug, Default)]
pub(super) struct Inlet {
    pub(super) entries: Vec<Entry>,
    /// The rows of the first gradient table.
    pub(super) gradiente: Vec<GradientRow>,
    /// The name of each solvent the pump gives: channel, name.
    pub(super) solvents: Vec<(String, String)>,
    pub(super) duration_min: Option<f64>,
    pub(super) oven_c: Option<f64>,
}

/// Minutes, mL/min and the percentage of each channel (A, B, and C and D of a pump with four solvents).
#[derive(Debug, PartialEq)]
pub(super) struct GradientRow {
    pub(super) t: f64,
    pub(super) flow: Option<f64>,
    pub(super) pct: [Option<f64>; 4],
}

/// A row «1. Initial 0.250 65.0 35.0 Initial» or «2. 1.00 0.250 60.0 40.0 6»; four percentages from a pump with four solvents.
fn gradient_row(r: &str) -> Option<GradientRow> {
    let t: Vec<&str> = r.split_whitespace().collect();
    if t.len() < 5 || !t[0].ends_with('.') || t[0].trim_end_matches('.').parse::<u32>().is_err() {
        return None;
    }
    let moment = if t[1] == "Initial" {
        0.0
    } else {
        t[1].parse().ok()?
    };
    let at = |i: usize| t.get(i).and_then(|v| v.parse().ok());
    let four = t.len() >= 8;
    let more = |i: usize| at(i).filter(|_| four);
    Some(GradientRow {
        t: moment,
        flow: at(2),
        pct: [at(3), at(4), more(5), more(6)],
    })
}

pub(super) fn inlet(t: &str) -> Inlet {
    let mut l = Inlet::default();
    let (mut sezione, mut in_table, mut done) = (String::new(), false, false);
    for row in t.lines() {
        let r = row.trim();
        if r.starts_with("--") && r.ends_with("--") {
            sezione = r.trim_matches('-').trim().to_string();
            in_table = false;
            continue;
        }
        if r.starts_with('[') {
            in_table = !done && r == "[Gradient Table]";
            continue;
        }
        if in_table {
            match gradient_row(r) {
                Some(g) => l.gradiente.push(g),
                None if r.starts_with("Time") => {}
                None => {
                    in_table = false;
                    done = !l.gradiente.is_empty();
                }
            }
            continue;
        }
        let Some((k, v)) = r.split_once(':') else {
            continue;
        };
        let (k, v) = (k.trim(), v.trim());
        if k.is_empty() {
            continue;
        }
        match k {
            "Run Time" if l.duration_min.is_none() => l.duration_min = number(v),
            "Target Column Temperature" if l.oven_c.is_none() => l.oven_c = number(v),
            _ => {}
        }
        // `Solvent A Name: …` of the first pump that names its solvents
        let channel = k
            .strip_prefix("Solvent ")
            .and_then(|c| c.strip_suffix(" Name"));
        let given = channel.filter(|c| !v.is_empty() && matches!(*c, "A" | "B" | "C" | "D"));
        if let Some(c) = given.filter(|c| l.solvents.iter().all(|s| s.0 != *c)) {
            l.solvents.push((c.to_string(), v.to_string()));
        }
        if l.entries.len() < ENTRIES_MAX {
            l.entries.push(Entry {
                section: sezione.clone(),
                key: k.to_string(),
                valore: v.to_string(),
            });
        }
    }
    l
}

#[cfg(test)]
#[path = "inf_tests.rs"]
mod tests;
