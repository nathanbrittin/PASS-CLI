//! What the header of a spectrum says besides the fields of `Spectrum`, for a copy of the file with other points (`centroids::mzml_to_centroids`):
//! precursors with their window, ion and activation, the terms of the scan and the free parameters.

use crate::mzmlwrite::SpectrumExtra;
#[cfg(feature = "precursori")]
use crate::mzmlwrite::{CvPar, Precursore};
use crate::spechead::{Head, Term};
#[cfg(feature = "precursori")]
use crate::spechead::{Stage, Terms};

/// The extras of one spectrum and the `instrumentConfigurationRef` of its first scan.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct ScanExtra {
    pub extra: SpectrumExtra,
    pub ic: Option<String>,
}

/// The most free parameters a spectrum keeps.
const PARAMS_MAX: usize = 64;

#[cfg(feature = "precursori")]
type Unit = Option<(&'static str, &'static str)>;

/// The terms a `<scan>` keeps, with the name and the unit PSI-MS gives them.
#[cfg(feature = "precursori")]
const SCAN: [(&str, &str, Unit); 9] = [
    ("MS:1000800", "mass resolving power", None),
    ("MS:1000616", "preset scan configuration", None),
    (
        "MS:1000927",
        "ion injection time",
        Some(("UO:0000028", "millisecond")),
    ),
    (
        "MS:1001581",
        "FAIMS compensation voltage",
        Some(("UO:0000218", "volt")),
    ),
    (
        "MS:1001879",
        "source offset voltage",
        Some(("UO:0000218", "volt")),
    ),
    (
        "MS:1000875",
        "declustering potential",
        Some(("UO:0000218", "volt")),
    ),
    (
        "MS:1003371",
        "SelexION compensation voltage",
        Some(("UO:0000218", "volt")),
    ),
    (
        "MS:1002476",
        "ion mobility drift time",
        Some(("UO:0000028", "millisecond")),
    ),
    (
        "MS:1002815",
        "inverse reduced ion mobility",
        Some(("MS:1002814", "volt-second per square centimeter")),
    ),
];

/// The scan types a spectrum can have in place of the plain MS1 or MSn one.
#[cfg(feature = "precursori")]
const TYPES: [&str; 9] = [
    "MS:1000325",
    "MS:1000326",
    "MS:1000341",
    "MS:1000322",
    "MS:1000581",
    "MS:1000583",
    "MS:1000789",
    "MS:1000790",
    "MS:1000791",
];

/// The energies the writer has a place for, the one wanted most first; it holds one, the others stay as free parameters.
#[cfg(feature = "precursori")]
const ENERGIES: [&str; 3] = ["MS:1000045", "MS:1000138", "MS:1000509"];

/// `term` as a free parameter named by its accession and name.
#[cfg(feature = "precursori")]
fn free(t: &Term) -> (String, String) {
    (format!("{} {}", t.acc, t.name), t.value.clone())
}

#[cfg(feature = "precursori")]
#[allow(clippy::cast_possible_truncation)]
fn precursor(s: &Stage, params: &mut Vec<(String, String)>) -> Precursore {
    let mut energy = s.energy().map(|v| (ENERGIES[0].to_string(), v));
    for t in &s.activation.0 {
        if t.acc == ENERGIES[0] || !ENERGIES.contains(&t.acc.as_str()) {
            continue;
        }
        match t.float() {
            Some(v) if energy.is_none() => energy = Some((t.acc.clone(), v)),
            _ => params.push(free(t)),
        }
    }
    Precursore {
        selected_mz: s.selected(),
        charge: s.charge().filter(|z| *z != 0.0).map(|z| z as i32),
        intensity: s.intensity(),
        iso_target: s.target(),
        iso_lower: s.window.float("MS:1000828"),
        iso_upper: s.window.float("MS:1000829"),
        // a method is a term with no value; the parent term is what the writer puts when there is none
        activation: s
            .activation
            .0
            .iter()
            .filter(|t| !t.acc.is_empty() && t.value.is_empty() && t.acc != "MS:1000044")
            .map(|t| (t.acc.clone(), t.name.clone()))
            .collect(),
        energy,
        spectrum_ref: s.refer.clone().filter(|r| !r.is_empty()),
        ms_level: s
            .window
            .user("ms level")
            .and_then(|v| v.trim().parse().ok()),
    }
}

/// The terms of `SCAN` the header has. One with another unit than its own stays as a free parameter: its number would be read as the usual unit.
#[cfg(feature = "precursori")]
fn scan_terms(t: &Terms, params: &mut Vec<(String, String)>) -> Vec<CvPar> {
    let mut out = Vec::new();
    for (acc, name, unit) in SCAN {
        let Some(x) = t.get(acc) else { continue };
        let own = unit.map_or("", |u| u.0);
        if !x.unit_acc.is_empty() && x.unit_acc != own {
            params.push(free(x));
            continue;
        }
        let p = CvPar::new(acc, name, &x.value);
        out.push(match unit {
            Some((a, n)) => p.with_unit(a, n),
            None => p,
        });
    }
    out
}

/// The extras of the spectrum of header `h`.
pub(super) fn of(h: &Head) -> ScanExtra {
    let t = &h.terms;
    let mut e = SpectrumExtra {
        sim: t.has("MS:1000582"),
        observed: t.has("MS:1000528") && t.has("MS:1000527"),
        window: t.float("MS:1000501").zip(t.float("MS:1000500")),
        tic: t.float("MS:1000285").filter(|v| *v >= 0.0),
        base_peak: t
            .float("MS:1000504")
            .zip(t.float("MS:1000505"))
            .filter(|b| b.1 > 0.0),
        combination: h.combination(),
        rt_end: h.rt_end_minutes(),
        ..SpectrumExtra::default()
    };
    // `mzlab.ms_level_unknown` is written by the writer itself
    let user = |x: &&Term| x.acc.is_empty() && x.name != crate::mzmlwrite::LEVEL_UNKNOWN;
    e.params =
        t.0.iter()
            .filter(user)
            .take(PARAMS_MAX)
            .map(|x| (x.name.clone(), x.value.clone()))
            .collect();
    if let Some(p) = h.products.first() {
        e.product = p.target();
        e.product_half = p
            .window
            .float("MS:1000828")
            .filter(|lo| p.window.float("MS:1000829") == Some(*lo));
    }
    #[cfg(feature = "precursori")]
    {
        e.precursors = h
            .precursors
            .iter()
            .map(|s| precursor(s, &mut e.params))
            .collect();
        // a selected ion or a target written outside a `<precursor>`
        if e.precursors.is_empty() && (t.has("MS:1000744") || t.has("MS:1000827")) {
            e.precursors
                .push(precursor(&Stage::loose(t), &mut Vec::new()));
        }
        e.scan_params = scan_terms(t, &mut e.params);
        e.cv_params = TYPES
            .iter()
            .filter_map(|a| t.get(a))
            .take(1)
            .map(|x| CvPar::new(&x.acc, &x.name, &x.value))
            .collect();
    }
    ScanExtra {
        extra: e,
        ic: h.ic_ref.clone(),
    }
}
