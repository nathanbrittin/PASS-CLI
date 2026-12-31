//! What a file holds, as PSI-MS terms: the kind of each chromatogram and the `fileContent` of a conversion.

use super::{cv, Header};
use crate::mzml::ChromKind;
use crate::readers::{ChromatogramEntry, ScanEntry};

type Term = (&'static str, &'static str);

const MS1: &str = "MS:1000579";
const CENTROID: Term = ("MS:1000127", "centroid spectrum");
const PROFILE: Term = ("MS:1000128", "profile spectrum");

/// The PSI-MS term of a trace. One of the device (pump, oven, detector) is a temperature or a flow rate when its name or its unit says so, else
/// `chromatogram type`: the vocabulary has no term for the others.
fn kind(k: ChromKind, id: &str, unit: &str) -> Term {
    match k {
        ChromKind::Tic => ("MS:1000235", "total ion current chromatogram"),
        ChromKind::Bpc => ("MS:1000628", "basepeak chromatogram"),
        ChromKind::Srm => ("MS:1001473", "selected reaction monitoring chromatogram"),
        ChromKind::Sic => ("MS:1001472", "selected ion monitoring chromatogram"),
        ChromKind::Pda => ("MS:1000812", "absorption chromatogram"),
        ChromKind::Pressure => ("MS:1003019", "pressure chromatogram"),
        ChromKind::Analog | ChromKind::Other => {
            let name = id.to_ascii_lowercase();
            if name.contains("temperature") || matches!(unit, "°C" | "degree Celsius" | "kelvin") {
                ("MS:1002715", "temperature chromatogram")
            } else if name.contains("flow rate")
                || name.contains("flowrate")
                || (name.contains("flow") && unit.ends_with("/min"))
            {
                ("MS:1003020", "flow rate chromatogram")
            } else {
                ("MS:1000626", "chromatogram type")
            }
        }
    }
}

/// The array and the unit of the values of a trace, as `Encoder::array` names them. A unit that PSI-MS gives an array is written on it (a percentage as
/// msconvert does); any other one (`mL/min`, `mAU`) leaves the counts, and the userParam `unit` says it. The values are never scaled to fit a term.
pub(super) fn values(k: ChromKind, unit: &str) -> (&'static str, &'static str) {
    match (k, unit.trim()) {
        (ChromKind::Pressure, "pascal") => ("pressure", "pascal"),
        (ChromKind::Analog | ChromKind::Other | ChromKind::Pda, u) => match u {
            "µL/min" | "μL/min" | "uL/min" | "ul/min" | "microliters per minute" => {
                ("flow", "ul/min")
            }
            "°C" | "degree Celsius" => ("temperature", "celsius"),
            "kelvin" => ("temperature", "kelvin"),
            "%" | "percent" => ("intensity", "percent"),
            "AU" | "absorbance unit" => ("intensity", "au"),
            _ => ("intensity", "counts"),
        },
        (_, "counts per second") => ("intensity", "cps"),
        _ => ("intensity", "counts"),
    }
}

/// Whether the unit of a trace goes in a userParam: the term of its values cannot say it. An ion trace is in detector counts unless its reader says otherwise (the volts
/// of a Faraday cup, counts per second).
pub(super) fn unit_said(k: ChromKind, unit: &str) -> bool {
    let kind = match k {
        ChromKind::Pressure | ChromKind::Analog | ChromKind::Other | ChromKind::Pda => true,
        ChromKind::Sic => unit != "number of detector counts",
        _ => false,
    };
    kind && !unit.is_empty()
}

/// The cvParam of a trace (`kind`).
pub(super) fn kind_term(k: ChromKind, id: &str, unit: &str) -> String {
    let (acc, name) = kind(k, id, unit);
    cv(acc, name, "")
}

/// The `fileContent` of `h` made true to what the conversion writes: the spectrum types of the levels of `scans`, the representation (`profile`: every
/// spectrum has this one; `None`: what the reader said), the optical spectra and the kinds of the ion and optical traces (the vocabulary keeps the device ones out of `fileContent`). A reader says only what it knows, and a file with no MS1 scan must not claim one.
pub(crate) fn file_content(
    h: &mut Header,
    scans: &[ScanEntry],
    profile: Option<bool>,
    optical: bool,
    traces: &[ChromatogramEntry],
) {
    // a SIM scan is no MS1 spectrum; the filter of a Thermo scan names it
    let ms1 = |v: &ScanEntry| v.livello == 1 && !v.filtro.contains(" SIM ");
    h.no_ms1 = !scans.iter().any(ms1);
    let given = std::mem::take(&mut h.content);
    let own = |a: &str| {
        given.iter().any(|(x, _)| x == a)
            && matches!(a, "MS:1000341" | "MS:1000326" | "MS:1000325" | "MS:1000583")
    };
    let mut add = |(acc, name): (&str, &str)| {
        if h.content.iter().all(|(a, _)| a != acc) {
            h.content.push((acc.into(), name.into()));
        }
    };
    if scans.iter().any(|v| v.livello == 1 && !ms1(v)) {
        add(("MS:1000582", "SIM spectrum"));
    }
    if scans.iter().any(|v| v.livello == 0) {
        add(("MS:1000294", "mass spectrum"));
    }
    // a type of its own stands in place of `MSn`, unless the reader says that the run has both
    let both = given.iter().any(|(a, _)| a == "MS:1000580");
    if scans.iter().any(|v| v.livello > 1) && (both || !given.iter().any(|(a, _)| own(a))) {
        add(("MS:1000580", "MSn spectrum"));
    }
    for (a, n) in &given {
        let representation = a == CENTROID.0 || a == PROFILE.0;
        let written = match a.as_str() {
            MS1 | "MS:1000580" | "MS:1000582" => false,
            _ if representation => profile.is_none() && !scans.is_empty(),
            _ => true,
        };
        if written {
            add((a, n));
        }
    }
    match profile.filter(|_| !scans.is_empty()) {
        Some(true) => add(PROFILE),
        Some(false) => add(CENTROID),
        None => {}
    }
    if optical {
        add(("MS:1000804", "electromagnetic radiation spectrum"));
    }
    let device = [ChromKind::Pressure, ChromKind::Analog, ChromKind::Other];
    for t in traces.iter().filter(|t| !device.contains(&t.tipo)) {
        add(kind(t.tipo, &t.id, &t.unita));
    }
    if h.no_ms1 && h.content.is_empty() {
        let all = ("MS:1000524".into(), "data file content".into());
        h.content.push(all);
    }
}

#[cfg(test)]
#[path = "content_tests.rs"]
mod tests;

/// The same for a spectrum, changing `id` in place. A run can have hundreds of thousands of spectra: `seen` keeps only a hash of each id.
pub(super) fn unique_spectrum_id(seen: &mut std::collections::HashSet<u64>, id: &mut String) {
    let hash = |s: &str| {
        use std::hash::{Hash, Hasher};
        let mut h = std::collections::hash_map::DefaultHasher::new();
        s.hash(&mut h);
        h.finish()
    };
    if seen.insert(hash(id)) {
        return;
    }
    let base = std::mem::take(id);
    for n in 2u64.. {
        *id = format!("{base} ({n})");
        if seen.insert(hash(id)) {
            break;
        }
    }
}

/// The id to write: an mzML id must be unique, and vendor files repeat SRM names, so a repeat gets " (2)", " (3)". `seen` stays sorted.
pub(super) fn unique_id(seen: &mut Vec<String>, id: &str) -> String {
    let (mut name, mut n) = (id.to_string(), 1);
    loop {
        match seen.binary_search(&name) {
            Ok(_) => n += 1,
            Err(at) => {
                seen.insert(at, name.clone());
                return name;
            }
        }
        name = format!("{id} ({n})");
    }
}
