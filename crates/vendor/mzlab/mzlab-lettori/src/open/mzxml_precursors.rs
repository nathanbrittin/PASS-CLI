//! The precursor chain of an mzXML scan as the mzML we write has it (`SpectrumExtra::precursors`); used by `mzxml`.

use mzlab_core::mzmlwrite::{activation_from_name, Precursore};
use mzlab_core::readers::ScanEntry;

use super::mzxml::number;
use super::mzxml_scan::{attr, Head};

/// The number of the scan `id` (`scan=N`).
fn n(id: &str) -> Option<u64> {
    id.strip_prefix("scan=")?.parse().ok()
}

/// Whether the scans come in ascending number, as almost every file has them.
pub(super) fn ascending(index: &[ScanEntry]) -> bool {
    index.is_sorted_by_key(|v| n(&v.id).unwrap_or(0))
}

/// Whether the file has the scan `id`: a bisection finds it when the numbers are `ascending`.
fn in_file((index, ascending): (&[ScanEntry], bool), id: &str) -> bool {
    let Some(want) = n(id) else { return false };
    if !ascending {
        return index.iter().any(|v| n(&v.id) == Some(want));
    }
    index
        .binary_search_by_key(&want, |v| n(&v.id).unwrap_or(0))
        .is_ok()
}

/// The precursors of a scan as the mzML has them, outermost first: the m/z, charge, intensity, isolation width and activation of each `precursorMz`
/// and the collision energy of the scan (on the last one). The parent scan is named only if the file has it.
pub(super) fn precursors_of(t: &Head, index: (&[ScanEntry], bool)) -> Vec<Precursore> {
    let mut v: Vec<Precursore> = t
        .precursori
        .iter()
        .filter_map(|(g, mz)| {
            let mz: f64 = mz.trim().parse().ok().filter(|x: &f64| x.is_finite())?;
            // `isolationWidth` is the other name; 0 and -1 state nothing
            let meta = number(g, "windowWideness")
                .or_else(|| number(g, "isolationWidth").filter(|&w| w > 0.0))
                .map(|w| w / 2.0);
            let root = format!("scan={}", attr(g, "precursorScanNum").trim());
            Some(Precursore {
                selected_mz: Some(mz),
                charge: number(g, "precursorCharge")
                    .map(|z| z as i32)
                    .filter(|&z| z > 0),
                intensity: number(g, "precursorIntensity"),
                iso_target: Some(mz),
                iso_lower: meta,
                iso_upper: meta,
                activation: activation_from_name(attr(g, "activationMethod"))
                    .map(|(a, n)| vec![(a.to_string(), n.to_string())])
                    .unwrap_or_default(),
                energy: None,
                spectrum_ref: in_file(index, &root).then_some(root),
                ms_level: None,
            })
        })
        .collect();
    // versions 1.x state it on `precursorMz`
    let energy = number(t.scan, "collisionEnergy").or_else(|| {
        t.precursori
            .last()
            .and_then(|(g, _)| number(g, "collisionEnergy"))
    });
    if let (Some(p), Some(e)) = (v.last_mut(), energy) {
        p.energy = Some(("MS:1000045".into(), e));
    }
    v
}
