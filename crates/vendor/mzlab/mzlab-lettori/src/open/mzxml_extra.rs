//! What the mzML we write has of an mzXML scan beyond its points: whether it is a profile, the stated TIC, the FAIMS voltage, the window, the
//! precursors and the `userParam`s; used by `mzxml`.

use mzlab_core::mzmlwrite::{CvPar, SpectrumExtra};
use mzlab_core::readers::ScanEntry;

use super::mzxml::number;
use super::mzxml_header::Cabin;
use super::mzxml_precursors::precursors_of;
use super::mzxml_scan::{self as scan, attr, Head, Tag};

/// Whether a scan is a profile: what it says (`centroided`), else what `dataProcessing` says, else the `p`/`c` after the polarity of a Thermo
/// filter line. A file that says nothing (the profile output of ReAdW) is a profile when its points go down to zero, which a peak list does not.
pub(super) fn profile(t: &Head, cabin: &Cabin, p: &scan::Peaks) -> bool {
    match attr(t.scan, "centroided") {
        "1" => return false,
        "0" => return true,
        _ => {}
    }
    if let Some(c) = cabin.centroidi {
        return !c;
    }
    let mut words = attr(t.scan, "filterLine").split_ascii_whitespace();
    if words.any(|w| w == "+" || w == "-") {
        match words.next() {
            Some("p") => return true,
            Some("c") => return false,
            _ => {}
        }
    }
    p.intensities.len() > 2 && p.intensities.contains(&0.0)
}

/// The `userParam`s, the window and the precursors of a scan for the mzML we write.
pub(super) fn extra_of(t: &Head, index: (&[ScanEntry], bool), cabin: &Cabin) -> SpectrumExtra {
    let id = attr(t.scan, "msInstrumentID");
    let ic = (cabin.instruments.len() > 1)
        .then(|| cabin.instruments.iter().position(|i| i.0 == id))
        .flatten()
        .and_then(|i| u8::try_from(i + 1).ok());
    let mut e = SpectrumExtra {
        ic: ic.unwrap_or(0),
        sim: attr(t.scan, "scanType").eq_ignore_ascii_case("SIM"),
        observed: number(t.scan, "lowMz").is_some() && number(t.scan, "highMz").is_some(),
        // what the file states, not a sum of the points kept (a 0 is a writer that did not compute it)
        tic: number(t.scan, "totIonCurrent").filter(|&x| x > 0.0),
        // `cv` is the name a writer of 3.1 gives it
        scan_params: number(t.scan, "compensationVoltage")
            .or_else(|| number(t.scan, "cv"))
            .map(|v| CvPar {
                accession: "MS:1001581".into(),
                name: "FAIMS compensation voltage".into(),
                value: v.to_string(),
                unit: Some(("UO:0000218".into(), "volt".into())),
            })
            .into_iter()
            .collect(),
        window: number(t.scan, "startMz").zip(number(t.scan, "endMz")),
        precursors: precursors_of(t, index),
        ..SpectrumExtra::default()
    };
    let mut add = |g: Tag, names: &[&str]| {
        for n in names {
            if !attr(g, n).is_empty() {
                e.params
                    .push((format!("mzXML {n}"), attr(g, n).to_string()));
            }
        }
    };
    add(t.scan, &["collisionEnergy", "scanType", "filterLine"]);
    for p in &t.precursori {
        add(
            p.0,
            &[
                "precursorCharge",
                "precursorIntensity",
                "activationMethod",
                "windowWideness",
            ],
        );
    }
    e
}
