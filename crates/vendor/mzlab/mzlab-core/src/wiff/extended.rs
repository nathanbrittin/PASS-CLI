//! What the readers module (feature `estesi`) adds to the `.wiff` reader: the scan types of the other QTRAPs and the check that nothing
//! the reader does not know is read as a full scan. Known: Q1 full scan (0), MRM (4), precursor-ion scan (5), product-ion scan (6), neutral-loss scan (7), product-ion / EPI (11) and
//! survey / full scan (15). The TOF codes and any other code are `err.file.wiffScanType`, a lone `.wiff` of SCIEX OS `err.file.wiffNeeds2`.

use super::experiments::{self, HEADER_PRECURSOR};
use super::{bad, modes, Experiment, Wiff};

use crate::error::Result;
use crate::methodinfo::{header, periods};
use crate::mzmlwrite::Header;
use crate::ole::Ole;

pub use super::modes::{
    spectrum_term, CODE_MS3, CODE_NEUTRAL_LOSS, CODE_PRECURSOR_ION, CODE_PRODUCT_ION,
};

/// Offset of the second precursor (f64) of an MS3 experiment in `ExperimentHeaderQTrapEX`.
const QTRAP_PRECURSOR2: usize = 64;

/// The positive finite f64 at `at` of `stream`.
fn f64_at(ole: &Ole, stream: &str, at: usize) -> Option<f64> {
    let b = ole.read(stream)?;
    let v = f64::from_le_bytes(b.get(at..at + 8)?.try_into().ok()?);
    (v.is_finite() && v > 0.0).then_some(v)
}

/// The detection window of each scheduled MRM experiment (`Experiment::window_s`), and when each of its transitions was acquired in this sample.
pub(crate) fn mark_windows(ole: &Ole, sample: u32, experiments: &mut [super::Experiment]) {
    let no = method_no(ole, sample);
    // no file shows how these streams number the experiments of a second period: the windows are then those of the method
    let one = super::period_count(ole, no) <= 1;
    for (i, e) in experiments.iter_mut().enumerate() {
        e.window_s = crate::method_wiff::scheduled(ole, no, i);
        if e.window_s.is_some() && one {
            e.acquired = acquired(ole, sample, i).unwrap_or_default();
        }
    }
}

/// When each transition of experiment `i` was acquired (min), from the streams `sMRMPro_adw<i + 1>` of the sample: `sMRMPro_adw_Info` has the number of
/// transitions (u32 at +36), `sMRMPro_adw_Times` a 32-byte head, then the start and the end of each (u32, ms). A method that lets the instrument follow a late or wide peak has this stream: the real
/// end is then after the one of the method. `None` when the two do not agree.
fn acquired(ole: &Ole, sample: u32, i: usize) -> Option<Vec<[f64; 2]>> {
    let at = format!(
        "SampleSubtree/Sample{sample}/SampleDAM/sMRMPro_adw{}/sMRMPro_adw_",
        i + 1
    );
    let info = ole.read(&format!("{at}Info"))?;
    let n = u32::from_le_bytes(info.get(36..40)?.try_into().ok()?);
    let d = ole.read(&format!("{at}Times"))?;
    let ms = |b: &[u8]| Some(f64::from(u32::from_le_bytes(b.try_into().ok()?)));
    let rows = d.get(32..)?;
    if rows.len() as u64 != u64::from(n) * 8 {
        return None;
    }
    rows.chunks_exact(8)
        .map(|r| Some([ms(r.get(..4)?)? / 60e3, ms(r.get(4..)?)? / 60e3]))
        .collect()
}

pub(crate) use super::method_no;

/// The method of `sample` read from the method that stands for it (`method_no`), for the samples without a `MethodN` of their own.
pub(crate) fn fallback_method(ole: &Ole, sample: u32) -> Option<crate::methodinfo::Method> {
    crate::methodinfo::method_of_sample(ole, method_no(ole, sample))
}

/// The experiments of `sample` checked: a scan type this reader does not know is an error. The precursor-ion,
/// product-ion (6) and neutral-loss scans are MS2. The mass of the header is the selected ion of a product-ion scan, the product Q3
/// stays on of a precursor-ion scan (written in its `<productList>`) and the loss in Da of a neutral-loss scan (`fixed`; the scan has no precursor and no isolation window).
pub(super) fn refine(ole: &Ole, sample: u32, mut ex: Vec<Experiment>) -> Result<Vec<Experiment>> {
    let m = method_no(ole, sample);
    if ex.is_empty() && m != sample {
        ex = experiments::experiments(ole, m);
    }
    let base = format!("MethodSubtree/Method{m}/");
    for (i, e) in ex.iter_mut().enumerate() {
        match e.code {
            Some(c) if super::modes::nativo(Some(c)) => {}
            Some(c @ (CODE_PRECURSOR_ION | CODE_PRODUCT_ION | CODE_NEUTRAL_LOSS)) => {
                let header = header(ole, &base, i).unwrap_or_default();
                e.level = 2;
                let mass = header
                    .get(HEADER_PRECURSOR..HEADER_PRECURSOR + 8)
                    .map(|b| f64::from_le_bytes(b.try_into().unwrap_or([0; 8])))
                    .filter(|m| m.is_finite() && *m > 0.0);
                // a neutral-loss scan selects no precursor: its header mass is the loss in Da, kept in `fixed` only
                if c == CODE_NEUTRAL_LOSS {
                    e.fixed = mass;
                } else {
                    e.precursor = mass;
                }
            }
            // a TOF MS/MS scan: its precursor and window come from `tof_msms`
            Some(modes::CODE_TOF_MSMS) => e.level = 2,
            Some(CODE_MS3) => {
                let exp = periods::folder(ole, &base, i);
                let first = f64_at(ole, &format!("{exp}ExperimentHeader"), HEADER_PRECURSOR);
                let second = f64_at(
                    ole,
                    &format!("{exp}ExperimentHeaderQTrapEX"),
                    QTRAP_PRECURSOR2,
                );
                // a header that holds one mass only is read as an MS2 of it rather than refused
                (e.level, e.precursor, e.parent) = match (first, second) {
                    (Some(a), Some(b)) => (3, Some(b), Some(a)),
                    (a, b) => (2, a.or(b), None),
                };
            }
            Some(c) if !super::modes::confirmed(Some(c)) => {
                // a `.wiff.scan` is here, so the spectra are not in a `.wiff2`: say the scan type is not read (a lone `.wiff` is `listing::no_scan`)
                return Err(super::scan_type_error(c, i + 1));
            }
            Some(_) => {}
            None => return Err(bad(&format!("no scan type code (experiment {})", i + 1))),
        }
    }
    tof_msms(ole, m, &mut ex);
    Ok(ex)
}

/// The selected ion and isolation window of the TOF MS/MS experiments of method `m`. The header mass is not the isolated m/z of a SWATH window (its centre
/// differs), so a SWATH method gives each experiment its own window, when it lists one for each of them. Otherwise a targeted method (MRM-HR) gives every
/// experiment its mass in the header, the selected ion as ProteoWizard states it, and may take one mass in several experiments; masses that are all equal are
/// a placeholder (IDA, DDA: the survey picks the precursor, `precursor_of`) and are left out.
fn tof_msms(ole: &Ole, m: u32, ex: &mut [Experiment]) {
    let which: Vec<usize> = (0..ex.len())
        .filter(|&i| {
            ex.get(i)
                .is_some_and(|e| e.code == Some(modes::CODE_TOF_MSMS))
        })
        .collect();
    let windows = super::tof::swath_windows(ole, m);
    if !windows.is_empty() && windows.len() == which.len() {
        // rounded to a micro-m/z so that 98.0 - 49.5 does not give 48.5000000001
        let round = |x: f64| (x * 1e6).round() / 1e6;
        for (&i, &(lo, hi)) in which.iter().zip(&windows) {
            if let Some(e) = ex.get_mut(i) {
                (e.precursor, e.iso_half) =
                    (Some(round((lo + hi) / 2.0)), Some(round((hi - lo) / 2.0)));
            }
        }
        return;
    }
    let masses: Vec<Option<f64>> = which.iter().map(|&i| header_mass(ole, m, i)).collect();
    if targeted(&masses) {
        for (&i, &mass) in which.iter().zip(&masses) {
            if let Some(e) = ex.get_mut(i) {
                e.precursor = mass;
            }
        }
    }
}

/// True when every experiment has a mass and they are not all equal, or there is one experiment (a targeted method); equal masses are a placeholder.
fn targeted(masses: &[Option<f64>]) -> bool {
    masses.iter().all(Option::is_some)
        && (masses.len() == 1 || masses.iter().any(|m| Some(m) != masses.first()))
}

/// The mass of the header of experiment `i` of method `m`, when it is a plausible m/z.
fn header_mass(ole: &Ole, m: u32, i: usize) -> Option<f64> {
    let exp = periods::folder(ole, &format!("MethodSubtree/Method{m}/"), i);
    f64_at(ole, &format!("{exp}ExperimentHeader"), HEADER_PRECURSOR)
        .filter(|v| v.is_finite() && *v > 0.0)
}

impl Wiff {
    /// True when the engine's reader (written for the 3200 QTRAP: full scans, product-ion scans and dense MRM) would not read this sample as the file is:
    /// another instrument model, a scan type besides those three, or a scheduled MRM experiment (its sparse blocks; a file with no Log has no model to tell).
    pub fn variant(&self) -> bool {
        let other_model = self
            .model
            .as_deref()
            .is_some_and(|m| !m.replace(' ', "").contains("3200QTRAP"));
        other_model
            || self
                .experiments
                .iter()
                .any(|e| !super::modes::nativo(e.code) || e.window_s.is_some())
    }
}

/// The instrument of the mzML for the models the Log names, as `(accession, name)`; `m` is the `Component ID` without spaces and in lower case.
/// Every accession and name is a term of the PSI-MS CV v4.2.6 kept in `data/psims-cv.json`. Longer keys come first (`contains` takes the first hit).
/// A model with no term there (e.g. «QTRAP 7500») is not listed: its name goes out as the text of the generic term (`instrument_term`), never as a made-up accession.
fn instrument_cv(m: &str) -> Option<(&'static str, &'static str)> {
    const MODELS: [(&str, &str, &str); 27] = [
        ("qtrap6500+", "MS:1002582", "QTRAP 6500+"),
        ("qtrap6500", "MS:1002581", "QTRAP 6500"),
        ("qtrap5500", "MS:1000931", "QTRAP 5500"),
        ("qtrap4500", "MS:1002580", "QTRAP 4500"),
        ("4000qtrap", "MS:1000139", "4000 QTRAP"),
        ("api4000", "MS:1000147", "API 4000"),
        ("api5000", "MS:1000654", "API 5000"),
        ("api3200", "MS:1000653", "API 3200"),
        ("triplequad3500", "MS:1002591", "Triple Quad 3500"),
        ("triplequad4500", "MS:1002592", "Triple Quad 4500"),
        (
            "triplequad5500+qtrapready",
            "MS:1003458",
            "Triple Quad 5500+ QTRAP Ready",
        ),
        ("triplequad5500+", "MS:1003457", "Triple Quad 5500+"),
        ("triplequad5500", "MS:1002593", "Triple Quad 5500"),
        ("triplequad6500+", "MS:1002595", "Triple Quad 6500+"),
        ("triplequad6500", "MS:1002594", "Triple Quad 6500"),
        ("triplequad7500", "MS:1003144", "Triple Quad 7500"),
        ("sciex7500+", "MS:1003445", "SCIEX 7500+"),
        ("qstarelite", "MS:1000655", "QSTAR Elite"),
        ("qstarxl", "MS:1000657", "QSTAR XL"),
        ("qstarpulsar", "MS:1000656", "QSTAR Pulsar"),
        ("tripletof4600", "MS:1002583", "TripleTOF 4600"),
        ("tripletof5600+", "MS:1002584", "TripleTOF 5600+"),
        ("tripletof5600", "MS:1000932", "TripleTOF 5600"),
        ("tripletof6600+", "MS:1003456", "TripleTOF 6600+"),
        ("tripletof6600", "MS:1002533", "TripleTOF 6600"),
        ("zenotof7600+", "MS:1003444", "ZenoTOF 7600+"),
        ("zenotof7600", "MS:1003293", "ZenoTOF 7600"),
    ];
    MODELS
        .iter()
        .find(|(k, _, _)| m.contains(k))
        .map(|&(_, a, n)| (a, n))
}

impl Wiff {
    /// The header of the mzML as the readers module writes it: the instrument CV term of the model when it is one of the known (the generic term and
    /// the model as a userParam otherwise) and the spectrum types the experiments produce in the file content.
    pub(crate) fn header_estesi(&self, name: &str, scan_sha1: Option<String>) -> Header {
        let mut h = self.header(name, scan_sha1, false);
        let key = self.model.as_deref().map(|m| {
            m.chars()
                .filter(|c| !c.is_whitespace() && *c != '\u{2122}')
                .collect::<String>()
                .to_lowercase()
        });
        if let Some((acc, term)) = key
            .as_deref()
            .filter(|k| !k.contains("3200qtrap"))
            .and_then(instrument_cv)
        {
            h.instrument = Some((acc.to_string(), term.to_string()));
        }
        for e in &self.experiments {
            if let Some((acc, term)) = spectrum_term(e.code)
                && !h.content.iter().any(|(a, _)| a == acc)
            {
                h.content.push((acc.to_string(), term.to_string()));
            }
        }
        h
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]
    use super::super::Wiff;
    use super::instrument_cv;
    use crate::error::Error;

    fn header_of(model: &str) -> crate::mzmlwrite::Header {
        let mut w = Wiff::refused(1, 0, Error::new("x"));
        w.model = Some(model.to_string());
        w.wiff_sha1 = Some("aa".into());
        w.header_estesi("a.wiff", None)
    }

    /// The header of a synthetic file of each model names the model: the CV term when the vocabulary has one, otherwise the generic term and the
    /// real name as a userParam (never the bare generic literal alone).
    #[test]
    fn the_header_names_the_real_model() {
        for (log, acc, name) in [
            ("Triple Quad 5500", "MS:1002593", "Triple Quad 5500"),
            ("Triple Quad 6500+", "MS:1002595", "Triple Quad 6500+"),
            ("API 5000", "MS:1000654", "API 5000"),
            ("QSTAR Elite", "MS:1000655", "QSTAR Elite"),
            ("QSTAR XL", "MS:1000657", "QSTAR XL"),
            ("API 3200", "MS:1000653", "API 3200"),
            // as SCIEX OS writes them
            ("SCIEX QTRAP 5500", "MS:1000931", "QTRAP 5500"),
            ("ZenoTOF 7600 System", "MS:1003293", "ZenoTOF 7600"),
            (
                "SCIEX Triple Quad\u{2122} 7500",
                "MS:1003144",
                "Triple Quad 7500",
            ),
        ] {
            let h = header_of(log);
            assert_eq!(h.instrument, Some((acc.into(), name.into())), "{log}");
            assert!(h.run_params.is_empty(), "{log}");
        }
        let h = header_of("QTRAP 7500");
        assert_eq!(
            h.instrument,
            Some(("MS:1000031".into(), "QTRAP 7500".into()))
        );
        // the 3200 QTRAP keeps its own term (the probe and the engine reader treat it apart)
        assert_eq!(
            header_of("3200 QTRAP").instrument.map(|i| i.0),
            Some("MS:1000651".to_string())
        );
    }

    /// Each model the Log can name gives the term of the PSI-MS CV (checked against the table kept in the repository, never a typed accession).
    #[test]
    fn every_model_maps_to_its_own_term_of_the_psi_ms_cv() {
        let cv: serde_json::Value =
            serde_json::from_str(include_str!("../../data/psims-cv.json")).unwrap();
        let name_of = |acc: &str| {
            cv["terms"]
                .as_array()
                .unwrap()
                .iter()
                .find(|t| t[0] == acc && t[2] == 0)
                .map(|t| t[1].as_str().unwrap().to_string())
        };
        for (log, acc) in [
            ("Triple Quad 5500", "MS:1002593"),
            ("Triple Quad 5500+", "MS:1003457"),
            ("Triple Quad 5500+ QTRAP Ready", "MS:1003458"),
            ("Triple Quad 6500", "MS:1002594"),
            ("Triple Quad 6500+", "MS:1002595"),
            ("Triple Quad 7500", "MS:1003144"),
            ("SCIEX 7500+", "MS:1003445"),
            ("Triple Quad 3500", "MS:1002591"),
            ("API 5000", "MS:1000654"),
            ("API 3200", "MS:1000653"),
            ("QTRAP 6500+", "MS:1002582"),
            ("QTRAP 5500", "MS:1000931"),
            ("TripleTOF 4600", "MS:1002583"),
            ("Triple TOF 5600", "MS:1000932"),
            ("TripleTOF 5600+", "MS:1002584"),
            ("TripleTOF 6600+", "MS:1003456"),
        ] {
            let key = log.replace(' ', "").to_lowercase();
            let (a, n) = instrument_cv(&key).unwrap_or_else(|| panic!("{log}: no term"));
            assert_eq!(a, acc, "{log}");
            assert_eq!(name_of(a).as_deref(), Some(n), "{log}: name of {a}");
        }
    }

    /// A model with no term in the CV (the QTRAP 7500) gets none: its name is written as a userParam, no accession is invented.
    #[test]
    fn a_model_without_a_term_is_not_given_one() {
        assert_eq!(instrument_cv("qtrap7500"), None);
        assert_eq!(instrument_cv("x500qtof"), None);
    }
}

#[cfg(test)]
mod tof_mass_tests {
    use super::targeted;

    #[test]
    fn a_targeted_method_has_its_masses_and_a_placeholder_one_mass_for_all() {
        assert!(targeted(&[Some(75.0), Some(76.0), Some(174.1)]));
        // one precursor in two experiments, for two product ranges
        assert!(targeted(&[Some(75.0), Some(174.1), Some(75.0)]));
        assert!(targeted(&[Some(75.0)]));
        assert!(!targeted(&[Some(829.5), Some(829.5), Some(829.5)]));
        assert!(!targeted(&[Some(75.0), None]));
        assert!(!targeted(&[]));
    }
}
