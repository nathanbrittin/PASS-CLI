//! The SCIEX TOF methods (`.dam`, `.wiff`): the scan range of a TOF experiment, the header masses that are no precursor, and the older layout of Analyst QS
//! (QSTAR), with one `MassRange{k}/CompoundDepParams` table per range instead of `MassRangeEx`. Python twin: `mzlab/reader/methodinfo.py`.

use super::{ascii, f32_at, named, num_param, pairs, round, Experiment, Kind, Param};
use crate::ole::Ole;

/// The lowest mass of a TOF MS/MS header taken as a precursor: Analyst saves 1, 2, ... (IDA) or 30 where no ion was chosen.
const LOWEST: f64 = 50.0;

/// One value of a parameter table: `ParameterData` holds the UTF-16 id, then the start value.
fn parameter(d: &[u8]) -> Option<(String, f64)> {
    let body = d.get(16..)?;
    let s = (0..body.len()).find(|&s| pairs(body, s, 6) >= 2)?;
    let n = pairs(body, s, 6);
    let id = ascii(body.get(s..s + 2 * n)?);
    Some((id, f32_at(d, 16 + s + 2 * n)?))
}

/// The parameters with a known name in the table `folder` (`Parameter0/ParameterData`, ...).
pub(super) fn table(ole: &Ole, folder: &str) -> Vec<Param> {
    (0..24)
        .map_while(|i| ole.read(&format!("{folder}Parameter{i}/ParameterData")))
        .filter_map(|d| {
            let (id, v) = parameter(&d)?;
            let nm = named(&id)?;
            Some(Param {
                id,
                label: nm.1,
                value: num_param(v),
                unit: nm.2,
            })
        })
        .collect()
}

/// Experiment `i` in the older layout, a scan with the distinct energies of its ranges; `None` when it has no `MassRange0` either.
pub(super) fn experiment(ole: &Ole, base: &str, i: usize) -> Option<Kind> {
    let at = format!("{}MassRange", super::periods::folder(ole, base, i));
    let all: Vec<Param> = (0..)
        .take_while(|k| ole.has(&format!("{at}{k}/MassRange")))
        .flat_map(|k| table(ole, &format!("{at}{k}/CompoundDepParams/")))
        .collect();
    if !ole.has(&format!("{at}0/MassRange")) {
        return None;
    }
    let distinct = |id: &str| {
        let mut v: Vec<f64> = all
            .iter()
            .filter(|p| p.id == id && p.value.is_finite())
            .map(|p| round(p.value, 2))
            .collect();
        crate::sortc::by(&mut v, |a, b| a.total_cmp(b));
        v.dedup();
        v
    };
    Some(Kind::Scan {
        range: None,
        ce: distinct("CE"),
        ces: distinct("CES"),
        dp: distinct("DP"),
        precursor: None,
        code: None,
    })
}

/// The scan range of a TOF experiment: two f64 at +66 and +74 of `ExperimentHeaderEx`, the scan window msconvert writes. The masses of the
/// range table of such an experiment are steps of Q1, not the range.
pub(super) fn tof_range(ole: &Ole, base: &str, i: usize) -> Option<[f64; 2]> {
    let exp = super::periods::folder(ole, base, i);
    let d = ole.read(&format!("{exp}ExperimentHeaderEx"))?;
    let at = |k: usize| Some(f64::from_le_bytes(d.get(k..k + 8)?.try_into().ok()?));
    let (a, b) = (at(66)?, at(74)?);
    (0.0 < a && a < b && b <= 1e5).then(|| [round(a, 2), round(b, 2)])
}

/// Takes away the header mass of the TOF MS/MS experiments where it is no isolated ion: a value below `LOWEST`, a SWATH method (the windows are in
/// `SWATHMethod`), or one mass repeated over experiments (IDA: the survey picks the precursor). The `.wiff` reader follows the same rule.
pub(super) fn drop_placeholders(ole: &Ole, base: &str, out: &mut [Experiment]) {
    let swath = ole
        .read(&format!("{base}DeviceMethod0/SWATHMethod"))
        .and_then(|d| Some(d.get(38..40)? != [0, 0]))
        .unwrap_or(false);
    let masses: Vec<f64> = out.iter().filter_map(tof_mass).collect();
    let repeated = masses
        .iter()
        .enumerate()
        .any(|(k, a)| masses.iter().skip(k + 1).any(|b| a == b));
    for e in out.iter_mut() {
        if tof_mass(e).is_some_and(|m| swath || repeated || m < LOWEST)
            && let Kind::Scan { precursor, .. } = &mut e.kind
        {
            *precursor = None;
        }
    }
}

fn tof_mass(e: &Experiment) -> Option<f64> {
    match &e.kind {
        Kind::Scan {
            code: Some(9),
            precursor,
            ..
        } => *precursor,
        _ => None,
    }
}
