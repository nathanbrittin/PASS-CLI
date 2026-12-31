//! The experiments of a sample read from the method (`ExperimentHeader`): scan-type code, level, precursor, polarity, and the activation values
//! (collision energy, isolation window) that the method lists for each scan experiment; `dependent_scans` drops the header mass of IDA experiments.
use super::{modes, tof, Experiment, SAMPLES};
use crate::methodinfo::{self, Method};
use crate::ole::Ole;
use modes::{CODE_PRODUCT, CODE_PRODUCT_ION, CODE_TOF_MSMS};

/// Offsets inside `ExperimentHeader`: the precursor m/z (f64), the Q1 resolution (u16), the scan-type code (u32) and the polarity (u32).
pub(super) const HEADER_PRECURSOR: usize = 42;
const HEADER_Q1: usize = crate::methodinfo::q1::OFFSET;
const HEADER_CODE: usize = 122;
const HEADER_POLARITY: usize = 86;

/// Half of the 0.7 m/z (FWHM) that Q1 transmits at unit resolution: the window of a quadrupole or trap scan (a TOF scan has `tof::HALF_WIDTH`).
const UNIT_HALF_WIDTH: f64 = 0.35;

/// Half of the isolation window (m/z) of a product-ion experiment, from the resolution its header gives to Q1: 0 low, 1 unit, 2 high, 3 open. Except at
/// unit resolution, where each kind of scan keeps its own value, these are the windows msconvert writes; another code has none. A header with no code is unit.
fn half_width(e: &Experiment) -> Option<f64> {
    let unit = match e.code {
        Some(CODE_TOF_MSMS) => tof::HALF_WIDTH,
        Some(CODE_PRODUCT | CODE_PRODUCT_ION) => UNIT_HALF_WIDTH,
        // Q1 does not isolate the ion of the other scans (precursor ion, neutral loss, MS3)
        _ => return Some(UNIT_HALF_WIDTH),
    };
    match e.q1 {
        None | Some(1) => Some(unit),
        Some(0) => Some(1.0),
        Some(2) => Some(0.25),
        Some(3) => Some(2.0),
        Some(_) => None,
    }
}

pub(super) fn experiments(ole: &Ole, sample: u32) -> Vec<Experiment> {
    let base = format!("MethodSubtree/Method{sample}/");
    let mut out = Vec::new();
    while let Some(d) = methodinfo::header(ole, &base, out.len()) {
        let code = d
            .get(HEADER_CODE..HEADER_CODE + 4)
            .and_then(|b| <[u8; 4]>::try_from(b).ok())
            .map(u32::from_le_bytes);
        let prec = d
            .get(HEADER_PRECURSOR..HEADER_PRECURSOR + 8)
            .map(|b| f64::from_le_bytes(b.try_into().unwrap_or([0; 8])))
            .filter(|p| p.is_finite() && *p > 0.0);
        let product = code == Some(CODE_PRODUCT);
        out.push(Experiment {
            code,
            level: if product { 2 } else { 1 },
            precursor: if product { prec } else { None },
            parent: None,
            fixed: None,
            ce: None,
            ces: None,
            dp: None,
            q1: d
                .get(HEADER_Q1..HEADER_Q1 + 2)
                .and_then(|b| b.try_into().ok())
                .map(u16::from_le_bytes),
            iso_half: None,
            range: None,
            window_s: None,
            acquired: Vec::new(),
            fill: None,
            polarity: d
                .get(HEADER_POLARITY..HEADER_POLARITY + 4)
                .and_then(|b| <[u8; 4]>::try_from(b).ok())
                .and_then(|b| match u32::from_le_bytes(b) {
                    0 => Some(1),
                    1 => Some(-1),
                    _ => None,
                }),
        });
    }
    out
}

/// The product-ion experiments of a sample acquired by IDA (it has a `DDERealTimeData` stream) are dependent scans: the survey picks their precursor at
/// every cycle, and the mass of their header is only the value the method was saved with: the header mass is dropped here and `Wiff::precursor_of` reads the
/// real one from that stream (level 2 stays; the channels group them as `dd:2:EPI`). True for such a sample: its index rows hold no point count at +26.
pub(super) fn dependent_scans(ole: &Ole, sample: u32, experiments: &mut [Experiment]) -> bool {
    if !ole.has(&format!("{SAMPLES}Sample{sample}/DDERealTimeData")) {
        return false;
    }
    experiments
        .iter_mut()
        .filter(|e| e.code == Some(CODE_PRODUCT))
        .for_each(|e| e.precursor = None);
    true
}

/// The scanned m/z range of every scan experiment, and the collision energy and the isolation window of the MS2 experiments: the method lists the energies of each scan experiment, and one value is the energy.
/// The spread (`CES`) of a product-ion experiment and the declustering potential of any scan experiment follow the same rule.
pub(super) fn activation(experiments: &mut [Experiment], method: &Option<Method>) {
    let Some(m) = method else { return };
    let one = |v: &[f64]| match v {
        [x] => Some(*x),
        _ => None,
    };
    for (i, e) in experiments.iter_mut().enumerate() {
        // a SWATH window is the method's (7.5 to 16 m/z, set by `extended::refine`)
        if e.iso_half.is_none() && (e.level >= 2 || e.code == Some(CODE_TOF_MSMS)) {
            e.iso_half = half_width(e);
        }
        let Some(x) = m.experiments.iter().find(|x| x.index == i) else {
            continue;
        };
        let methodinfo::Kind::Scan {
            range, ce, ces, dp, ..
        } = &x.kind
        else {
            continue;
        };
        e.fill = x.fill;
        e.range = *range;
        e.dp = one(dp);
        if e.level >= 2 {
            e.ce = one(ce);
            e.ces = one(ces);
        }
    }
}

#[cfg(test)]
#[path = "experiments_tests.rs"]
mod tests;
