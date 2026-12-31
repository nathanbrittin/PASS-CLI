//! The TDC blocks of the SCIEX TOF instruments (QSTAR, TripleTOF, ZenoTOF) in a `.wiff.scan`: decoded by `dad::decode_tof_block`, turned into m/z with the
//! calibration the sample keeps for each scan or, on a QSTAR, for the run (`dad::TofSampleData`). A point is a bin with its ion count; nothing else is stored, so the scan is
//! sparse profile data. Checked against ProteoWizard's mzML in `tests/wiff_tof_reference.rs`.

use super::bad;
use super::dad::{decode_old_tof_block, decode_tof_block, tof_bin_step, TofSampleData};
use super::modes::is_tof;
use super::scan::{Block, Points};
use super::tof_tokens::count_tof_block;
use super::{Experiment, Record};
use crate::error::Result;
use crate::idxread::ReadAt;
use crate::ole::Ole;

/// Half of the isolation window (m/z) of a TOF MS/MS scan whose method gives no window (targeted, DDA, IDA) and leaves Q1 at unit resolution: the 0.5
/// ProteoWizard writes for it. The other resolutions are in `experiments::half_width`.
pub(super) const HALF_WIDTH: f64 = 0.5;

/// What turns the ticks of a block into m/z: $m/z = ((\text{tick} \cdot dt - t_0) \cdot a)^2$, with `step` ticks per bin.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Tof {
    pub a: f64,
    pub t0: f64,
    pub dt: f64,
    pub step: u32,
    /// The block starts with its tokens (`dad::decode_old_tof_block`).
    pub old: bool,
}

impl Tof {
    // PASS: the tick as a float, for `zeros_at_gaps`.
    fn mz_at(&self, tick: f64) -> f64 {
        let root = ((tick * self.dt - self.t0) * self.a).max(0.0);
        root * root
    }
}

/// Sets `Record::tof` of the scans of the TOF experiments (`codes` 8 and 9): the calibration of scan `cycle * n_exp + experiment`, the bin step of the experiment.
/// A scan with no calibration (`TofSampleData::calibration_of`) keeps `None`, so it is counted as damaged and never read with a guess; a TOF sample with no calibration at all is refused.
pub(super) fn mark(
    ole: &Ole,
    sample: u32,
    experiments: &[Experiment],
    records: &mut [Record],
) -> Result<()> {
    let n_exp = experiments.len().max(1);
    if !experiments.iter().any(|e| e.code.is_some_and(is_tof)) {
        return Ok(());
    }
    let Some(data) = TofSampleData::read(ole, sample) else {
        return Err(bad("TOF scans without TDC calibration"));
    };
    let steps: Vec<Option<u32>> = (0..experiments.len())
        .map(|i| tof_bin_step(ole, sample, i))
        .collect();
    for r in records.iter_mut() {
        if !experiments
            .get(r.experiment)
            .and_then(|e| e.code)
            .is_some_and(is_tof)
        {
            continue;
        }
        let (Some(&Some(step)), Some((a, t0))) = (
            steps.get(r.experiment),
            data.calibration_of(r.cycle * n_exp + r.experiment),
        ) else {
            continue;
        };
        r.tof = Some(Tof {
            a,
            t0,
            dt: data.tdc_bin_time_ns,
            step,
            old: ole.long_heads(),
        });
    }
    Ok(())
}

/// The block of `r` read as a TDC block: its points (`keep`) or only their number. A block that is not one is damaged, never a scan.
pub(super) fn read_block(
    scan: &mut dyn ReadAt,
    scan_len: u64,
    r: &Record,
    t: &Tof,
    keep: bool,
) -> Result<Block> {
    // a row with no block (a cycle with no ion) is an empty scan, left out like the other readers' empty scans
    if r.size == 0 {
        return Ok(Block::Counted { n: 0, version: 2 });
    }
    let Ok(len) = usize::try_from(r.data_end().min(scan_len).saturating_sub(r.at)) else {
        return Ok(Block::Damaged);
    };
    let mut bytes = vec![0u8; len];
    scan.read_at(r.at, &mut bytes)?;
    if !keep {
        return Ok(match count_tof_block(&bytes, t.old, t.step) {
            Ok(n) => Block::Counted { n, version: 2 },
            Err(_) => Block::Damaged,
        });
    }
    let decode = if t.old {
        decode_old_tof_block
    } else {
        decode_tof_block
    };
    let Ok(points) = decode(&bytes, t.step) else {
        return Ok(Block::Damaged);
    };
    // PASS: only the bins with ions are stored; zeros are put at the gaps, as in the other blocks.
    let (ticks, intensity) = super::scan::zeros_at_gaps(
        points.iter().map(|&(tick, _)| f64::from(tick)).collect(),
        points.iter().map(|&(_, n)| f64::from(n)).collect(),
        f64::from(t.step),
    );
    Ok(Block::Scan(Points {
        mz: ticks.into_iter().map(|tick| t.mz_at(tick)).collect(),
        intensity,
        version: 2,
        ranges: Vec::new(),
    }))
}

/// The SWATH windows of method `method`, `(lower, upper)` m/z in the order of the TOF MS/MS experiments (see `windows_of`).
#[cfg(feature = "estesi")]
pub(super) fn swath_windows(ole: &Ole, method: u32) -> Vec<(f64, f64)> {
    ole.read(&format!(
        "MethodSubtree/Method{method}/DeviceMethod0/SWATHMethod"
    ))
    .map(|d| windows_of(&d))
    .unwrap_or_default()
}

/// The `SWATHMethod` stream of a device method: a u16 count at +38 and, from +40, one 20-byte entry per window (lower f64, upper f64, an f32).
/// A method with no windows (every DDA method) gives none; an entry that is not a window is left out.
#[cfg(any(test, feature = "estesi"))]
fn windows_of(d: &[u8]) -> Vec<(f64, f64)> {
    let n = d
        .get(38..40)
        .and_then(|b| b.try_into().ok())
        .map_or(0, |b| usize::from(u16::from_le_bytes(b)));
    let f = |at: usize| {
        d.get(at..at + 8)
            .and_then(|b| b.try_into().ok())
            .map(f64::from_le_bytes)
    };
    (0..n)
        .filter_map(|k| {
            let (lo, hi) = (f(40 + 20 * k)?, f(48 + 20 * k)?);
            (lo.is_finite() && hi.is_finite() && 0.0 < lo && lo < hi).then_some((lo, hi))
        })
        .collect()
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::windows_of;

    fn stream(windows: &[(f64, f64)]) -> Vec<u8> {
        let mut d = vec![0u8; 36];
        d.extend_from_slice(&1u16.to_le_bytes());
        d.extend_from_slice(&u16::try_from(windows.len()).unwrap().to_le_bytes());
        for (lo, hi) in windows {
            d.extend_from_slice(&lo.to_le_bytes());
            d.extend_from_slice(&hi.to_le_bytes());
            d.extend_from_slice(&5f32.to_le_bytes());
        }
        d
    }

    #[test]
    fn the_windows_of_a_swath_method_are_read_in_order() {
        let w = [(300.0, 312.5), (311.5, 325.0)];
        assert_eq!(windows_of(&stream(&w)), w);
    }

    #[test]
    fn a_method_without_windows_or_with_a_cut_stream_gives_none_or_the_whole_ones() {
        assert!(windows_of(&stream(&[])).is_empty());
        assert!(windows_of(&[0u8; 20]).is_empty());
        let mut d = stream(&[(300.0, 312.5), (311.5, 325.0)]);
        d.truncate(40 + 20 + 10);
        assert_eq!(windows_of(&d), [(300.0, 312.5)]);
        assert!(windows_of(&stream(&[(400.0, 300.0), (0.0, 5.0)])).is_empty());
    }
}
