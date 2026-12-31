//! Which cycle and experiment each index row of a sample is. A method runs its periods one after the other (`methodinfo::periods`): the rows of the first
//! period come first, then those of the next one, and the `Rsrc` stream of the sample counts them. Experiments are numbered through the periods, cycles
//! start again in each: the ids are those of ProteoWizard, which reads the same stream (docs/agenti/wiff.md, "Periods").
use super::dad::TofSampleData;
use super::modes::is_tof;
use super::Experiment;
use crate::error::{Error, Result};
use crate::methodinfo::periods;
use crate::ole::Ole;

/// First count of `Rsrc`: one u32 per period, the index rows of the period in this sample, then `0xFFFFFFFF`.
const COUNTS: usize = 40;

/// The index rows of each period of `sample`; empty when the sample does not say.
fn rows_by_period(ole: &Ole, sample: u32) -> Vec<usize> {
    let d = ole
        .read(&format!("{}Sample{sample}/Rsrc", super::SAMPLES))
        .unwrap_or_default();
    let counts = d.get(COUNTS..).unwrap_or_default().chunks_exact(4);
    counts
        .filter_map(|b| Some(u32::from_le_bytes(b.try_into().ok()?)))
        .take_while(|n| *n != u32::MAX)
        .map(|n| n as usize)
        .collect()
}

/// Whether the TOF scans of `sample` share the calibration of the run (a QSTAR), so that no row of calibration has to be told from those of another period.
fn one_calibration(ole: &Ole, sample: u32) -> bool {
    TofSampleData::read(ole, sample).is_some_and(|d| d.scan_calibration.is_empty())
}

#[derive(Debug, Clone, Copy)]
struct Period {
    /// Its first index row and its first experiment.
    row: usize,
    experiment: usize,
    /// Its experiments: the rows of one cycle, at least 1.
    width: usize,
}

#[derive(Debug, Clone)]
pub(super) struct Layout(Vec<Period>);

impl Layout {
    /// One period of `n` experiments.
    pub(super) fn single(n: usize) -> Layout {
        Layout(vec![Period {
            row: 0,
            experiment: 0,
            width: n.max(1),
        }])
    }

    /// The layout of the `rows` index rows of `sample`, acquired with method `method`. `err.file.wiffPeriods` when the rows of a period cannot be told from
    /// those of the next one: the sample does not count them, or it has other streams that no file shows by period (an IDA run, a TOF run with a calibration
    /// for each scan).
    pub(super) fn of(
        ole: &Ole,
        (sample, method): (u32, u32),
        ex: &[Experiment],
        rows: usize,
        ida: bool,
    ) -> Result<Layout> {
        let count = super::period_count(ole, method);
        if count <= 1 {
            return Ok(Layout::single(ex.len()));
        }
        let refused = || Error::new("err.file.wiffPeriods").with("periods", count);
        let tof = ex.iter().any(|e| e.code.is_some_and(is_tof));
        if ida || (tof && !one_calibration(ole, sample)) {
            return Err(refused());
        }
        let base = format!("MethodSubtree/Method{method}/");
        let mut widths = vec![0usize; count];
        for i in 0..ex.len() {
            let (p, _) = periods::place(ole, &base, i);
            *widths.get_mut(p).ok_or_else(refused)? += 1;
        }
        let acquired = rows_by_period(ole, sample);
        // a sample stopped before its last period may not count the periods it never ran
        let known = acquired.len() == count || acquired.iter().sum::<usize>() == rows;
        if widths.contains(&0) || (rows > 0 && !known) {
            return Err(refused());
        }
        let (mut row, mut experiment) = (0usize, 0);
        let periods = widths.iter().enumerate().map(|(p, &width)| {
            let period = Period {
                row,
                experiment,
                width,
            };
            row = row.saturating_add(acquired.get(p).copied().unwrap_or(0));
            experiment += width;
            period
        });
        Ok(Layout(periods.collect()))
    }

    /// Cycle (in its period) and experiment (through the periods) of index row `k`, all from 0.
    pub(super) fn at(&self, k: usize) -> (usize, usize) {
        let after = self.0.partition_point(|p| p.row <= k);
        let Some(p) = after.checked_sub(1).and_then(|i| self.0.get(i)) else {
            return (k, 0);
        };
        let in_period = k - p.row;
        (in_period / p.width, p.experiment + in_period % p.width)
    }

    /// Whether the method has one period: the rows are then `cycle * experiments + experiment`.
    pub(super) fn one(&self) -> bool {
        self.0.len() <= 1
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_rows_of_a_period_follow_those_of_the_one_before() {
        let two = Layout(vec![
            Period {
                row: 0,
                experiment: 0,
                width: 1,
            },
            Period {
                row: 3,
                experiment: 1,
                width: 2,
            },
        ]);
        let got: Vec<_> = (0..8).map(|k| two.at(k)).collect();
        let want = [
            (0, 0),
            (1, 0),
            (2, 0),
            (0, 1),
            (0, 2),
            (1, 1),
            (1, 2),
            (2, 1),
        ];
        assert_eq!(got, want);
        let one = Layout::single(2);
        assert!((0..9).all(|k| one.at(k) == (k / 2, k % 2)));
        assert_eq!(Layout::single(0).at(4), (4, 0));
        assert!(one.one() && !two.one());
    }
}
