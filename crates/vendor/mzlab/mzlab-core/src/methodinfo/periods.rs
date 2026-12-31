//! The periods of a SCIEX method: `DeviceMethod0/Period0`, `Period1`, ... side by side, each with its own `Experiment0..`, run one after the other.
//! The experiments are numbered through all the periods, as ProteoWizard does: with one experiment per period, the second period holds experiment 1
//! (from 0). Which scans belong to each period is in the sample, not here (`wiff::periods`; docs/agenti/wiff.md, "Periods").
use crate::ole::Ole;

#[inline(never)]
fn has_header(ole: &Ole, base: &str, period: usize, experiment: usize) -> bool {
    ole.has(&format!(
        "{base}DeviceMethod0/Period{period}/Experiment{experiment}/ExperimentHeader"
    ))
}

/// Period and number in it of the experiment `i` of the method, both from 0. An experiment that the method does not have is one of the last period.
pub(crate) fn place(ole: &Ole, base: &str, i: usize) -> (usize, usize) {
    let (mut period, mut left) = (0, i);
    loop {
        if has_header(ole, base, period, left) || !has_header(ole, base, period + 1, 0) {
            return (period, left);
        }
        left -= (0..left)
            .take_while(|&e| has_header(ole, base, period, e))
            .count();
        period += 1;
    }
}

/// The folder of the experiment `i` of the method, with the `/` at its end.
#[inline(never)]
pub(crate) fn folder(ole: &Ole, base: &str, i: usize) -> String {
    let (period, experiment) = place(ole, base, i);
    format!("{base}DeviceMethod0/Period{period}/Experiment{experiment}/")
}
