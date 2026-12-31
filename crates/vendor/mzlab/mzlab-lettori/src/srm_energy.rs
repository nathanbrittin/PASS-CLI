//! SRM events may hold no collision energy (some TSQ files write 0): the method table has it, and the SRM chromatograms are already named with it, so
//! the spectra take the same value.
use super::{as_written, milli, ranges_of_the_filter, srm_filter};
use mzlab_core::mzml::{Chromatogram, Spectrum};
use mzlab_core::mzmlwrite::SpectrumExtra;

/// Writes the energy into the one precursor of an SRM scan that has none.
pub(super) fn fill(e: &mut SpectrumExtra, s: &Spectrum, traces: &[Chromatogram]) {
    if let [p] = e.precursors.as_mut_slice()
        && p.energy.is_none()
        && s.level == 2
        && srm_filter(&s.filter)
        && let Some(q1) = s.precursor
    {
        let ce = energy_of_the_table(traces, q1, &s.filter);
        p.energy = ce.map(|v| ("MS:1000045".into(), v));
    }
}

/// The collision energy of an SRM scan whose event holds none: the one that all the traces of its Q1 and product ranges say (the table of the method).
pub(super) fn energy_of_the_table(traces: &[Chromatogram], q1: f64, filter: &str) -> Option<f64> {
    let measured = |t: &&Chromatogram| {
        let q3 = t.q3.unwrap_or(f64::NAN);
        t.q1.is_some_and(|v| milli(v) == milli(as_written(q1)))
            && ranges_of_the_filter(filter).any(|(lo, hi)| (lo - 1e-3..=hi + 1e-3).contains(&q3))
    };
    let ce = |t: &Chromatogram| {
        let after = t.id.split_once(" ce=")?.1;
        after.split(' ').next()?.parse::<f64>().ok()
    };
    let mut found = traces.iter().filter(measured).map(ce);
    let first = found.next()??;
    found.all(|v| v == Some(first)).then_some(first)
}
