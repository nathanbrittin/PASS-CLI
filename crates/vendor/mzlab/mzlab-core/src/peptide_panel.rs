//! Targeted peptide panels (docs/agenti/peptide-panel.md): a list of transitions written with ProForma peptides, measured in one SRM or PRM run.
//! Every transition of a peptide, light and labelled, is integrated between the same two times. The areas give the ratio to the labelled standard,
//! and the share of each transition tells an interference from a real difference. Nothing is dropped: what looks wrong carries a flag.

mod chance;
mod curve;
mod list;
mod measure;
mod pick;
mod result;
pub mod route;
mod shares;
mod traces;

pub use curve::{Curve, Range, Reading};
pub use list::{Channel, Group, Panel, Transition};
pub use measure::{compare, measure};
pub use pick::Peak;
pub use result::{ChannelResult, GroupFlag, GroupResult, IonFlag, Measured, Ratio, State};
pub use shares::Shares;
pub use traces::{assign, place, Assigned};

/// The thresholds of a measure, all of them written in the result of a command.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Params {
    /// How far Q1 and Q3 of a trace may be from the panel, in m/z.
    pub mz_tol: f64,
    /// Smallest height of a peak over the noise of its trace.
    pub min_sn: f64,
    /// Smallest correlation of a transition with the tallest one across the peak. Asked only from twice `min_sn` up: below, noise alone lowers it.
    pub min_r: f64,
    /// Largest relative difference of a transition from the share the reference gives it.
    pub share_tol: f64,
    /// Fewest points across the peak.
    pub min_points: usize,
}

impl Default for Params {
    fn default() -> Self {
        Params {
            mz_tol: 0.05,
            min_sn: 5.0,
            min_r: 0.9,
            share_tol: 0.3,
            min_points: 7,
        }
    }
}

/// The middle value, the mean of the two middle ones for an even count.
fn median(mut v: Vec<f64>) -> Option<f64> {
    crate::sortc::slice_by(&mut v, f64::total_cmp);
    let n = v.len();
    let high = *v.get(n / 2)?;
    let low = if n.is_multiple_of(2) {
        *v.get(n / 2 - 1)?
    } else {
        high
    };
    Some((low + high) / 2.0)
}

#[cfg(test)]
mod tests;
