//! What a measure says of each peptide. A flag never removes a value.

use super::Peak;

/// What was found of a transition between the two times of the peptide.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum State {
    /// A signal over `min_sn`.
    Detected,
    /// The trace is there, the signal is under `min_sn`.
    Low,
    /// The run has no trace for it, or the trace does not reach the peak.
    NotMeasured,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum IonFlag {
    /// Its share is over the reference: something else adds to it, or to the others less.
    ShareHigh,
    /// Its share is under the reference: signal lost here, or an interference in the standard.
    ShareLow,
    /// With two transitions only, they disagree and nobody can tell which one is wrong.
    ShareUnclear,
    /// Too low, where the other transitions say it had to be well over the noise.
    Missing,
    /// The shape across the peak differs from the leading transition.
    Shape,
    /// The top is away from the top of the peptide.
    Shifted,
}

/// One transition in one run. Areas in counts x s above a straight background, never negative.
#[derive(Debug, Clone, PartialEq)]
pub struct Measured {
    pub state: State,
    /// Its trace in the run.
    pub trace: Option<usize>,
    pub area: f64,
    pub height: f64,
    pub sn: f64,
    /// The noise of its trace.
    pub noise: f64,
    /// The area of one ion, zero when the trace does not show it.
    pub ion_area: f64,
    /// The variance of the area without its own ions: the background and the noise.
    pub(super) floor_var: f64,
    /// The highest point between the two times.
    pub rt: f64,
    pub points: usize,
    /// Correlation with the leading transition.
    pub r: Option<f64>,
    /// Relative difference of its share from the reference: 0.5 is half as much again.
    pub deviation: Option<f64>,
    pub flags: Vec<IonFlag>,
}

impl Measured {
    /// The ions above the background, when the trace shows the size of one.
    pub fn counted(&self) -> Option<f64> {
        (self.ion_area > 0.0).then(|| self.area / self.ion_area)
    }

    /// The relative variance that chance gives to an area of `expected` in this trace.
    pub(super) fn chance(&self, expected: f64) -> f64 {
        (self.ion_area * expected + self.floor_var) / (expected * expected)
    }
}

/// The areas of a channel over those of the labelled standard, summed over the transitions found in both: the quantifiers, or all when none is named.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Ratio {
    pub value: f64,
    pub ions: usize,
    /// The same without the transitions that carry a share, shape or shift flag, when some do and one is left.
    pub clean: Option<f64>,
    /// `value` times the amount of the standard, when the list gives it.
    pub amount: Option<f64>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct ChannelResult {
    /// One place for each ion of the group, empty when the list has no such row.
    pub ions: Vec<Option<Measured>>,
    /// None for the standard itself and for a peptide without one.
    pub ratio: Option<Ratio>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GroupFlag {
    /// The run has no trace of any of its transitions.
    NotInRun,
    /// No transition has a peak in the window.
    NoPeak,
    /// The run records less than the window of the list.
    WindowCut,
    /// The peak is still high where the trace starts or ends.
    PeakCut,
    FewPoints,
    /// Another peak of the window is nearly as good.
    SecondPeak,
    /// The panel has labelled standards and this peptide has none.
    NoStandard,
    /// The standard was not found.
    StandardLow,
    /// More than one trace of the run fits a transition.
    SeveralTraces,
}

#[derive(Debug, Clone, PartialEq)]
pub struct GroupResult {
    pub peak: Option<Peak>,
    pub channels: Vec<ChannelResult>,
    pub flags: Vec<GroupFlag>,
}
