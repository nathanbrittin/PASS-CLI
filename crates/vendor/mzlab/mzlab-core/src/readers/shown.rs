//! What the page shows of the account of a read (`Losses`): one number and one cause, and the damaged chromatograms, which take no spectrum away.

use super::{
    Losses, AGILENT_MASS_CAL, BRUKER_RECALIBRATION, DETECTOR_LOST, SPECTRUM_DAMAGED, TRUNCATED,
    WIFF_NO_MASSES,
};

/// Cause of a run whose spectra are read and whose method, or list of the scans, is cut short: level, polarity, times or totals may be missing.
pub const SETTINGS_CUT: &str = "warn.file.settingsCut";

/// Cause of a Thermo `.raw` whose scan trailer is lost (a cut or damaged copy): all the scans are listed, without what the trailer says of them (selected
/// ion, charge, injection time and other parameters).
pub const TRAILER_LOST: &str = "warn.raw.trailerLost";

/// What `Losses::shown_cause` says when only chromatograms were damaged: a text of the page, never a `cause` (that is `SPECTRUM_DAMAGED`).
pub const TRACES_ONLY: &str = "warn.file.damagedTrace";

/// What `Losses::shown_cause` says of a file that ends early with every spectrum listed (`Losses::with_cut_end`): no spectrum is missing, so the count is 0
/// and `TRUNCATED` alone would say nothing. A text of the page, never a `cause`.
pub const CUT_END: &str = "warn.file.cutEnd";

/// Cause of a binary file that was copied in text mode and is read whole, as its original (`Losses::with_text_copy`): a notice, nothing is missing.
pub const TEXT_COPY: &str = "warn.file.textCopy";

/// Cause of an `analysis.yep` whose start is overwritten: the blocks found after it are read, what the lost ones said of the run is missing.
pub const START_DAMAGED: &str = "warn.bruker.startDamaged";

impl Losses {
    /// What the line of a read says when every m/z is of another calibration than the one of the run.
    pub(super) fn other_mz(&self) -> Option<&'static str> {
        match self.cause {
            BRUKER_RECALIBRATION => Some(", m/z of the acquisition calibration"),
            AGILENT_MASS_CAL => Some(", m/z of a calibration that lost a part"),
            TRAILER_LOST => Some(", the scan trailer is lost"),
            SETTINGS_CUT => {
                Some(", a file with the settings or the list of the scans is cut short")
            }
            START_DAMAGED => Some(", the start of the data file is damaged"),
            _ => None,
        }
    }
    /// The same read of a data file whose start is damaged: partial even when every spectrum found is read.
    pub fn with_start_damaged(self, damaged: bool) -> Losses {
        if damaged {
            self.with_other_mz(START_DAMAGED)
        } else {
            self
        }
    }
    /// The same read with a file of the settings or of the list of the scans cut short: every spectrum is there, what that file says of it may not be.
    pub fn with_settings_cut(self, cut: bool) -> Losses {
        if cut {
            self.with_other_mz(SETTINGS_CUT)
        } else {
            self
        }
    }
    /// The same read of a file `copied` in text mode: it stays complete, and `TEXT_COPY` is its cause when it has no other.
    pub fn with_text_copy(self, copied: bool) -> Losses {
        Losses {
            cause: if copied && self.cause.is_empty() {
                TEXT_COPY
            } else {
                self.cause
            },
            ..self
        }
    }
    /// The same read with `n` more damaged chromatograms, left out or cut: the spectra stay as counted, and the cause is `SPECTRUM_DAMAGED` when nothing
    /// else is missing.
    pub fn with_traces(self, n: usize) -> Losses {
        Losses {
            traces: self.traces + n,
            cause: if n > 0 && self.cause.is_empty() {
                SPECTRUM_DAMAGED
            } else {
                self.cause
            },
            ..self
        }
    }
    /// Only chromatograms were damaged: every spectrum is read.
    fn only_traces(&self) -> bool {
        self.cause == SPECTRUM_DAMAGED && self.lost() == 0 && self.traces > 0
    }
    /// The cause as the page shows it beside `shown`: `cause`, `TRACES_ONLY` when the count is of chromatograms, or `CUT_END`.
    pub fn shown_cause(&self) -> &'static str {
        if self.only_traces() {
            TRACES_ONLY
        } else if self.cause == TRUNCATED && self.lost() == 0 {
            CUT_END
        } else if self.is_reduced() && self.cause.is_empty() {
            super::PROFILE_REDUCED
        } else {
            self.cause
        }
    }
    /// Of the `listed` spectra, those that are not whole. They are among the ones `lost` counts, so the page takes them off the list before it adds the two
    /// up into the declared total. Zero for a count in another unit (MRM cycles).
    pub fn short(&self, listed: usize) -> usize {
        match self.unit.is_empty() && self.lost() > 0 {
            true => listed.saturating_sub(self.read),
            false => 0,
        }
    }
    /// The number the page shows with the cause: the items missing, or the detectors, the damaged chromatograms or the MRM traces with no masses when
    /// only they are.
    pub fn shown(&self) -> usize {
        if self.cause == DETECTOR_LOST {
            self.detectors
        } else if self.cause == WIFF_NO_MASSES {
            self.headers
        } else if self.only_traces() {
            self.traces
        } else {
            self.lost()
        }
    }
}
