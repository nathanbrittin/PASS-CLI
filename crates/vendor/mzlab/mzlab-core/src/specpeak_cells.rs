//! The cells of `/api/specpeak`: how the lines of the window and of the sides meet at a level. Split from `specpeak.rs` for size.

/// The bin of the nominal-mass spectrum (the one `/api/spectrum` uses).
const BIN: f64 = 0.1;

/// Width of the log cells of a high-resolution centroid level (the cell `/api/spectrum` merges them in), ppm.
const HR_CELL_PPM: f64 = 3.0;

/// How the lines of the window and of the sides meet at a level: the nominal-mass bins of a unit-resolution centroid level, the cells of the
/// profile spacing (`Profile(step)`, same cell) or, at a high-resolution centroid level, the strongest side line within `Hr(ppm)` of a window line.
#[derive(Clone, Copy)]
pub(super) enum Cells {
    Nominal,
    Profile(f64),
    Hr(f64),
}

impl Cells {
    /// The cell of an m/z; ascending with m/z, so the cells of a spectrum in order of m/z come in order.
    pub(super) fn key(self, m: f64) -> i64 {
        match self {
            Cells::Nominal => (m / BIN).floor() as i64,
            Cells::Profile(step) => (m / step).round_ties_even() as i64,
            Cells::Hr(_) => {
                (libm::log(m.max(1e-9)) / libm::log1p(HR_CELL_PPM * 1e-6)).floor() as i64
            }
        }
    }

    /// The `cell` member of the answer: what a line is merged in and what it is matched with, so nothing is merged or matched unsaid.
    pub(super) fn json(self) -> String {
        match self {
            Cells::Nominal => format!("{{\"kind\":\"nominal\",\"bin_da\":{BIN},\"match\":\"same nominal mass\"}}"),
            Cells::Profile(st) => format!("{{\"kind\":\"profile_step\",\"step_da\":{st},\"match\":\"same cell\"}}"),
            Cells::Hr(t) => format!("{{\"kind\":\"hr_log\",\"width_ppm\":{HR_CELL_PPM},\"match\":\"strongest side line within tol_ppm\",\"tol_ppm\":{t}}}"),
        }
    }

    /// The decimals of the m/z of the lines shown.
    pub(super) fn decimals(self) -> usize {
        if matches!(self, Cells::Nominal) {
            3
        } else {
            4
        }
    }
}
