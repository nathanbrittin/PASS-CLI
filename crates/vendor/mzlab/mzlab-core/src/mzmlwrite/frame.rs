//! The points of a spectrum before they were added over the ion mobility (`SpectrumExtra::frame`): what the mzML holds in place of the added points.

use super::SpectrumExtra;
use crate::mzml::Spectrum;

/// The arrays of ion mobility of the vocabulary: accession, name. The first is what a frame holds when its reader does not say (`Frame::array`).
pub const ARRAYS: [(&str, &str); 11] = [
    ("MS:1003008", "raw inverse reduced ion mobility array"),
    ("MS:1003006", "mean inverse reduced ion mobility array"),
    (
        "MS:1003155",
        "deconvoluted inverse reduced ion mobility array",
    ),
    ("MS:1003153", "raw ion mobility drift time array"),
    ("MS:1002477", "mean ion mobility drift time array"),
    ("MS:1003156", "deconvoluted ion mobility drift time array"),
    ("MS:1003007", "raw ion mobility array"),
    ("MS:1002816", "mean ion mobility array"),
    ("MS:1003154", "deconvoluted ion mobility array"),
    ("MS:1002893", "ion mobility array"),
    ("MS:1003007", "raw ion mobility array"),
];

/// The generic array with its values in ms, as msconvert writes the drift times of a drift tube.
pub const DRIFT: u8 = 10;

/// The values of the points of a frame, at the width the file has them.
#[derive(Debug, Clone, PartialEq)]
pub enum Column {
    F32(Vec<f32>),
    F64(Vec<f64>),
}

impl Default for Column {
    fn default() -> Column {
        Column::F32(Vec::new())
    }
}

impl From<Vec<f32>> for Column {
    fn from(v: Vec<f32>) -> Column {
        Column::F32(v)
    }
}

impl Column {
    /// 32-bit when no value changes for it.
    pub fn of(v: Vec<f64>) -> Column {
        if v.iter().all(|x| f64::from(*x as f32) == *x) {
            Column::F32(v.iter().map(|x| *x as f32).collect())
        } else {
            Column::F64(v)
        }
    }

    pub fn len(&self) -> usize {
        match self {
            Column::F32(v) => v.len(),
            Column::F64(v) => v.len(),
        }
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    pub fn wide(self) -> Vec<f64> {
        match self {
            Column::F32(v) => v.into_iter().map(f64::from).collect(),
            Column::F64(v) => v,
        }
    }

    // a call: inlined, each loop over the points is compiled once per width
    #[inline(never)]
    fn get(&self, i: usize) -> f64 {
        match self {
            Column::F32(v) => f64::from(v[i]),
            Column::F64(v) => v[i],
        }
    }
}

fn array_of(k: u8) -> (&'static str, &'static str) {
    ARRAYS[usize::from(k) % ARRAYS.len()]
}

/// The unit of the mobilities of array `k`: `k0`, `ms` or empty (`mzml::mobility_of`).
pub(crate) fn unit_of(k: u8) -> &'static str {
    if k == DRIFT {
        return "ms";
    }
    crate::mzml::mobility_of(array_of(k).0).unwrap_or("")
}

/// One point per m/z and mobility, sorted by m/z (equal m/z in the order of the mobility ramp). The three arrays have one length.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Frame {
    pub mz: Vec<f64>,
    pub intensity: Column,
    /// The mobility of each point: 1/K0 in V·s/cm², a drift time in ms, or what `array` says.
    pub mobility: Column,
    /// Which array of `ARRAYS` the mobility is.
    pub array: u8,
    /// The CCS calibration of the run when `mobility` is a drift time: for the routes of the mobility, neither the mzML nor `encode_extra` has it.
    pub curve: Option<crate::ccs::Curve>,
}

/// The frame of `extra` when it is the one of `sp`: what the writer puts in place of its points.
pub(super) fn of<'a>(sp: &Spectrum, extra: &'a SpectrumExtra) -> Option<&'a Frame> {
    extra.frame.as_ref().filter(|f| f.belongs(sp))
}

impl Frame {
    /// Accession and name of the mobility array.
    pub fn term(&self) -> (&'static str, &'static str) {
        array_of(self.array)
    }

    /// `k0`, `ms` or empty (`mzml::mobility_of`).
    pub fn unit(&self) -> &'static str {
        unit_of(self.array)
    }

    /// Whether these are the points of `sp`: added by equal m/z they give its m/z and intensities. A step that changed the points of the spectrum
    /// (a filter, a centroid pass) leaves a frame that no longer belongs to it, and the spectrum is written as it is.
    pub(super) fn belongs(&self, sp: &Spectrum) -> bool {
        let n = self.mz.len();
        if self.intensity.len() != n || self.mobility.len() != n {
            return false;
        }
        let mut k = 0;
        for (i, mz) in sp.mz.iter().enumerate() {
            let from = k;
            while self.mz.get(k) == Some(mz) {
                k += 1;
            }
            // from the last point back, as the parser adds them: another order can change the last bit
            let sum = (from..k)
                .rev()
                .fold(0.0, |sum, j| self.intensity.get(j) + sum);
            let same = match &sp.wide {
                Some(w) => w.get(i) == Some(&sum),
                None => sp.intensity.get(i) == Some(&(sum as f32)),
            };
            if k == from || !same {
                return false;
            }
        }
        k == n
    }
}

#[cfg(test)]
#[path = "frame_tests.rs"]
mod tests;
