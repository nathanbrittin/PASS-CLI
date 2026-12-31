//! Checks of a decoded spectrum that no instrument can produce: an m/z below zero, more than one point at m/z 0 (an array whose bytes were never
//! written), an m/z array that goes back down, or one m/z value repeated many times in a row. Junk bytes inside a scan (a damaged copy, a layout read wrongly) decode to such arrays; `readers_finite` turns a failed
//! check into `err.file.scanImplausible`, so the scan is left out and counted like any damaged one, instead of passing for data or stopping the read.
//! Readers that know a format stores neighbours out of order (the Astral case) sort them before this check.
//! The guard ignores `mz.repeat` for mzML and its kin (`Finished::open_arrays`).

use crate::mzml::Spectrum;

/// The longest run of one m/z value a real spectrum can hold (a profile grid or centroids never repeat a value; a few equal neighbours are tolerated).
pub const REPEAT_MAX: usize = 4;

/// The first check `s` fails, by its name (`mz.negative`, `mz.zero`, `mz.order`, `mz.repeat`), or `None` when the spectrum is plausible.
pub fn implausible(s: &Spectrum) -> Option<&'static str> {
    if s.mz.iter().any(|&x| x < 0.0) {
        return Some("mz.negative");
    }
    if s.mz.windows(2).any(|w| w == [0.0, 0.0]) {
        return Some("mz.zero");
    }
    if s.mz.windows(2).any(|w| w[1] < w[0]) {
        return Some("mz.order");
    }
    let mut run = 1;
    for w in s.mz.windows(2) {
        run = if w[1] == w[0] { run + 1 } else { 1 };
        if run > REPEAT_MAX {
            return Some("mz.repeat");
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    fn spectrum(mz: &[f64]) -> Spectrum {
        Spectrum {
            mz: mz.to_vec(),
            intensity: vec![1.0; mz.len()],
            ..Spectrum::default()
        }
    }

    #[test]
    fn sound_spectra_pass() {
        assert_eq!(implausible(&spectrum(&[])), None);
        assert_eq!(implausible(&spectrum(&[100.0, 100.5, 101.0])), None);
        assert_eq!(implausible(&spectrum(&[0.0, 100.5, 101.0])), None);
        // a few equal neighbours (a profile edge) are tolerated
        assert_eq!(
            implausible(&spectrum(&[100.0, 100.0, 100.0, 100.0, 101.0])),
            None
        );
    }

    #[test]
    fn junk_is_named() {
        assert_eq!(
            implausible(&spectrum(&[-1.0e-97, 100.0])),
            Some("mz.negative")
        );
        assert_eq!(implausible(&spectrum(&[0.0, 0.0, 200.0])), Some("mz.zero"));
        assert_eq!(
            implausible(&spectrum(&[100.0, 300.0, 200.0])),
            Some("mz.order")
        );
        assert_eq!(
            implausible(&spectrum(&[0.3, 0.3, 0.3, 0.3, 0.3, 120.0])),
            Some("mz.repeat")
        );
    }
}
