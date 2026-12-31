//! The opt-in ion scale of `quant targets` (`docs/agenti/quant-targets.md`): the cps-to-ions factor of a file and polarity (`ionscale::factor`: the
//! method values the caller gives, else 1 / the ion quantum of the file) and, at that factor, the area, height and Poisson S/N of a peak found in cps.
//! A module of its own so that only the callers of the opt-in link it.

use crate::error::Result;
use crate::idxread::ReadAt;
use crate::ionfill::Exposure;
use crate::ionscale::{self, Facts, ScanKind};
use crate::ionstat::{measure, FloorAsk, FloorParams, OneIon};
use crate::json::round;
use crate::rawxic::PROBE;
use crate::routes::Routes;

/// The factor of one file and polarity with the scan type used and whether the caller named it.
#[derive(Clone, Debug, PartialEq)]
pub struct FileScale {
    pub factor: Option<ionscale::Factor>,
    pub kind: ScanKind,
    pub named: bool,
    /// Trap scans filled for different times: what each of them has of the factor.
    pub exposure: Option<Exposure>,
}

impl FileScale {
    /// The `ion_scale` and `ion_scale_choice` members (no braces), as `raw xic` and `trace xic` write them.
    pub fn members(&self) -> String {
        let mut o = String::from("\"ion_scale\":");
        match &self.factor {
            Some(f) => o += &f.json(),
            None => o += "null",
        }
        o += ",\"ion_scale_choice\":";
        let from = if self.named {
            "scan_type given"
        } else {
            "the scans of the level"
        };
        let absent = "the ions columns are empty";
        o += &ionscale::choice_json(self.factor.as_ref(), self.kind, from, absent);
        o
    }
}

impl<R: ReadAt> Routes<R> {
    /// The factor of the scans of `level` and the polarity of this sample (`self.pol`): the scan type named, else read from the scans; the time of a
    /// point from `ions` (the method values of the call), else the data estimate from the accepted ion quantum of the level.
    pub fn file_ion_scale(
        &mut self,
        ions: &(Option<ScanKind>, Facts),
        level: u8,
    ) -> Result<FileScale> {
        let probe = self.probe(level, PROBE)?;
        let q = crate::rawinfo::quantum_of(Some(&probe))
            .filter(|q| q.accepted)
            .map(|q| q.q);
        let (factor, kind, named) = self.ion_scale_of(ions, level, q)?;
        Ok(FileScale {
            exposure: self.exposure(level, factor.as_ref())?,
            factor,
            kind,
            named,
        })
    }
}

/// The median spacing (s) of the points inside `[a, b]` (min), else of the whole trace: the cycle one point stands for.
pub fn cycle_s(t: &[f64], a: f64, b: f64) -> Option<f64> {
    let gaps = |lo: f64, hi: f64| -> Vec<f64> {
        t.windows(2)
            .filter(|w| w[0] >= lo && w[1] <= hi && w[1] > w[0])
            .map(|w| (w[1] - w[0]) * 60.0)
            .collect()
    };
    let mut g = gaps(a, b);
    if g.is_empty() {
        g = gaps(f64::NEG_INFINITY, f64::INFINITY);
    }
    crate::sortc::by(&mut g, |x, y| x.total_cmp(y));
    g.get(g.len() / 2).copied()
}

/// A peak of a trace in ions.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PeakIons {
    /// Ions in the peak: the points summed, each times the seconds it accumulates ions (the area is that sum x the cycle).
    pub area: Option<f64>,
    pub height: f64,
    /// The Poisson S/N of the peak on the floor of one ion at this factor (`ionstat::measure`).
    pub sn: Option<f64>,
}

/// The peak of `rt` (min) and `y` (cps) between `a` and `b` (min), its area (counts x s) and height (cps) in ions: `seconds` a point accumulates ions,
/// over the peak and in the scan of its apex (one number unless the fill time changes, `Exposure::of_peak`).
pub fn peak_ions(
    rt: &[f64],
    y: &[f64],
    (a, b): (f64, f64),
    area: f64,
    height: f64,
    (over, apex): (f64, f64),
) -> PeakIons {
    let ask = FloorAsk {
        from: None,
        to: None,
        peak: Some((a, b)),
    };
    let p = FloorParams {
        one_ion: OneIon::Cps(1.0 / apex),
        ..FloorParams::default()
    };
    let sn = measure(rt, y, ask, p)
        .ok()
        .and_then(|m| m.peak)
        .and_then(|p| p.sn)
        .filter(|v| v.is_finite());
    PeakIons {
        area: cycle_s(rt, a, b).map(|dt| round(area / dt * over, 3)),
        height: round(height * apex, 3),
        sn: sn.map(|v| round(v, 2)),
    }
}

#[cfg(test)]
#[path = "quant_ions_tests.rs"]
mod tests;
