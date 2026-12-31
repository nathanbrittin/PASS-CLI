//! Ion mobility of a TDF run: the law of `TimsCalibration` (`ModelType` 2) that turns a scan of the ramp into 1/K0, and the points of a spectrum with the
//! mobility of each one, before the sum over the ramp (docs/agenti/bruker.md).

use super::block::Peaks;
use super::spectra::{joined, sort_by_key};
use super::sqlite_min::Val;
use super::tables::{Data, Frame};
use mzlab_core::mzmlwrite::{self, CvPar};

/// One row of `TimsCalibration`: `C0`..`C9` in order.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct TimsCal {
    pub model: i64,
    pub c: [f64; 10],
}

impl TimsCal {
    /// The `Id` and the law of a row of the table with these `columns`; a missing constant is 0.
    pub fn of_row(columns: &[&str], row: &[Val]) -> (i64, TimsCal) {
        let at = |name: &str| {
            let i = columns.iter().position(|c| *c == name)?;
            row.get(i)
        };
        let mut m = TimsCal {
            model: at("ModelType").and_then(Val::i64).unwrap_or(0),
            ..TimsCal::default()
        };
        for (i, c) in m.c.iter_mut().enumerate() {
            *c = at(&format!("C{i}")).and_then(Val::f64).unwrap_or(0.0);
        }
        (at("Id").and_then(Val::i64).unwrap_or(0), m)
    }

    /// 1/K0 (V·s/cm²) at position `n` of the ramp, 0-based: the voltage falls by `(C3 - C2) / C1` a scan from `C2` at scan `C0 + C4`, and
    /// `K0 = C6 + C7 / |V|`: a negative run has negative voltages. `None` where the constants give no positive number, and past the point where the voltage changes its sign.
    pub fn k0(&self, n: f64) -> Option<f64> {
        let [c0, c1, c2, c3, c4, _, c6, c7, _, _] = self.c;
        let v = (c2 + (c3 - c2) / c1 * (n - c0 - c4)) * c2.signum();
        let k = 1.0 / (c6 + c7 / v);
        (self.model == 2 && v > 0.0 && k.is_finite() && k > 0.0).then_some(k)
    }

    /// 1/K0 of every scan of a ramp of `scans`; `None` when one of them has none.
    pub fn ramp(&self, scans: usize) -> Option<Vec<f32>> {
        (0..scans)
            .map(|n| self.k0(n as f64).map(|k| k as f32))
            .collect()
    }

    /// 1/K0 of a spectrum cut from the scan ranges `scan` of a frame, as the term of its `<scan>`: at `peak`, the place of its precursor on the
    /// ramp, else at the middle of the ranges.
    pub fn of_cut(&self, scan: &[(u32, u32)], peak: Option<f64>) -> Option<CvPar> {
        let a = f64::from(scan.iter().map(|s| s.0).min()?);
        let b = f64::from(scan.iter().map(|s| s.1).max()?);
        let inside = peak.filter(|p| (a..b).contains(p));
        let k = self.k0(inside.unwrap_or((a + b) / 2.0))?;
        Some(
            CvPar::new("MS:1002815", "inverse reduced ion mobility", k)
                .with_unit("MS:1002814", "volt-second per square centimeter"),
        )
    }
}

impl Data {
    /// How many frames have no 1/K0: no row of `TimsCalibration`, or constants that do not cover their ramp.
    pub fn without_mobility(&self) -> usize {
        let last = |f: &Frame| f.scans.saturating_sub(1) as f64;
        let has = |f: &&Frame| {
            let law = self.ramps.get(&f.tims);
            law.is_some_and(|c| c.k0(0.0).is_some() && c.k0(last(f)).is_some())
        };
        self.frames.len() - self.frames.iter().filter(has).count()
    }
}

/// The points of `p` in the scan ranges `scan`, not added: sorted by TOF index, and by scan on equal TOF. `ramp`: 1/K0 of each scan; `mz`: the m/z of a TOF index.
pub fn points(
    p: &Peaks,
    scan: &[(u32, u32)],
    ramp: &[f32],
    mz: impl Fn(u32) -> f64,
) -> mzmlwrite::Frame {
    let mut v: Vec<(u32, u32, u32)> = Vec::new();
    for (a, b) in joined(scan) {
        for s in a..b.min(u32::try_from(ramp.len()).unwrap_or(u32::MAX)) {
            v.extend(p.points(s, s + 1).map(|i| (p.tof[i], p.int[i], s)));
        }
    }
    sort_by_key(&mut v, |x| x.0);
    let mut last = None;
    mzmlwrite::Frame {
        // equal TOF indices follow each other: one m/z for all of them
        mz: v
            .iter()
            .map(|x| match last {
                Some((t, m)) if t == x.0 => m,
                _ => {
                    let m = mz(x.0);
                    last = Some((x.0, m));
                    m
                }
            })
            .collect(),
        intensity: v.iter().map(|x| x.1 as f32).collect::<Vec<f32>>().into(),
        mobility: v
            .iter()
            .map(|x| ramp[x.2 as usize])
            .collect::<Vec<f32>>()
            .into(),
        array: 0,
        curve: None,
    }
}

#[cfg(test)]
#[path = "mobility_tests.rs"]
mod tests;
