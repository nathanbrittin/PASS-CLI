//! Sample index to m/z: the time-of-flight calibrations (kinds 3 and 10) with their temperature drift, the FT-ICR one, and the recalibration of `Calibrator.ami`.

use super::records::{Acquisition, Segment};
use super::{f64_at, find, u16_at, u32_at};
use crate::bruker::calib::MzCal;

/// The most terms of a residual polynomial.
const MAX_POLY: usize = 32;
/// The size of a kind 3 record of the first programs: it ends after the constants, a count and one temperature, with no polynomial.
const SHORT: usize = 56;

#[derive(Debug, Clone, PartialEq)]
pub enum Calibration {
    Tof(Tof),
    /// The law of a state of `calibration.sqlite`.
    State(MzCal),
    /// `f + c2 = c3 / (m/z) + c1 / (m/z)²`, `f = high · (1 − index / n)`; `c1` is 0 in mode 4.
    Ft {
        c1: f64,
        c2: f64,
        c3: f64,
        n: f64,
        high: f64,
    },
}

/// `t = delay + step · index` (ns); √(m/z) from `t0`, `k` and `q`.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Tof {
    kind: u16,
    delay: f64,
    step: f64,
    t0: f64,
    k: f64,
    q: f64,
    /// Kind 3: what is subtracted, as a polynomial of m/z inside `range`.
    poly: Vec<f64>,
    range: (f64, f64),
    /// Kind 10: what is subtracted.
    shift: f64,
    /// The two detector temperatures the constants belong to.
    temperatures: Option<(f64, f64)>,
}

/// The calibration of a spectrum record or of `Calibrator.ami`; `None` when the kind is not known or the constants give no m/z.
pub fn parse(p: &[u8]) -> Option<Calibration> {
    let d = |at: usize| f64_at(p, at).filter(|v| v.is_finite());
    let kind = u16_at(p, 0)?;
    if !matches!(kind, 3 | 10) {
        let n = f64::from(u32_at(p, 36)?);
        return Calibration::ft(u32_at(p, 4)?, [d(8)?, d(16)?, d(24)?], n, d(52)?);
    }
    let mut c = Tof {
        kind,
        delay: d(4)?,
        step: d(12)?,
        t0: d(20)?,
        k: d(28)?,
        q: d(36)?,
        ..Tof::default()
    };
    if kind == 3 && p.len() == SHORT {
        // the constants are those of the spectrum, already at its temperature
    } else if kind == 3 {
        c.range = (d(72)?, d(80)?);
        let n = usize::from(u16_at(p, 90)?);
        if n > MAX_POLY {
            return None;
        }
        c.poly = (0..n).map(|k| d(96 + 8 * k)).collect::<Option<_>>()?;
        let tail = 96 + 8 * n;
        if p.get(tail + 24..tail + 26) == Some(&[0xA0, 0xCF]) {
            c.temperatures = d(tail + 44).zip(d(tail + 52));
        }
    } else {
        // a sixth constant that is not 0 has a role no file showed
        if d(44)? != 0.0 {
            return None;
        }
        c.shift = d(52)?;
        if let Some(i) = find(p, 76, &0xBFACu32.to_le_bytes()) {
            c.temperatures = d(i - 16).zip(d(i - 8));
        }
    }
    (c.k > 0.0 && c.step > 0.0).then_some(Calibration::Tof(c))
}

impl Calibration {
    /// The FT-ICR law of `mode` (4 or 5) with its three constants as the maker writes them, for a spectrum of `n` points up to the frequency `high`.
    pub fn ft(mode: u32, [c1, c2, c3]: [f64; 3], n: f64, high: f64) -> Option<Calibration> {
        // mode 5 (a scimaX) has a second-order term, and its shift is written with the other sign
        let (c1, c2) = match mode {
            4 => (0.0, c2),
            5 => (c1, -c2),
            _ => return None,
        };
        let real = c3 * c3 + 4.0 * c1 * (high + c2) > 0.0;
        (n > 0.0 && real).then_some(Calibration::Ft {
            c1,
            c2,
            c3,
            n,
            high,
        })
    }

    pub fn mz(&self, index: f64) -> f64 {
        match self {
            Calibration::Tof(c) => c.mz(index),
            Calibration::State(c) => c.mz(index, 1.0),
            Calibration::Ft {
                c1,
                c2,
                c3,
                n,
                high,
            } => {
                let f = high - index * high / n + c2;
                if *c1 == 0.0 {
                    c3 / f
                } else {
                    (c3 + (c3 * c3 + 4.0 * c1 * f).sqrt()) / (2.0 * f)
                }
            }
        }
    }

    pub fn is_ft(&self) -> bool {
        matches!(self, Calibration::Ft { .. })
    }
}

impl Tof {
    fn mz(&self, index: f64) -> f64 {
        let t = self.delay + self.step * index;
        let k1 = 1e6 / self.k.sqrt();
        let x = if self.q == 0.0 {
            (t - self.t0) / k1
        } else {
            (-k1 + (k1 * k1 - 4.0 * self.q * (self.t0 - t)).sqrt()) / (2.0 * self.q)
        };
        let m = x * x;
        if self.kind == 10 {
            return m - self.shift;
        }
        residual(m, &self.poly, self.range)
    }
}

/// `m` without what the polynomial `poly` (the constant first) says between the calibrants of `range`; also the model 2 of a timsTOF run (`bruker/calib.rs`).
pub(crate) fn residual(m: f64, poly: &[f64], range: (f64, f64)) -> f64 {
    if poly.is_empty() {
        return m;
    }
    let inside = m.clamp(range.0.min(range.1), range.0.max(range.1));
    let c = poly.iter().rev().fold(0.0, |c, p| c * inside + p);
    // outside its range the correction fades
    let far = m - inside;
    if far == 0.0 {
        return m - c;
    }
    m - c * libm::exp(-far * far)
}

/// A reference calibration of the acquisition header: the constants at the reference temperatures and how they drift (ppm per degree).
struct Reference {
    t0: f64,
    k: f64,
    q: f64,
    at: (f64, f64),
    drift: (f64, f64),
}

fn reference(p: &[u8]) -> Option<Reference> {
    if !matches!(u16_at(p, 0)?, 2 | 12) {
        return None;
    }
    let i = find(p, 44, &[2, 0, 2, 0])?;
    let d = |at: usize| f64_at(p, at).filter(|v| v.is_finite());
    Some(Reference {
        t0: d(20)?,
        k: d(28)?,
        q: d(36)?,
        at: (d(i + 4)?, d(i + 12)?),
        drift: (d(i + 20)?, d(i + 28)?),
    })
}

/// How the calibration of each spectrum becomes the one that gives its m/z.
pub struct Masses {
    references: Vec<Reference>,
    /// The drift compensation is on in the acquisition; `None`: the file does not say it in one way.
    pub compensated: Option<bool>,
    one_sensor: bool,
    /// The calibration of `Calibrator.ami` and the first spectrum's, which it replaces.
    recalibration: Option<(Tof, Tof)>,
    /// `Calibrator.ami` repeats the reference calibration of the first spectrum: nothing was recalibrated.
    unchanged: bool,
    /// The calibration of each spectrum in `Calibrator.ami`, by number from 1; empty when it does not hold one for each.
    pub each: Vec<Tof>,
    /// The law of each spectrum in the last state of `calibration.sqlite`, which comes before any other; empty without one.
    pub states: Vec<MzCal>,
    /// The same of an FT-ICR: the mode and the three constants.
    pub ft_states: Vec<(u32, [f64; 3])>,
    /// The date and the program of that state.
    pub about: Vec<(String, String)>,
}

impl Masses {
    /// `first`: the calibration of the first spectrum; `ami`: the bytes of `Calibrator.ami`; `n`: the number of spectra.
    pub fn new(
        a: &Acquisition,
        segments: &[Segment],
        first: Option<&Calibration>,
        ami: &[u8],
        n: usize,
    ) -> Masses {
        // a switch counts when every list that has it says the same
        let switch = |name: &str| {
            let id = a.id(name);
            let mut said = segments
                .iter()
                .flat_map(|s| &s.lists)
                .filter_map(|l| a.number(&l.1, id));
            let v = said.next()?;
            (said.all(|x| x == v) && (v == 0.0 || v == 1.0)).then_some(v == 1.0)
        };
        let first = match first {
            Some(Calibration::Tof(f)) => Some(f),
            _ => None,
        };
        let stored = first.map(|f| stored(ami, f)).unwrap_or_default();
        Masses {
            each: one_each(&stored, n),
            states: Vec::new(),
            ft_states: Vec::new(),
            about: Vec::new(),
            references: a.references.iter().filter_map(|p| reference(p)).collect(),
            compensated: switch("TOF_SwitchTempCompensation"),
            one_sensor: switch("TOF_UseOnlyOneTemperature").unwrap_or(false),
            unchanged: first.is_some_and(|f| repeats_reference(ami, &a.references, f)),
            recalibration: stored.into_iter().next().map(|x| x.1).zip(first.cloned()),
        }
    }

    pub fn recalibrated(&self) -> bool {
        self.recalibration.is_some()
    }

    pub fn unchanged(&self) -> bool {
        self.unchanged
    }

    /// What `k` is multiplied and `q` divided by at the temperatures `t`.
    fn factor(&self, r: &Reference, t: (f64, f64)) -> f64 {
        if self.compensated != Some(true) {
            return 1.0;
        }
        let second = if self.one_sensor {
            0.0
        } else {
            r.drift.1 * (t.1 - r.at.1)
        };
        1.0 - 1e-6 * (r.drift.0 * (t.0 - r.at.0) + second)
    }

    /// The calibration that gives the m/z of spectrum `id`, whose record holds `own`.
    pub fn of(&self, own: Calibration, id: u32) -> Calibration {
        let nth = (id as usize).checked_sub(1);
        if let Calibration::Ft { n, high, .. } = own {
            let state = nth.and_then(|i| self.ft_states.get(i));
            let law = state.and_then(|&(mode, c)| Calibration::ft(mode, c, n, high));
            return law.unwrap_or(own);
        }
        let Calibration::Tof(mut c) = own else {
            return own;
        };
        if let Some(s) = nth.and_then(|i| self.states.get(i)) {
            return Calibration::State(s.clone());
        }
        if let Some(e) = nth.and_then(|i| self.each.get(i)) {
            return Calibration::Tof(e.clone());
        }
        let said = self.compensated.is_some();
        let r = self.references.iter().find(|r| said && r.t0 == c.t0);
        let near = |a: f64, b: f64| (a - b).abs() <= 1e-9 * b.abs();
        if let Some((cal, first)) = &self.recalibration
            && c.kind == cal.kind
            && near(c.delay, cal.delay)
            && near(c.step, cal.step)
        {
            // to the temperatures of this spectrum; without them its own constant holds the drift
            let f = match (r, c.temperatures, cal.temperatures) {
                (Some(r), Some(t), Some(at)) => Some(self.factor(r, t) / self.factor(r, at)),
                _ if self.compensated == Some(false) => Some(1.0),
                _ => (cal.k == first.k).then(|| c.k / first.k),
            };
            if let Some(f) = f {
                let mut n = cal.clone();
                n.k *= f;
                n.q /= f;
                return Calibration::Tof(n);
            }
        }
        // the constants of the record are at times stale: they are computed again from the reference
        if let Some((r, t)) = r.zip(c.temperatures) {
            let f = self.factor(r, t);
            c.k = r.k * f;
            c.q = r.q / f;
        }
        Calibration::Tof(c)
    }
}

/// Whether the bytes of `Calibrator.ami` are all there: its header (12 bytes) ends with the length of what follows.
pub fn whole(ami: &[u8]) -> bool {
    u32_at(ami, 8).is_some_and(|n| n as usize == ami.len() - 12)
}

/// The calibrations of `Calibrator.ami` for spectra calibrated like `first`, with where they start: the same kind, delay and step.
fn stored(ami: &[u8], first: &Tof) -> Vec<(usize, Tof)> {
    let mut out = Vec::new();
    let mut from = 0;
    while let Some(i) = find(ami, from, &first.kind.to_le_bytes()) {
        from = i + 1;
        if let Some(Calibration::Tof(c)) = parse(&ami[i..ami.len().min(i + 400)])
            && c.delay == first.delay
            && c.step == first.step
            && c.k < 1e9
        {
            out.push((i, c));
        }
    }
    out
}

/// Whether `ami` holds, byte for byte, the reference calibration that `first` comes from. The maker's program writes it there for a run it opened but did not recalibrate.
fn repeats_reference(ami: &[u8], references: &[Vec<u8>], first: &Tof) -> bool {
    references.iter().any(|p| {
        // delay, step, t0, k, q
        reference(p).is_some_and(|r| r.t0 == first.t0)
            && f64_at(p, 4) == Some(first.delay)
            && f64_at(p, 12) == Some(first.step)
            && p.get(4..44).is_some_and(|c| find(ami, 0, c).is_some())
    })
}

/// The run of `n` calibrations at one distance from each other: a lock mass gives each spectrum its own. Two could be a repeat of the one of the run.
fn one_each(all: &[(usize, Tof)], n: usize) -> Vec<Tof> {
    let mut from = 0;
    for i in 1..=all.len() {
        let same = i < all.len()
            && (i - from < 2 || all[i].0 - all[i - 1].0 == all[i - 1].0 - all[i - 2].0);
        if same {
            continue;
        }
        if i - from == n && n > 2 {
            return all[from..i].iter().map(|x| x.1.clone()).collect();
        }
        // the last one can also be the first of the next run
        from = i - 1;
    }
    Vec::new()
}

#[cfg(test)]
#[path = "calib_tests.rs"]
mod tests;
