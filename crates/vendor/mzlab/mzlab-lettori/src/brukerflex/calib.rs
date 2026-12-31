//! Flight time to m/z of one spectrum. The time of sample `i` is `DELAY + i * DW` ns.
//! - TOF: `ML1`..`ML3` of the parameter file, `ML3 x^2 + sqrt(1e12 / ML1) x + ML2 = t` with `x = sqrt(m/z)`.
//! - TOF with a cubic term (calibrator 12): `d y^3 + a y^2 + b y + t0 = t` with `y = sqrt(m/z + shift)`. `ML1`..`ML3` repeat `b`, `t0` and `a` alone.
//! - High precision (`HPClUse`): a polynomial of m/z taken from the result inside its range; outside, it fades as `exp(-d^2)` with `d` the distance in m/z from the range.
//! - LIFT (MS/MS, `ML1` = 0): `t - t0 = P(x)` with the polynomial of the run's own precursor in `NTBCal`; outside its range, the tangent at the edge.

use super::broken;
use super::params::Params;
use mzlab_core::error::Result;

/// The polynomial of the high-precision calibration and its range in m/z.
struct Fine {
    poly: Vec<f64>,
    range: (f64, f64),
}

struct Lift {
    t0: f64,
    poly: Vec<f64>,
    /// In sqrt(m/z).
    range: (f64, f64),
}

/// Calibrator 12: the constants of `Rule::Tof` with a cubic term, and what is added to m/z.
struct Cubic {
    /// The time in ns as a polynomial of `sqrt(m/z + shift)`.
    poly: [f64; 4],
    shift: f64,
}

enum Rule {
    Cubic(Cubic),
    /// `a x^2 + b x + t0 = t`.
    Tof {
        a: f64,
        b: f64,
        t0: f64,
        fine: Option<Fine>,
    },
    Lift(Lift),
}

pub struct Calibration {
    delay: f64,
    step: f64,
    rule: Rule,
    /// The kind of calibrator the file names, when it is not one of those above: the m/z then come from `ML1`..`ML3` alone.
    pub unknown_kind: Option<String>,
}

fn value(poly: &[f64], x: f64) -> f64 {
    poly.iter().rev().fold(0.0, |s, c| s * x + c)
}

fn slope(poly: &[f64], x: f64) -> f64 {
    let terms = (1..poly.len()).rev().map(|k| poly[k] * k as f64);
    terms.fold(0.0, |s, c| s * x + c)
}

/// The words of a calibration string.
struct Words<'a>(Vec<&'a str>);

impl Words<'_> {
    fn number(&self, at: usize) -> Option<f64> {
        self.0.get(at)?.parse().ok().filter(|v: &f64| v.is_finite())
    }

    /// `V1.0VectorDouble n v1 .. vn` at `at`: the values and where the next word is.
    fn vector(&self, at: usize) -> Option<(Vec<f64>, usize)> {
        if *self.0.get(at)? != "V1.0VectorDouble" {
            return None;
        }
        let n: usize = self.0.get(at + 1)?.parse().ok().filter(|n| *n <= 64)?;
        let v: Option<Vec<f64>> = (at + 2..at + 2 + n).map(|i| self.number(i)).collect();
        Some((v?, at + 2 + n))
    }

    fn after(&self, from: usize, word: &str) -> Option<usize> {
        let i = self.0.get(from..)?.iter().position(|w| *w == word)?;
        Some(from + i + 1)
    }
}

impl Fine {
    fn read(p: &Params) -> Option<Fine> {
        if p.text("HPClUse") != Some("yes") {
            return None;
        }
        let text = p.text("NTBCal").or_else(|| p.text("HPCStr"))?;
        let w = Words(text.split_whitespace().collect());
        let at = w.after(0, "vCoeff")?;
        let (poly, next) = w.vector(at)?;
        let low = w.number(w.after(next, "minMass")?)?;
        let high = w.number(w.after(next, "maxMass")?)?;
        let used = w.number(w.after(next, "bUse")?)?;
        (!poly.is_empty() && used != 0.0 && low < high).then_some(Fine {
            poly,
            range: (low, high),
        })
    }

    fn correct(&self, mz: f64) -> f64 {
        let far = mz - mz.clamp(self.range.0, self.range.1);
        // past 6 the factor is below 1e-15, and the polynomial may be huge there
        if far.abs() > 6.0 {
            return mz;
        }
        // `libm`, not the `exp` of the system: the same bits in the site and in the app
        mz - value(&self.poly, mz) * libm::exp(-far * far)
    }
}

impl Cubic {
    /// `V1.0CTOF2CalibrationConstants delay step t0 ML1 ML3 cubic shift`; a second set, all zeros, follows.
    fn read(p: &Params) -> Option<Cubic> {
        let w = Words(p.text("NTBCal")?.split_whitespace().collect());
        if *w.0.get(1)? != "12" {
            return None;
        }
        let at = w.after(0, "V1.0CTOF2CalibrationConstants")?;
        let n = |i| w.number(at + i);
        let ml1 = n(3).filter(|v| *v > 0.0)?;
        Some(Cubic {
            poly: [n(2)?, (1e12 / ml1).sqrt(), n(4)?, n(5)?],
            shift: n(6)?,
        })
    }

    /// The m/z at time `t`, by Newton steps from the line through `t0` (the other two terms are small); `None` when they do not settle.
    fn mz(&self, t: f64) -> Option<f64> {
        let mut y = (t - self.poly[0]) / self.poly[1];
        for _ in 0..50 {
            let next = y - (value(&self.poly, y) - t) / slope(&self.poly, y);
            if (next - y).abs() <= 1e-14 * y.abs() {
                return (next > 0.0).then_some(next * next - self.shift);
            }
            y = next;
        }
        None
    }
}

impl Lift {
    /// The polynomials of the reference precursors come first; the run's own follows a vector that is not in a polynomial and `0 0 T t0 precursor`:
    /// `T` is the time set in the method and `t0` the one that was calibrated, the same in a spectrum that was not.
    fn read(p: &Params) -> Option<Lift> {
        let w = Words(p.text("NTBCal")?.split_whitespace().collect());
        let mut at = w.after(0, "V1.0CLift2CalibrationConstants")?;
        let (_, next) = loop {
            let i = w.after(at, "V1.0VectorDouble")? - 1;
            let v = w.vector(i)?;
            if w.0[i - 1] != "V1.0CCalibPolynomial" {
                break v;
            }
            at = v.1;
        };
        let t0 = w.number(next + 3)?;
        if *w.0.get(next + 5)? != "V1.0CCalibPolynomial" {
            return None;
        }
        let (poly, end) = w.vector(next + 6)?;
        let range = (w.number(end + 1)?, w.number(end + 2)?);
        let rising = range.0 >= 0.0
            && range.0 < range.1
            && value(&poly, range.0) < value(&poly, range.1)
            && slope(&poly, range.0) > 0.0
            && slope(&poly, range.1) > 0.0;
        rising.then_some(Lift { t0, poly, range })
    }

    /// sqrt(m/z) at time `t`.
    fn root(&self, t: f64) -> f64 {
        let t = t - self.t0;
        let (mut low, mut high) = self.range;
        for (edge, outside) in [
            (low, t <= value(&self.poly, low)),
            (high, t >= value(&self.poly, high)),
        ] {
            if outside {
                return edge + (t - value(&self.poly, edge)) / slope(&self.poly, edge);
            }
        }
        // halving to the last bit: about 50 steps from any range
        loop {
            let x = 0.5 * (low + high);
            if x <= low || x >= high {
                return x;
            }
            if value(&self.poly, x) < t {
                low = x;
            } else {
                high = x;
            }
        }
    }
}

/// The time of the first sample and the step. `DELAY` is rounded to whole ns and `DW` to eight digits; the constants of the calibration start with the exact ones.
fn clock(p: &Params) -> Option<(f64, f64)> {
    let (delay, step) = (p.number("DELAY")?, p.number("DW")?);
    let exact = p.text("NTBCal").and_then(|t| {
        let w = Words(t.split_whitespace().collect());
        let named = [
            "V3.0CTOFCalibrationConstants",
            "V1.0CTOF2CalibrationConstants",
        ];
        let at = named.iter().find_map(|n| w.after(0, n))?;
        Some((w.number(at)?, w.number(at + 1)?))
    });
    let same = |v: &(f64, f64)| (v.0 - delay).abs() < 1.0 && (v.1 / step - 1.0).abs() < 1e-6;
    Some(exact.filter(same).unwrap_or((delay, step))).filter(|c| c.1 > 0.0)
}

impl Calibration {
    pub fn new(p: &Params) -> Result<Calibration> {
        let Some((delay, step)) = clock(p) else {
            return Err(broken("no DELAY or DW in the parameters"));
        };
        let kind = p
            .text("NTBCal")
            .and_then(|t| t.split_whitespace().nth(1))
            .map(str::to_string);
        let ml = |n| p.number(n).unwrap_or(0.0);
        let rule = if let Some(l) = Lift::read(p) {
            Rule::Lift(l)
        } else if let Some(c) = Cubic::read(p) {
            Rule::Cubic(c)
        } else if ml("ML1") > 0.0 {
            Rule::Tof {
                a: ml("ML3"),
                b: (1e12 / ml("ML1")).sqrt(),
                t0: ml("ML2"),
                fine: Fine::read(p),
            }
        } else {
            let kind = kind.unwrap_or_else(|| "none".into());
            return Err(broken(format!("no m/z calibration (calibrator {kind})")));
        };
        let known = match rule {
            Rule::Tof { .. } => "1",
            Rule::Cubic(_) => "12",
            Rule::Lift(_) => "10",
        };
        Ok(Calibration {
            delay,
            step,
            rule,
            unknown_kind: kind.filter(|k| k != known),
        })
    }

    pub fn is_lift(&self) -> bool {
        matches!(self.rule, Rule::Lift(_))
    }

    /// The words of the method field that says which rule gives the m/z.
    pub fn name(&self) -> &'static str {
        match &self.rule {
            Rule::Tof { fine: Some(_), .. } => "TOF with the high-precision correction",
            Rule::Tof { .. } => "TOF",
            Rule::Cubic(_) => "TOF with a cubic term",
            Rule::Lift(_) => "LIFT",
        }
    }

    /// The m/z of sample `i`; `None` before time zero, where no ion can arrive.
    pub fn mz(&self, i: usize) -> Option<f64> {
        let t = self.delay + self.step * i as f64;
        let (x, fine) = match &self.rule {
            Rule::Cubic(c) => return c.mz(t).filter(|m| *m > 0.0),
            Rule::Lift(l) => (l.root(t), None),
            Rule::Tof { a, b, t0, fine } if *a == 0.0 => ((t - t0) / b, fine.as_ref()),
            Rule::Tof { a, b, t0, fine } => {
                let r = (b * b - 4.0 * a * (t0 - t)).sqrt();
                ((r - b) / (2.0 * a), fine.as_ref())
            }
        };
        let m = fine.map_or(x * x, |f| f.correct(x * x));
        (x > 0.0 && m > 0.0).then_some(m)
    }
}

/// The constants of a calibration in a `.mcf` container: `TimeDelay`, `TimeBase`, `C0`, `C1`, `C2`, `C3` and `DM`, those of `Cubic` with the time of the first sample and the step.
pub struct Law(pub [f64; 7]);

impl Calibration {
    /// The calibration of a spectrum of a container; without its constants, `ML1`..`ML3` of its parameters, which repeat a part of them.
    pub fn of_container(p: &Params, law: Option<Law>) -> Result<Calibration> {
        let Some(Law([delay, step, t0, ml1, a, d, shift])) = law else {
            let mut c = Calibration::new(p)?;
            c.unknown_kind = Some("missing".into());
            return Ok(c);
        };
        if ml1 <= 0.0 || step <= 0.0 {
            return Err(broken("no m/z calibration (its constants are zero)"));
        }
        let b = (1e12 / ml1).sqrt();
        let rule = match (d, shift) {
            (0.0, 0.0) => Rule::Tof {
                a,
                b,
                t0,
                fine: None,
            },
            _ => Rule::Cubic(Cubic {
                poly: [t0, b, a, d],
                shift,
            }),
        };
        Ok(Calibration {
            delay,
            step,
            rule,
            unknown_kind: None,
        })
    }
}

#[cfg(test)]
#[path = "calib_tests.rs"]
mod tests;
