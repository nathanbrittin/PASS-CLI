//! The m/z calibration of a frame (`MzCalibration`): the time of flight of a TOF index and the quadratic-in-sqrt law that turns it into m/z (`ModelType` 1), then the
//! correction of otofControl 6 and later, a polynomial of the m/z (`ModelType` 2; docs/agenti/bruker.md).

use super::sqlite_min::Val;
use crate::brukerbaf::calib::residual;

/// One row of `MzCalibration`.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct MzCal {
    pub model: i64,
    /// ns per TOF index.
    pub timebase: f64,
    /// ns before the first sample.
    pub delay: f64,
    pub c: [f64; 5],
    /// Temperatures (T1, T2) of the calibration and their coefficients (ppm of m/z per degree): the frame's temperatures move the m/z.
    pub temp: [f64; 2],
    pub coef: [f64; 2],
    /// The correction of a model 2.
    pub residual: Residual,
}

/// What a model 2 takes away from the m/z of its law: a polynomial, fitted between two calibrants.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Residual {
    /// m/z of the first and of the last calibrant.
    pub range: (f64, f64),
    /// Coefficients, the constant first.
    pub poly: Vec<f64>,
}

impl Residual {
    /// From the columns `C5`..: the range, how many coefficients, the coefficients. More of them than columns: a law that is not known, refused by `validate`.
    pub fn of_row(r: &[Val]) -> Residual {
        let at = |i: usize| r.get(i).and_then(Val::f64).unwrap_or(f64::NAN);
        let terms = r.get(2).and_then(Val::i64).unwrap_or(0);
        Residual {
            range: (at(0), at(1)),
            poly: (0..terms.clamp(0, 32))
                .map(|i| at(3 + i as usize))
                .collect(),
        }
    }
}

impl MzCal {
    /// m/z of the (possibly fractional) TOF index `tof` in a frame of this `factor`.
    pub fn mz(&self, tof: f64, factor: f64) -> f64 {
        residual(
            self.law(tof) * factor,
            &self.residual.poly,
            self.residual.range,
        )
    }

    /// The law of both models: `t = delay + timebase·tof` and `t = C0 + k·√(m/z + C4) + C2·(m/z)`, `k = 1e6/√C1`, solved for m/z.
    /// A model 2 has no shift `C4` (its `C3` and `C4` repeat `C0` and `C2`).
    fn law(&self, tof: f64) -> f64 {
        let [c0, c1, c2, _c3, c4] = self.c;
        let c4 = if self.model == 2 { 0.0 } else { c4 };
        let t = self.delay + self.timebase * tof;
        let k = 1e6 / c1.sqrt();
        let u = t - c0 + c2 * c4;
        let s = 2.0 * u / (k + (k * k + 4.0 * c2 * u).sqrt());
        s * s - c4
    }

    /// The factor of the m/z of a frame measured at temperatures `t1`, `t2`: `1 - 1e-6·(dC1·(t1 - T1) + dC2·(t2 - T2))`.
    pub fn factor(&self, t1: f64, t2: f64) -> f64 {
        let f =
            1.0 - 1e-6 * (self.coef[0] * (t1 - self.temp[0]) + self.coef[1] * (t2 - self.temp[1]));
        if f.is_finite() {
            f
        } else {
            1.0
        }
    }

    /// Whether the constants make a usable law (a hostile file may bring zeros or NaN).
    pub fn validate(&self) -> bool {
        matches!(self.model, 1 | 2)
            && [self.residual.range.0, self.residual.range.1]
                .iter()
                .chain(&self.residual.poly)
                .all(|x| x.is_finite())
            && self.c[1] > 0.0
            && self.c.iter().all(|x| x.is_finite())
            && self.timebase.is_finite()
            && self.delay.is_finite()
    }
}

#[cfg(test)]
mod test {
    use super::*;

    #[test]
    fn tof_and_mz_invert() {
        let c = MzCal {
            model: 1,
            timebase: 0.125,
            delay: 18502.75,
            c: [280.6435408329972, 150581.44261048065, 0.0, 0.0, 0.0],
            ..MzCal::default()
        };
        assert!(c.validate());
        let m = c.mz(269196.13333333336, 1.0);
        assert!((m - 405.164).abs() < 1e-3, "{m}");
        assert!(c.mz(2.0e5, 1.0) < c.mz(2.1e5, 1.0));
    }

    #[test]
    fn the_quadratic_and_offset_terms_invert_the_forward_law() {
        let c = MzCal {
            model: 1,
            timebase: 0.125,
            delay: 18502.75,
            c: [280.0, 150_000.0, 2.0, 0.0, 0.5],
            ..MzCal::default()
        };
        // t = C0 + k·√(m/z + C4) + C2·(m/z) for m/z 400, back to its TOF index
        let k = 1e6 / c.c[1].sqrt();
        let t = c.c[0] + k * (400.0f64 + c.c[4]).sqrt() + c.c[2] * 400.0;
        let m = c.mz((t - c.delay) / c.timebase, 1.0);
        assert!((m - 400.0).abs() < 1e-6, "{m}");
    }

    #[test]
    fn a_model_2_takes_its_polynomial_away_and_fades_past_the_calibrants() {
        let mut c = MzCal {
            model: 2,
            timebase: 0.125,
            delay: 18502.75,
            c: [280.0, 150_000.0, 2.0, 280.0, 2.0],
            residual: Residual {
                range: (100.0, 1000.0),
                poly: vec![0.01, 1e-5],
            },
            ..MzCal::default()
        };
        assert!(c.validate());
        let at = |c: &MzCal, m: f64, factor: f64| {
            let t = c.c[0] + 1e6 / c.c[1].sqrt() * m.sqrt() + c.c[2] * m;
            c.mz((t - c.delay) / c.timebase, factor)
        };
        let near = |a: f64, b: f64| assert!((a - b).abs() < 1e-7, "{a} {b}");
        near(at(&c, 400.0, 1.0), 400.0 - 0.014);
        // the temperature comes before the polynomial
        near(at(&c, 400.0, 1.0 + 1e-3), 400.4 - (0.01 + 400.4e-5));
        near(at(&c, 99.0, 1.0), 99.0 - 0.011 * (-1.0f64).exp());
        near(at(&c, 1002.0, 1.0), 1002.0 - 0.02 * (-4.0f64).exp());
        near(at(&c, 60.0, 1.0), 60.0);
        c.residual.poly[1] = f64::NAN;
        assert!(!c.validate());
    }

    #[test]
    fn the_temperature_factor_adds_both_terms() {
        let c = MzCal {
            temp: [25.0, 30.0],
            coef: [2.0, 3.0],
            ..MzCal::default()
        };
        // 1 - 1e-6·(2·(26 - 25) + 3·(32 - 30)) = 1 - 8e-6
        assert!((c.factor(26.0, 32.0) - (1.0 - 8e-6)).abs() < 1e-12);
        assert_eq!(c.factor(25.0, 30.0), 1.0);
        assert_eq!(c.factor(f64::NAN, 30.0), 1.0);
    }
}
