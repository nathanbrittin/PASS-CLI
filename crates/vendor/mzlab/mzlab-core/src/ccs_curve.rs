//! The CCS of a drift time: the calibration a travelling-wave run carries (`docs/agenti/mobility-map.md`).

use super::Gas;
use crate::json::{Out, Value};

/// The CCS calibration a travelling-wave run carries: `CCS = coefficient (t + t0)^exponent z / sqrt(mu)`, `t` the drift time in ms and `mu` the reduced mass
/// of the ion and nitrogen in Da. The gas and the temperature of a request have no part in it: they are those of the calibration.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Curve {
    pub coefficient: f64,
    pub exponent: f64,
    pub t0: f64,
}

/// The names of a curve in an answer, in the order of its fields.
const CURVE: [&str; 3] = ["coefficient", "exponent", "t0"];

impl Curve {
    /// The CCS before the charge and the mass of the ion, as the calibration file lists it for its standards; `None` for a time the curve does not reach.
    pub fn adjusted(self, ms: f64) -> Option<f64> {
        let t = ms + self.t0;
        let v = self.coefficient * libm::pow(t, self.exponent);
        (t > 0.0 && v.is_finite() && v > 0.0).then_some(v)
    }

    /// The CCS in A2 of an ion with this drift time in ms.
    pub fn ccs(self, ms: f64, mz: f64, z: u32) -> Option<f64> {
        let z = f64::from(z);
        let (ion, n2) = (mz * z, Gas::default().mass);
        let mu = ion * n2 / (ion + n2);
        self.adjusted(ms).map(|v| v * z / mu.sqrt())
    }

    fn numbers(self) -> [f64; 3] {
        [self.coefficient, self.exponent, self.t0]
    }

    fn of_numbers([coefficient, exponent, t0]: [f64; 3]) -> Curve {
        Curve {
            coefficient,
            exponent,
            t0,
        }
    }

    /// `{"coefficient":...,"exponent":...,"t0":...}`.
    pub fn write(self, o: &mut Out) {
        for (k, (name, v)) in CURVE.iter().zip(self.numbers()).enumerate() {
            o.raw(if k > 0 { "," } else { "{" }).str(name);
            o.raw(":").num(v);
        }
        o.raw("}");
    }

    /// What `write` wrote.
    pub fn read(v: &Value) -> Option<Curve> {
        let [a, b, c] = CURVE.map(|k| v.get(k).and_then(Value::f64));
        Some(Curve::of_numbers([a?, b?, c?]))
    }

    /// The curve as 24 bytes, between two modules of the site.
    pub fn to_bytes(self) -> [u8; 24] {
        let mut b = [0; 24];
        for (to, v) in b.chunks_exact_mut(8).zip(self.numbers()) {
            to.copy_from_slice(&v.to_le_bytes());
        }
        b
    }

    /// What `to_bytes` wrote; `None` for any other length.
    pub fn of_bytes(b: &[u8]) -> Option<Curve> {
        let (&[a, b, c], []) = b.as_chunks::<8>() else {
            return None;
        };
        Some(Curve::of_numbers([a, b, c].map(f64::from_le_bytes)))
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::super::at;
    use super::*;

    #[test]
    fn a_calibration_gives_the_ccs_of_a_drift_time() {
        let c = Curve {
            coefficient: 300.0,
            exponent: 0.5,
            t0: -1.0,
        };
        // 300 * sqrt(5 - 1) = 600; m/z 500 and nitrogen have the reduced mass 26.5272 Da
        assert_eq!(c.adjusted(5.0), Some(600.0));
        let one = c.ccs(5.0, 500.0, 1).unwrap();
        assert!((one - 116.4943).abs() < 1e-3, "{one}");
        // the mass is that of the ion, not its m/z
        assert_eq!(c.ccs(5.0, 250.0, 2), Some(2.0 * one));
        // a time the curve does not reach, and a unit it is not for
        assert_eq!((c.ccs(1.0, 500.0, 1), c.ccs(0.5, 500.0, 1)), (None, None));
        let g = Gas::default();
        assert_eq!(at("ms", Some(c), g, 5.0, 500.0, 1), Some(one));
        assert_eq!(at("ms", None, g, 5.0, 500.0, 1), None);
        assert_eq!(at("k0", None, g, 1.0, 500.0, 1), Some(g.ccs(1.0, 500.0, 1)));
        // to another module and to an answer, and back
        assert_eq!(Curve::of_bytes(&c.to_bytes()), Some(c));
        assert_eq!(Curve::of_bytes(&c.to_bytes()[1..]), None);
        let mut o = Out::default();
        c.write(&mut o);
        assert_eq!(o.0, r#"{"coefficient":300,"exponent":0.5,"t0":-1}"#);
        let v = crate::json::parse(o.0.as_bytes()).unwrap();
        assert_eq!(Curve::read(&v), Some(c));
    }
}
