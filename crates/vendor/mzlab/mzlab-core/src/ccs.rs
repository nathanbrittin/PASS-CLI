//! The collision cross section (CCS, in square angstrom) of an ion from its reduced mobility, and the way back: the Mason-Schamp equation
//! (`docs/agenti/mobility-map.md`). The gas and the temperature are parameters and the answer (`ccs/1`) repeats them.

use crate::error::{Error, Result};
use crate::json::{round, Out};
use crate::routes::Query;

#[path = "ccs_curve.rs"]
mod curve;
pub use curve::Curve;

/// Constants of the SI (2019) and the atomic mass constant of CODATA 2022.
const E: f64 = 1.602_176_634e-19;
const KB: f64 = 1.380_649e-23;
const DALTON: f64 = 1.660_539_068_92e-27;
/// The number density of a gas at 273.15 K and 101325 Pa: a reduced mobility is given at this density.
const N0: f64 = 101_325.0 / (KB * 273.15);

/// The gases of a request by name, with their mean molecular mass in Da.
const GASES: [(&str, f64); 4] = [
    ("N2", 28.0134),
    ("He", 4.002_602),
    ("Ar", 39.948),
    ("CO2", 44.0095),
];
/// The temperature when the request does not say (K).
const TEMPERATURE: f64 = 305.0;

/// What the ion moves in.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Gas {
    pub mass: f64,
    pub kelvin: f64,
}

impl Default for Gas {
    fn default() -> Self {
        Gas {
            mass: GASES[0].1,
            kelvin: TEMPERATURE,
        }
    }
}

impl Gas {
    /// `gas` (a name of `GASES` or a mass in Da) and `temp` (K) of a request.
    pub fn of(q: &Query) -> Result<Gas> {
        let mut g = Gas::default();
        if let Some(t) = q.get("gas") {
            let named = GASES.iter().find(|n| n.0.eq_ignore_ascii_case(t));
            g.mass = named.map(|n| n.1).or_else(|| t.parse().ok()).unwrap_or(0.0);
            positive("gas", g.mass)?;
        }
        if let Some(t) = q.num("temp")? {
            g.kelvin = positive("temp", t)?;
        }
        Ok(g)
    }

    /// CCS times the reduced mobility (A2 cm2/(V s)) of an ion: `3/16 (2 pi / (mu k T))^(1/2) z e / N0`.
    fn product(self, mz: f64, z: u32) -> f64 {
        let z = f64::from(z);
        let ion = mz * z;
        let mu = ion * self.mass / (ion + self.mass) * DALTON;
        let si =
            3.0 / 16.0 * (2.0 * std::f64::consts::PI / (mu * KB * self.kelvin)).sqrt() * z * E / N0;
        // m2 to A2 is 1e20, m2/(V s) to cm2/(V s) is 1e4
        si * 1e24
    }

    /// The CCS in A2 of an ion with this 1/K0 in V s/cm2.
    pub fn ccs(self, k0: f64, mz: f64, z: u32) -> f64 {
        self.product(mz, z) * k0
    }

    /// The 1/K0 in V s/cm2 of an ion with this CCS in A2.
    pub fn k0(self, ccs: f64, mz: f64, z: u32) -> f64 {
        ccs / self.product(mz, z)
    }

    /// `,"gas":...,"temp":...` of an answer.
    pub fn write(self, o: &mut Out) {
        o.raw(",\"gas\":").num(self.mass);
        o.raw(",\"temp\":").num(self.kelvin);
    }
}

/// The CCS of an ion at the mobility `mob`: with the gas from 1/K0 (`unit` `k0`), with the calibration of the run from a drift time; `None` for a drift
/// time without one.
pub fn at(unit: &str, curve: Option<Curve>, gas: Gas, mob: f64, mz: f64, z: u32) -> Option<f64> {
    if unit == "k0" {
        return Some(gas.ccs(mob, mz, z));
    }
    curve?.ccs(mob, mz, z)
}

fn positive(name: &str, v: f64) -> Result<f64> {
    if v.is_finite() && v > 0.0 {
        return Ok(v);
    }
    Err(Error::new("err.request.badValue")
        .with("name", name)
        .with("value", v))
}

/// The charge of a request: `None` when it does not say. The sign does not change the CCS.
pub fn charge(q: &Query) -> Result<Option<u32>> {
    let Some(z) = q.num("z")? else {
        return Ok(None);
    };
    let n = positive("z", z.abs())?;
    if n.fract() != 0.0 || n > 1000.0 {
        return Err(Error::new("err.request.badValue")
            .with("name", "z")
            .with("value", z));
    }
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)] // a whole number up to 1000
    Ok(Some(n as u32))
}

/// `/api/ccs`: `mz` and `z` with `k0` (1/K0 in V s/cm2) or `ccs` (A2), `gas` and `temp`. The one that is missing is computed.
pub fn route(q: &Query) -> Result<String> {
    let need = |name: &str| -> Result<f64> {
        let v = q.num(name)?.unwrap_or(f64::NAN);
        positive(name, v)
    };
    let mz = need("mz")?;
    let z = charge(q)?.ok_or_else(|| Error::new("err.request.badValue").with("name", "z"))?;
    let gas = Gas::of(q)?;
    let (k0, ccs) = match q.num("ccs")? {
        Some(c) => (gas.k0(positive("ccs", c)?, mz, z), c),
        None => {
            let k = need("k0")?;
            (k, gas.ccs(k, mz, z))
        }
    };
    let mut o = Out::default();
    o.raw("{\"schema\":\"ccs/1\",\"mz\":").num(mz);
    o.raw(",\"z\":").int(i64::from(z));
    gas.write(&mut o);
    o.raw(",\"k0\":").num(round(k0, 6));
    o.raw(",\"ccs\":").num(round(ccs, 3)).raw("}");
    Ok(o.0)
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    fn q(t: &str) -> Query {
        Query::parse(t)
    }

    #[test]
    fn the_equation_by_hand() {
        // mu = 500*28.0134/528.0134 Da at 305 K in nitrogen, one charge, 1/K0 = 1: worked out apart, with the constants of the SI
        let c = Gas::default().ccs(1.0, 500.0, 1);
        assert!((c - 205.7823).abs() < 1e-3, "{c}");
        // 1/K0 multiplies, and the ion of twice the charge at half the m/z has twice the CCS
        assert!((Gas::default().ccs(2.0, 500.0, 1) - 2.0 * c).abs() < 1e-9);
        assert!((Gas::default().ccs(1.0, 250.0, 2) - 2.0 * c).abs() < 1e-9);
    }

    #[test]
    fn there_and_back_give_the_start() {
        let a = route(&q("mz=500&z=-2&k0=1.1&gas=he&temp=300")).unwrap();
        assert!(a.contains("\"gas\":4.002602,\"temp\":300"), "{a}");
        let g = Gas {
            mass: 4.002_602,
            kelvin: 300.0,
        };
        let c = g.ccs(1.1, 500.0, 2);
        let b = route(&q(&format!("mz=500&z=2&ccs={c}&gas=He&temp=300"))).unwrap();
        assert_eq!(a, b);
    }

    #[test]
    fn a_value_that_is_missing_or_wrong_is_named() {
        for (t, name) in [
            ("mz=500&k0=1", "z"),
            ("mz=500&k0=1&z=0", "z"),
            ("mz=500&k0=1&z=1.5", "z"),
            ("k0=1&z=1", "mz"),
            ("mz=500&z=1", "k0"),
            ("mz=500&z=1&ccs=-3", "ccs"),
            ("mz=500&z=1&k0=1&gas=xenonn", "gas"),
            ("mz=500&z=1&k0=1&temp=-1", "temp"),
        ] {
            let e = route(&q(t)).unwrap_err().to_json();
            assert!(e.contains(&format!("\"name\":\"{name}\"")), "{t}: {e}");
        }
    }
}
