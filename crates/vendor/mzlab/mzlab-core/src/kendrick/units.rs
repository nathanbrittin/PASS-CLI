//! The repeating units of a homologous series: the common ones, and any formula with a mass (`unit_of`). No text falls back to another unit.

use super::js_round;
use crate::elements::{mass, parse_formula};
use crate::error::{Error, Result};
use std::borrow::Cow;

/// A repeating unit: exact monoisotopic mass (C = 12 by definition) and nominal mass.
#[derive(Debug, Clone, PartialEq)]
pub struct Unit {
    pub id: Cow<'static, str>,
    pub mass: f64,
    pub nominal: f64,
}

const H: f64 = 1.007_825_032_23;
const F: f64 = 18.998_403_162_73;
const O: f64 = 15.994_914_619_57;

fn unit(id: &'static str, mass: f64) -> Unit {
    Unit {
        id: Cow::Borrowed(id),
        mass,
        nominal: js_round(mass),
    }
}

/// The units of the panel, CF2 first (the default).
pub fn units() -> [Unit; 4] {
    [
        unit("CF2", 12.0 + 2.0 * F),
        unit("CF2O", 12.0 + 2.0 * F + O),
        unit("C2F4", 24.0 + 4.0 * F),
        unit("CH2", 12.0 + 2.0 * H),
    ]
}

/// The largest charge a series is searched at.
pub const MAX_CHARGE: f64 = 4.0;

/// The value of `unit` that tries every common unit.
pub const ALL: &str = "all";

/// The common units after the four of `units`: ethylene and propylene oxide, lactic acid, ethylene terephthalate, ethylene carbonate,
/// dimethylsiloxane, caprolactam.
const MORE: [&str; 7] = [
    "C2H4O", "C3H6O", "C3H4O2", "C10H8O4", "C3H4O3", "C2H6OSi", "C6H11NO",
];

/// The ids of the common units, in the order the lists show them.
pub fn common_ids() -> Vec<&'static str> {
    let mut ids = vec!["CF2", "CF2O", "C2F4", "CH2"];
    ids.extend(MORE);
    ids
}

/// The common units.
pub fn common_units() -> Vec<Unit> {
    let more = MORE.iter().filter_map(|id| unit_of(id).ok());
    units().into_iter().chain(more).collect()
}

/// The unit written as `text`: one of `units`, else the mass of the formula. A text that is no formula is an error that repeats it.
pub fn unit_of(text: &str) -> Result<Unit> {
    let id = text.trim();
    if let Some(u) = units().into_iter().find(|u| u.id == id) {
        return Ok(u);
    }
    let known = id.starts_with(|c: char| c.is_ascii_uppercase() || c == '(');
    let m = if known {
        parse_formula(id).map_or(0.0, |f| mass(&f))
    } else {
        0.0
    };
    if !m.is_finite() || js_round(m) < 1.0 {
        return Err(Error::new("err.stat.kmd.unit")
            .with("unit", id)
            .with("allowed", common_ids().join(", ")));
    }
    Ok(Unit {
        id: Cow::Owned(id.to_string()),
        mass: m,
        nominal: js_round(m),
    })
}

/// Whether a series read at charge `z` is one: with every step a multiple of a divisor of `z` it is a series of a lower charge.
pub fn steps_fit_charge(steps: impl Iterator<Item = u64>, z: usize) -> bool {
    let gcd = |mut a: u64, mut b: u64| {
        while b != 0 {
            (a, b) = (b, a % b);
        }
        a
    };
    steps.fold(z as u64, gcd) == 1
}

/// Which series of a run over several units are already told by another one: all the members of `sets[i]` are in a longer set, or in an equal one listed before.
pub fn contained(sets: &[&[usize]]) -> Vec<bool> {
    let sorted: Vec<Vec<usize>> = sets
        .iter()
        .map(|s| {
            let mut v = s.to_vec();
            crate::sortc::by(&mut v, |a, b| a.cmp(b));
            v
        })
        .collect();
    let within = |a: &[usize], b: &[usize]| a.iter().all(|x| b.binary_search(x).is_ok());
    (0..sorted.len())
        .map(|i| {
            (0..sorted.len()).any(|j| {
                let (a, b) = (&sorted[i], &sorted[j]);
                (b.len() > a.len() || (b.len() == a.len() && j < i)) && within(a, b)
            })
        })
        .collect()
}
