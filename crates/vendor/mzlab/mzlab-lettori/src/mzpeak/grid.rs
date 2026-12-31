//! The coordinate grid encoding (`MS:1003826`): a chunk stores unsigned grid indices and the parameters of the model that turns an index into a coordinate.
//! Written from the specification ("Chunked Layout", "Grid encoding") and, for the two timsTOF models that it leaves to the vendor, from their calibration equations.
//! The indices of the chunk axis are differences (the first one is absolute); those of any other array are absolute.
use mzlab_core::error::Result;

use super::bad;
use super::signal::{texts, Signal};

/// The grid of one chunk row (`kind` is `None` when the row does not use one).
#[derive(Debug, Clone, Default)]
pub(super) struct GridRow {
    pub kind: Option<String>,
    pub parameters: Vec<f64>,
    pub indices: Vec<u32>,
}

impl GridRow {
    /// The coordinates; `delta` when the indices are differences.
    pub fn decode(&self, delta: bool) -> Result<Vec<f64>> {
        let kind = self.kind.as_deref().unwrap_or_default();
        let model = Model::of(kind, &self.parameters)?;
        let mut last = 0u32;
        self.indices
            .iter()
            .map(|&i| {
                last = if delta { last.wrapping_add(i) } else { i };
                let v = model.at(f64::from(last));
                // a value that is not a number would pass for a null further on
                v.is_finite().then_some(v).ok_or_else(|| {
                    bad(format!(
                        "the grid model {kind} gives no coordinate for the index {last}"
                    ))
                })
            })
            .collect()
    }
}

/// A grid model with its parameters, in the order the file stores them.
enum Model {
    /// `MS:1003824`: `(b + a i) / c`, stored `[b, a, c]` (`c` is 1 when it is left out).
    Linear([f64; 3]),
    /// `MS:1003825`: `(b + a i)^2 / c`, stored `[b, a, c]`.
    SquareRoot([f64; 3]),
    /// `MS:9999001`, the inverse mobility of a timsTOF: `1 / (c6 + c7 / (b + a i))`, stored `[c6, c7, b, a]`.
    TimsMobility([f64; 4]),
    /// `MS:9999002`, the m/z of a timsTOF, stored `[c0, c1, c2, c3, c4, a, b]`: the flight time `t = b + a i` is `c0 + c1 s + c2 s^2 + c3 s^3`, and the m/z is `s^2 - c4`.
    TimsMz([f64; 7]),
}

impl Model {
    fn of(kind: &str, p: &[f64]) -> Result<Model> {
        let three = || match *p {
            [b, a] => Some([b, a, 1.0]),
            _ => p.try_into().ok(),
        };
        let model = match kind {
            "MS:1003824" => three().map(Model::Linear),
            "MS:1003825" => three().map(Model::SquareRoot),
            "MS:9999001" => p.try_into().ok().map(Model::TimsMobility),
            "MS:9999002" => p.try_into().ok().map(Model::TimsMz),
            _ => return Err(bad(format!("the grid model `{kind}` is not known"))),
        };
        model.ok_or_else(|| {
            bad(format!(
                "the grid model {kind} does not take {} parameters",
                p.len()
            ))
        })
    }

    fn at(&self, i: f64) -> f64 {
        match *self {
            Model::Linear([b, a, c]) => (b + a * i) / c,
            Model::SquareRoot([b, a, c]) => {
                let r = b + a * i;
                r * r / c
            }
            Model::TimsMobility([c6, c7, b, a]) => 1.0 / (c6 + c7 / (b + a * i)),
            Model::TimsMz([c0, c1, c2, c3, c4, a, b]) => {
                let s = flight_root([c0 - (b + a * i), c1, c2, c3]);
                s * s - c4
            }
        }
    }
}

/// The root of `k0 + k1 s + k2 s^2 + k3 s^3` that continues the one of the straight line (`k2` and `k3` are small corrections).
fn flight_root([k0, k1, k2, k3]: [f64; 4]) -> f64 {
    let line = -k0 / k1;
    let disc = k1 * k1 - 4.0 * k2 * k0;
    // this form of the quadratic root loses no digits when k2 is near zero
    let mut s = if disc >= 0.0 {
        -2.0 * k0 / (k1 + disc.sqrt().copysign(k1))
    } else {
        line
    };
    if k3 != 0.0 {
        for _ in 0..16 {
            let slope = k1 + s * (2.0 * k2 + s * 3.0 * k3);
            let step = (k0 + s * (k1 + s * (k2 + s * k3))) / slope;
            s -= step;
            if step.abs() <= 1e-15 * s.abs() {
                break;
            }
        }
    }
    s
}

impl Signal {
    /// The grid column group `path` of a row group, one entry per row (`n` rows).
    pub(super) fn grid_rows(&mut self, g: usize, path: &str, n: usize) -> Result<Vec<GridRow>> {
        let kinds = self
            .column(g, &format!("{path}.grid_type"))?
            .map_or_else(Vec::new, |c| texts(&c));
        let mut parameters = self.lists(g, &format!("{path}.parameters"))?.into_iter();
        let mut indices = self.lists(g, &format!("{path}.indices"))?.into_iter();
        let mut kinds = kinds.into_iter();
        Ok((0..n)
            .map(|_| GridRow {
                kind: kinds.next().flatten(),
                parameters: parameters.next().unwrap_or_default(),
                // Parquet keeps an unsigned 32-bit integer in a signed one
                indices: indices
                    .next()
                    .unwrap_or_default()
                    .into_iter()
                    .map(|v| v as i64 as u32)
                    .collect(),
            })
            .collect())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn row(kind: &str, parameters: &[f64], indices: &[u32]) -> GridRow {
        GridRow {
            kind: Some(kind.into()),
            parameters: parameters.to_vec(),
            indices: indices.to_vec(),
        }
    }

    #[test]
    fn the_open_models_follow_their_equations() {
        // the worked example of the specification
        let v = row("MS:1003824", &[95.0, 3.75e-7, 1.0], &[2_190_583_200]);
        assert!((v.decode(true).unwrap()[0] - 916.4687).abs() < 1e-9);
        let v = row("MS:1003825", &[10.0, 0.5, 2.0], &[0, 4, 4]);
        assert_eq!(v.decode(true).unwrap(), [50.0, 72.0, 98.0]);
        assert_eq!(v.decode(false).unwrap(), [50.0, 72.0, 72.0]);
        let two = row("MS:1003824", &[1.0, 2.0], &[3]);
        assert_eq!(two.decode(false).unwrap(), [7.0]);
    }

    #[test]
    fn the_flight_time_model_is_inverted_with_and_without_the_cubic_term() {
        for c3 in [0.0, 1e-6, -1e-6] {
            let (c0, c1, c2, c4) = (300.0, 2500.0, 0.002, -0.07);
            for mz in [100.0f64, 555.5, 1700.0] {
                let s = (mz + c4).sqrt();
                let t = c0 + s * (c1 + s * (c2 + s * c3));
                let i = 1000u32;
                let p = [c0, c1, c2, c3, c4, 0.2, t - 0.2 * f64::from(i)];
                let v = row("MS:9999002", &p, &[i]).decode(true).unwrap()[0];
                assert!((v - mz).abs() < 1e-9, "{c3} {mz}: {v}");
            }
        }
    }

    #[test]
    fn an_unknown_model_or_a_wrong_count_is_an_error_not_a_guess() {
        assert!(row("MS:1", &[1.0, 2.0], &[1]).decode(true).is_err());
        assert!(row("MS:1003824", &[1.0], &[1]).decode(true).is_err());
        assert!(GridRow::default().decode(true).is_err());
        let zero = row("MS:1003824", &[1.0, 1.0, 0.0], &[1]);
        assert!(zero.decode(true).is_err());
    }
}
