//! The numbers of a question over the raw data (`raw companions`, `raw isotopes`), each checked against its range: a value outside it is refused under the
//! error key of the route, with the name and the value, never clamped.

use super::Thresholds;
use crate::error::{Error, Result};
use crate::routes::Query;

/// The error `err` of the parameter `name` with the value it was given.
pub(crate) fn refused(err: &'static str, name: &str, v: &str) -> Error {
    Error::new(err)
        .with("name", name.to_string())
        .with("value", v.to_string())
}

pub(crate) struct Checked<'a> {
    pub q: &'a Query,
    /// The error key of the route (`err.raw.companions.param`).
    pub err: &'static str,
}

impl<'a> Checked<'a> {
    pub fn bad(&self, name: &str, v: &str) -> Error {
        refused(self.err, name, v)
    }

    /// The value as text; `None` when it is absent or empty.
    pub fn some(&self, k: &str) -> Option<&'a str> {
        self.q.some(k)
    }

    pub fn num(&self, k: &str) -> Result<Option<f64>> {
        let Some(v) = self.some(k) else {
            return Ok(None);
        };
        let x = v.trim().parse::<f64>().ok().filter(|x| x.is_finite());
        x.map(Some).ok_or_else(|| self.bad(k, v))
    }

    pub fn range(&self, k: &str, d: f64, lo: f64, hi: f64) -> Result<f64> {
        match self.num(k)? {
            None => Ok(d),
            Some(x) if (lo..=hi).contains(&x) => Ok(x),
            Some(x) => Err(self.bad(k, &x.to_string())),
        }
    }

    /// A whole number from `lo` to a million.
    pub fn whole(&self, k: &str, d: usize, lo: f64) -> Result<usize> {
        match self.num(k)? {
            None => Ok(d),
            Some(x) if (lo..=1e6).contains(&x) && x.fract() == 0.0 => Ok(x as usize),
            Some(x) => Err(self.bad(k, &x.to_string())),
        }
    }

    /// `A,B`: two numbers, the first under the second.
    pub fn pair(&self, k: &str) -> Result<Option<(f64, f64)>> {
        let Some(t) = self.some(k) else {
            return Ok(None);
        };
        let w: Vec<f64> = t
            .split(',')
            .filter_map(|s| s.trim().parse::<f64>().ok().filter(|x| x.is_finite()))
            .collect();
        match w[..] {
            [a, b] if a < b && t.split(',').count() == 2 => Ok(Some((a, b))),
            _ => Err(self.bad(k, t)),
        }
    }

    /// The m/z of the question, 1 or more.
    pub fn mz(&self) -> Result<f64> {
        self.num("mz")?
            .filter(|x| *x >= 1.0)
            .ok_or_else(|| self.bad("mz", self.some("mz").unwrap_or("")))
    }

    /// The thresholds of the judge of `raw xic`, over the defaults `d`.
    pub fn thresholds(&self, d: Thresholds) -> Result<Thresholds> {
        Ok(Thresholds {
            min_sn: self.range("min_sn", d.min_sn, 0.0, 1e6)?,
            min_points: self.whole("min_points", d.min_points, 1.0)?,
            alpha: self.range("alpha", d.alpha, 1e-6, 0.5)?,
            side_min: self.range("side_min", d.side_min, 0.0, 1e4)?,
            gates: d.gates,
            gap_min: self.range("gap_min", d.gap_min, 0.0, 1e4)?,
        })
    }
}
