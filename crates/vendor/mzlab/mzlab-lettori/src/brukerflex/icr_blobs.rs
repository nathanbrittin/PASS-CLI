//! The blobs of a spectrum of an FT-ICR (docs/agenti/bruker-mcf.md): its profile, its lines and the law of its masses.

use super::blob::{Blob, Value};
use super::broken;
use super::container::{Place, Spectrum};
use super::index::Names;
use crate::brukerbaf::calib::Calibration;
use mzlab_core::error::Result;
use mzlab_core::readers::{Limits, Member};
use std::io::Read;

impl Spectrum {
    /// Whether every blob the points of an FT-ICR spectrum need is in the files.
    pub fn is_whole(&self, members: &[Member]) -> bool {
        let law = self.calibration.or(self.parameters);
        let points = self.counts.or(self.lines);
        let there = |p: Option<Place>| p.is_some_and(|p| p.whole(members));
        there(law) && there(points)
    }

    /// The profile of an FT-ICR spectrum, from the point of the highest frequency; `None` in a run that keeps the lines alone.
    pub fn profile(&self, members: &mut [Member], limits: &Limits) -> Result<Option<Vec<f64>>> {
        if self.counts.is_none() {
            return Ok(None);
        }
        self.samples(members, limits, |b, n| inflated(b, n, limits))
            .map(Some)
    }

    /// The positions of the lines, as fractional points of the profile, and their heights.
    pub fn lines(&self, members: &mut [Member], limits: &Limits) -> Result<(Vec<f64>, Vec<f64>)> {
        let place = self
            .lines
            .ok_or_else(|| broken("a spectrum with no lines"))?;
        let b = place.bytes(members, limits)?;
        let (r, v) = Blob::read(&b)?;
        let numbers = |name: &str| -> Vec<f64> {
            let one = |v: &Value| match v {
                Value::Real(x) => Some(*x),
                _ => None,
            };
            r.list(&v, name).iter().filter_map(one).collect()
        };
        let (x, y) = (numbers("Indexes"), numbers("Intensities"));
        (x.len() == y.len())
            .then_some((x, y))
            .ok_or_else(|| broken("the lines of a spectrum"))
    }

    /// The FT-ICR law of the spectrum: of its calibration, or of its parameters, which repeat it.
    pub fn masses(
        &self,
        members: &mut [Member],
        names: &Names,
        limits: &Limits,
    ) -> Result<Calibration> {
        let law = |mode: Option<f64>, n: [Option<f64>; 5]| {
            let [c1, c2, c3, size, high] = n.map(|n| n.filter(|v| v.is_finite()));
            Calibration::ft(mode? as u32, [c1.unwrap_or(0.0), c2?, c3?], size?, high?)
        };
        let found = match self.calibration {
            Some(place) => {
                let b = place.small()?.bytes(members, limits)?;
                let (r, v) = Blob::read(&b)?;
                r.field(&v, "Transformator").and_then(|t| {
                    let names = ["alpha", "beta", "frequencyHigh", "size", "frequencyWidth"];
                    law(r.number(t, "calibMode"), names.map(|n| r.number(t, n)))
                })
            }
            None => {
                let p = self.params(members, names, limits)?;
                let names = ["ML3", "ML2", "ML1", "SI", "SW_h"];
                law(p.number("Calmet"), names.map(|n| p.number(n)))
            }
        };
        found.ok_or_else(|| broken("the m/z calibration of a spectrum is of an unknown kind"))
    }
}

/// `n` numbers of 32 bits, packed by zlib.
fn inflated(b: &[u8], n: u64, limits: &Limits) -> Result<Vec<f64>> {
    let size = n.checked_mul(4).ok_or_else(|| broken("a profile"))?;
    // eight bytes in memory for each four of the file
    limits.fits(size.saturating_mul(2))?;
    let mut raw = Vec::new();
    // a byte more than declared tells that there are more
    flate2::read::ZlibDecoder::new(b)
        .take(size + 1)
        .read_to_end(&mut raw)
        .map_err(|e| broken(format!("zlib profile: {e}")))?;
    if raw.len() as u64 != size {
        return Err(broken("the profile is not as long as the file declares"));
    }
    let (words, _) = raw.as_chunks::<4>();
    Ok(words
        .iter()
        .map(|w| f64::from(f32::from_le_bytes(*w)))
        .collect())
}
