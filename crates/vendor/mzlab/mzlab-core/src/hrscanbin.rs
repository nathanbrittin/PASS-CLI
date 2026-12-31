//! `/api/scanbin` of a CENTROID file (`App.scanbin`): the scans of `/api/spectra` as one binary block, without JSON numbers: 4 bytes (little endian) =
//! length of the JSON header `{n, scans: [{i, sid, rt, no, filter, mode, n, np, dec, w, nl, tic}]}`, then for every scan its peaks: the m/z (float64) and
//! the intensities, both with the decimals of `/api/spectra`, so that a scan reads the same by its number and by its time. With `w` = 4 an intensity is an
//! int32 of its last decimal (`dec` decimals); with 8 one is too tall for that and all are float64. `Ok(None)` = Python's (profile scans, a request it must refuse).

use crate::error::Result;
use crate::idxread::ReadAt;
use crate::json::{Out, round};
use crate::routes::{Query, Routes};
use crate::smallint::decimals;
use crate::source::Scansioni;

/// The intensities as whole numbers of their last decimal, or `None` where one does not fit in 32 bits.
fn units(y: &[f64], dec: usize) -> Option<Vec<i32>> {
    let ten = 10f64.powi(dec as i32);
    let whole = |v: &f64| {
        Some((round(*v, dec) * ten).round())
            .filter(|u| u.abs() <= i32::MAX as f64)
            .map(|u| u as i32)
    };
    y.iter().map(whole).collect()
}

impl<R: ReadAt> Routes<R> {
    /// The block of the scans asked for, from the mzML by offset.
    pub fn scanbin_route<M: Scansioni + ?Sized>(
        &mut self,
        q: &Query,
        mzml: &mut M,
    ) -> Result<Option<Vec<u8>>> {
        if !self.has_scans() {
            return Ok(None);
        }
        let Some(p) = self.picked_scans(q, mzml, 0.1, true)? else {
            return Ok(None);
        };
        let mut o = Out::default();
        o.raw("{\"n\":").int(p.n as i64).raw(",\"scans\":[");
        let mut body: Vec<u8> = Vec::new();
        for (k, r) in p.rows.iter().enumerate() {
            let sc = &self.idx.scans[r.sid as usize];
            o.raw(if k > 0 { "," } else { "" })
                .raw("{\"i\":")
                .int(r.j as i64)
                .raw(",\"sid\":")
                .int(r.sid)
                .raw(",\"rt\":")
                .num(round(r.rt, 4));
            o.raw(",\"no\":")
                .int(sc.number(r.sid as usize))
                .raw(",\"filter\":")
                .str(&sc.filter)
                .raw(",\"mode\":\"centroid\",\"n\":")
                .int(r.mz.len() as i64);
            let dec = decimals(&r.y);
            let units = units(&r.y, dec);
            o.raw(",\"np\":0,\"dec\":")
                .int(dec as i64)
                .raw(",\"w\":")
                .int(if units.is_some() { 4 } else { 8 });
            o.raw(",\"nl\":")
                .num(r.y.iter().copied().fold(0.0, f64::max))
                .raw(",\"tic\":")
                .num(r.y.iter().sum())
                .raw("}");
            r.mz.iter()
                .for_each(|v| body.extend_from_slice(&round(*v, p.nd).to_le_bytes()));
            match units {
                Some(u) => u
                    .iter()
                    .for_each(|v| body.extend_from_slice(&v.to_le_bytes())),
                None => {
                    r.y.iter()
                        .for_each(|v| body.extend_from_slice(&round(*v, dec).to_le_bytes()))
                }
            }
        }
        o.raw("]}");
        let mut out = (o.0.len() as u32).to_le_bytes().to_vec();
        out.extend_from_slice(o.0.as_bytes());
        out.extend(body);
        Ok(Some(out))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn whole_numbers_of_the_last_decimal_give_the_intensities_of_the_other_routes() {
        let y = [4397.05, 1234.25, 0.0, 18498.332, 214_748_364.7];
        let u = units(&y, 1).unwrap();
        assert_eq!(
            u.iter().map(|&v| v as f64 / 10.0).collect::<Vec<_>>(),
            y.map(|v| round(v, 1))
        );
        assert_eq!(
            units(&[0.012345678912, 0.5], 9),
            Some(vec![12_345_679, 500_000_000])
        );
        assert_eq!(units(&[1.0, 214_748_364.8], 1), None);
        assert_eq!(units(&[f64::NAN], 1), None);
    }
}
