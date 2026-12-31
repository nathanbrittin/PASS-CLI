//! The SRM traces of a sample as plain numbers: read through `Tracce` (an mzML or a sample of a vendor file, `source.rs`) and passed between
//! the engine and the mzFinder workers as bytes (`impacchetta` / `spacchetta`), so an MRM file is never written as an mzML to be read again.

use crate::error::{Error, Result};
use crate::mzml::ChromKind;
use crate::mzmlhead::{chromid::id_polarity, srm_id};
use crate::source::Traces;

/// The chromatogram of one transition: times in minutes.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Trace {
    pub q1: f64,
    pub q3: f64,
    pub ce: Option<f64>,
    pub name: String,
    /// +1 or -1 as the id says it, 0 when it says nothing.
    pub pol: i8,
    pub t: Vec<f64>,
    pub y: Vec<f64>,
}

/// Every SRM chromatogram with Q1 and Q3, in the order of the file.
pub fn leggi<T: Traces>(t: &mut T) -> Result<Vec<Trace>> {
    t.srm()
}

/// `Tracce::srm` for a reader of chromatograms: the list, then each of kind SRM.
pub(crate) fn from_entries<T: Traces + ?Sized>(t: &mut T) -> Result<Vec<Trace>> {
    let mut out = Vec::new();
    for v in t.chromatograms()? {
        if v.tipo != ChromKind::Srm {
            continue;
        }
        // one whose data do not decode is left out, as from an mzML
        let c = match t.chromatogram(&v.id) {
            Err(e) if crate::readers::damages_one(&e) => continue,
            c => c?,
        };
        let (_, _, ce, name) = srm_id(&c.id);
        let (Some(q1), Some(q3)) = (c.q1, c.q3) else {
            continue;
        };
        out.push(Trace {
            q1,
            q3,
            ce,
            name,
            pol: id_polarity(&c.id).unwrap_or(0),
            t: c.time,
            y: c.intensity,
        });
    }
    Ok(out)
}

/// `u32 n`, then per trace `q1 q3 ce(NaN: none) polarity` as `f64`, `u32` name length and bytes, `u32` points, the times and the intensities as `f64` (little endian).
pub fn impacchetta(v: &[Trace]) -> Vec<u8> {
    let mut b = (v.len() as u32).to_le_bytes().to_vec();
    for s in v {
        for x in [s.q1, s.q3, s.ce.unwrap_or(f64::NAN), f64::from(s.pol)] {
            b.extend(x.to_le_bytes());
        }
        b.extend((s.name.len() as u32).to_le_bytes());
        b.extend(s.name.as_bytes());
        let n = s.t.len().min(s.y.len());
        b.extend((n as u32).to_le_bytes());
        for x in s.t[..n].iter().chain(&s.y[..n]) {
            b.extend(x.to_le_bytes());
        }
    }
    b
}

struct Cursor<'a>(&'a [u8]);

impl Cursor<'_> {
    fn prendi(&mut self, n: usize) -> Result<&[u8]> {
        if self.0.len() < n {
            return Err(Error::new("error.badIndex"));
        }
        let (a, b) = self.0.split_at(n);
        self.0 = b;
        Ok(a)
    }
    fn u32(&mut self) -> Result<usize> {
        Ok(u32::from_le_bytes(self.prendi(4)?.try_into().unwrap_or_default()) as usize)
    }
    fn f64(&mut self) -> Result<f64> {
        Ok(f64::from_le_bytes(
            self.prendi(8)?.try_into().unwrap_or_default(),
        ))
    }
    fn series(&mut self, n: usize) -> Result<Vec<f64>> {
        (0..n).map(|_| self.f64()).collect()
    }
}

/// The traces `impacchetta` wrote.
pub fn spacchetta(b: &[u8]) -> Result<Vec<Trace>> {
    let mut c = Cursor(b);
    let n = c.u32()?;
    let mut out = Vec::new();
    for _ in 0..n {
        let (q1, q3, ce, pol) = (c.f64()?, c.f64()?, c.f64()?, c.f64()?);
        let len = c.u32()?;
        let name = String::from_utf8_lossy(c.prendi(len)?).into_owned();
        let p = c.u32()?;
        let (t, y) = (c.series(p)?, c.series(p)?);
        out.push(Trace {
            q1,
            q3,
            ce: (!ce.is_nan()).then_some(ce),
            name,
            pol: pol as i8,
            t,
            y,
        });
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn round_trip() {
        let v = vec![
            Trace {
                q1: 301.1,
                q3: 150.0,
                ce: Some(25.0),
                name: "quant".into(),
                pol: -1,
                t: vec![0.0, 0.1],
                y: vec![1.0, 2.0],
            },
            Trace::default(),
        ];
        assert_eq!(spacchetta(&impacchetta(&v)).unwrap(), v);
        assert!(spacchetta(&impacchetta(&v)[..20]).is_err());
    }
}
