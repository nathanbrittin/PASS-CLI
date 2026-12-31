//! The points of a scan with their ion mobility, from a readers module to the `mobility` module of the site: two `.wasm` with a memory each, so a scan
//! crosses as one block of bytes (`pack`) that `Frames` reads back. The map then reads the maker's file and no mzML is written for it.

use crate::ccs::Curve;
use crate::error::{Error, Result};
use crate::idxread::Scan;
use crate::mzmlwrite::{unit_of, Column, Frame};
use crate::readers::{Field, Reader};
use crate::source::{with_row, Scansioni, SpectrumPoints};
use crate::transport::encode_frame;

/// The first byte of a packed scan whose points have a mobility of their own, else 0.
const OWN: u8 = 1;

/// Scan `k` of sample `c` in the form its extras have in the transport (`encode_frame`: no code of its own in a readers module), then the CCS calibration
/// of the run if it has one; the mobilities of a scan without a frame are zeros that nothing reads.
pub fn pack(l: &mut dyn Reader, c: usize, k: usize) -> Result<Vec<u8>> {
    let s = crate::mzidx_reader::spettro(&mut *l, c, k)?;
    let frame = l.scan_extra(c, k, &s).frame.filter(|f| !f.mz.is_empty());
    let own = if frame.is_some() { OWN } else { 0 };
    let f = frame.unwrap_or_else(|| Frame {
        mobility: Column::F32(vec![0.0; s.mz.len()]),
        intensity: s.wide.map_or(Column::F32(s.intensity), Column::F64),
        mz: s.mz,
        array: 0,
        curve: None,
    });
    let mut b = encode_frame(own, &f);
    if let Some(c) = f.curve {
        b.extend_from_slice(&c.to_bytes());
    }
    Ok(b)
}

/// The next `n` numbers of `b`, 32-bit when `width` is 4 and 64-bit otherwise, as 64-bit ones.
#[inline(never)]
fn column(b: &mut &[u8], n: usize, width: u8) -> Option<Vec<f64>> {
    let width = if width == 4 { 4 } else { 8 };
    let (head, rest) = b.split_at_checked(n.checked_mul(width)?)?;
    *b = rest;
    let wide = |w: &[u8]| match *w {
        [a, b, c, d] => f64::from(f32::from_le_bytes([a, b, c, d])),
        _ => w.try_into().map_or(0.0, f64::from_le_bytes),
    };
    Some(head.chunks_exact(width).map(wide).collect())
}

/// The points of a block of `pack`, all as 64-bit numbers: a decoder of its own, small, because the module that reads it is near its size cap.
fn points(b: &[u8]) -> Option<SpectrumPoints> {
    let (&[own, n0, n1, n2, n3], mut b) = b.split_first_chunk()?;
    let n = u32::from_le_bytes([n0, n1, n2, n3]) as usize;
    let mz = column(&mut b, n, 8)?;
    let (&[array, width], mut b) = b.split_first_chunk()?;
    let y = column(&mut b, n, width)?;
    let (&[width], mut b) = b.split_first_chunk()?;
    let mut mob = column(&mut b, n, width)?;
    if own != OWN {
        mob.clear();
    }
    Some(SpectrumPoints {
        mz,
        y,
        mob,
        unit: unit_of(array),
        curve: Curve::of_bytes(b),
    })
}

/// The scans of a sample through `get`, which gives scan `k` packed; for the routes of the mobility only.
pub struct Frames<F>(pub F);

fn unread<T>() -> Result<T> {
    Err(Error::new("err.route.unavailable"))
}

impl<F: FnMut(usize) -> Option<Vec<u8>>> Scansioni for Frames<F> {
    fn mobility_points(&mut self, sc: &Scan) -> Result<Option<SpectrumPoints>> {
        let block = sc.k.and_then(&mut self.0);
        match block.as_deref().and_then(points) {
            Some(p) => Ok(with_row(p, sc)),
            None => Err(Error::new("err.module.reply").with("detail", "frame")),
        }
    }

    fn spettro(&mut self, _sc: &Scan) -> Result<(Vec<f64>, Vec<f64>)> {
        unread()
    }

    fn scan_header(&mut self, _sc: &Scan) -> Result<Vec<Field>> {
        unread()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_packed_scan_is_read_back_with_its_unit_or_the_mobility_of_its_row() {
        let row = Scan {
            k: Some(7),
            mob: 0.75,
            mob_unit: 1,
            ..Scan::default()
        };
        let points = |first: u8, f: Frame| {
            let mut frames = Frames(|k| {
                assert_eq!(k, 7);
                Some(encode_frame(first, &f))
            });
            frames
                .mobility_points(&row)
                .expect("the scan is read")
                .expect("it has a mobility")
        };
        let frame = || Frame {
            mz: vec![100.5, 200.5],
            intensity: vec![7.0, 8.0].into(),
            mobility: vec![12.5, 13.5].into(),
            array: 1,
            curve: None,
        };
        // each point with its own
        let own = points(OWN, frame());
        assert_eq!((own.mz, own.y), (vec![100.5, 200.5], vec![7.0, 8.0]));
        assert_eq!((own.mob, own.unit), (vec![12.5, 13.5], frame().unit()));
        let wide = Frame {
            mobility: Column::F64(vec![12.1, 13.1]),
            ..frame()
        };
        assert_eq!(points(OWN, wide).mob, vec![12.1, 13.1]);
        assert_eq!(own.curve, None);
        // the calibration of the run follows the points
        let curve = Curve {
            coefficient: 300.0,
            exponent: 0.5,
            t0: 1.5,
        };
        let mut long = encode_frame(OWN, &frame());
        long.extend(curve.to_bytes());
        let p = Frames(|_| Some(long.clone())).mobility_points(&row);
        let p = p.expect("the scan is read").expect("it has a mobility");
        assert_eq!((p.mob, p.curve), (vec![12.5, 13.5], Some(curve)));
        // the scan has one
        let one = points(0, frame());
        assert_eq!((one.mz, one.y), (vec![100.5, 200.5], vec![7.0, 8.0]));
        assert_eq!((one.mob, one.unit), (vec![0.75], "k0"));
        // a block cut short is an error
        let mut cut = encode_frame(OWN, &frame());
        cut.truncate(20);
        let mut short = Frames(|_| Some(cut.clone()));
        assert!(short.mobility_points(&row).is_err());
        // a row without a scan of the file
        let mut none = Frames(|_| None);
        assert!(none.mobility_points(&Scan::default()).is_err());
    }
}
