//! The points of one scan: its `Intensities` are LZF-compressed 32-bit numbers, one per bin of the flight time; a negative one skips as many bins.

use super::broken;
use crate::tof_frames::Point;
use mzlab_core::error::Result;
use mzlab_core::readers::Limits;

/// The LZF decompression: a control byte under 32 announces that many literals plus one; any other a copy of what is already written.
fn lzf(b: &[u8], limits: &Limits) -> Result<Vec<u8>> {
    let cut = || broken("the intensities of a scan end before their end");
    let mut out = Vec::with_capacity(b.len() * 2);
    let mut at = 0;
    while at < b.len() {
        let control = usize::from(b[at]);
        at += 1;
        if control < 32 {
            let end = at + control + 1;
            out.extend_from_slice(b.get(at..end).ok_or_else(cut)?);
            at = end;
        } else {
            let mut len = (control >> 5) + 2;
            if len == 9 {
                len += usize::from(*b.get(at).ok_or_else(cut)?);
                at += 1;
            }
            let low = usize::from(*b.get(at).ok_or_else(cut)?);
            at += 1;
            let back = ((control & 31) << 8) + low + 1;
            let from = out.len().checked_sub(back).ok_or_else(cut)?;
            // the copy may run over what it writes
            for i in from..from + len {
                out.push(out[i]);
            }
        }
        limits.fits(out.len() as u64)?;
    }
    Ok(out)
}

/// The points of scan `scan` with counts above zero, added to `out` in the order of the bins.
pub fn decode(b: &[u8], scan: u32, limits: &Limits, out: &mut Vec<Point>) -> Result<()> {
    let b = lzf(b, limits)?;
    if b.len() % 4 != 0 {
        return Err(broken("the intensities of a scan are not whole numbers"));
    }
    let mut bin = 0u32;
    for v in b.chunks_exact(4) {
        let v = i32::from_le_bytes([v[0], v[1], v[2], v[3]]);
        let step = if v < 0 { v.unsigned_abs() } else { 1 };
        if v > 0 {
            out.push((bin, scan, v));
        }
        bin = bin
            .checked_add(step)
            .ok_or_else(|| broken("a scan has too many bins"))?;
    }
    limits.fits(out.len() as u64 * size_of::<Point>() as u64)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn bytes(v: &[i32]) -> Vec<u8> {
        v.iter().flat_map(|x| x.to_le_bytes()).collect()
    }

    #[test]
    fn literals_and_copies_that_run_over_themselves() {
        let l = Limits::sito();
        assert_eq!(lzf(&[2, 7, 8, 9], &l).unwrap(), [7, 8, 9]);
        // one literal, then a copy of 5 bytes from one byte back
        assert_eq!(lzf(&[0, 7, 3 << 5, 0], &l).unwrap(), [7; 6]);
        // the long copy: 9 + 4 bytes
        assert_eq!(lzf(&[0, 7, 7 << 5, 4, 0], &l).unwrap(), [7; 14]);
        for cut in [
            &[2, 7, 8][..],
            &[0, 7, 3 << 5],
            &[0, 7, 7 << 5, 4],
            &[1 << 5, 0],
        ] {
            assert!(lzf(cut, &l).is_err(), "{cut:?}");
        }
    }

    #[test]
    fn a_negative_number_skips_bins_and_a_zero_is_an_empty_one() {
        let mut b = vec![19];
        b.extend(bytes(&[-10, 5, 0, 6, -3]));
        let mut out = Vec::new();
        decode(&b, 4, &Limits::sito(), &mut out).unwrap();
        assert_eq!(out, [(10, 4, 5), (12, 4, 6)]);
    }
}
