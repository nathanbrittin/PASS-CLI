//! The scans of a SIR or MRM function: one value per channel, no m/z. Two widths, told by the IDX like the scanning records: 4 bytes (22-bit mantissa, 10-bit exponent: `m * 2^(e-21)`,
//! exact against the TIC of the index) and 2 bytes (13-bit mantissa, 3-bit exponent in base 4: `m * 4^e`, within its quantisation).

use super::folder::damage;
use mzlab_core::error::Result;

/// The `n` channel values of a scan of `b`, whose records are `width` bytes wide.
pub(super) fn values(b: &[u8], width: u64, n: usize) -> Result<Vec<f64>> {
    let w = usize::try_from(width).map_err(|_| damage("channel width"))?;
    if !(w == 2 || w == 4) || b.len() < n.saturating_mul(w) {
        return Err(damage("channel record width"));
    }
    Ok(b.chunks_exact(w)
        .take(n)
        .map(|r| {
            if w == 4 {
                let v = u32::from_le_bytes([r[0], r[1], r[2], r[3]]);
                f64::from(v & 0x003F_FFFF) * 2f64.powi((v >> 22) as i32 - 21)
            } else {
                let v = u16::from_le_bytes([r[0], r[1]]);
                f64::from(v >> 3) * 4f64.powi(i32::from(v & 7))
            }
        })
        .collect())
}

/// Above the largest count a channel holds (a 4-byte record can spell values up to 2^1024; the files seen stay below 2^30).
const COUNTS_MAX: f64 = 1e13;
/// How far the sum of the channels may lie from the TIC of the index, as a part of the larger: exact in the 4-byte records, up to 1.4% in the 2-byte ones.
const TIC_PART: f64 = 0.05;
/// The same in counts, for the scans with next to no signal: the values of the 2-byte records are rounded.
const TIC_COUNTS: f64 = 4.0;

/// Which scans (channel values, TIC of the index) are damaged: a value no detector gives, or a sum that is not the TIC the index holds for the scan. The
/// second test counts only when most scans of the function pass it, so a function whose TIC means something else is read as it is.
pub(super) fn damaged(scans: &[(Vec<f64>, f32)]) -> Vec<bool> {
    let absurd = |v: &[f64]| v.iter().any(|x| *x > COUNTS_MAX);
    let sums: Vec<_> = scans.iter().map(|(v, t)| (v.iter().sum(), *t)).collect();
    scans
        .iter()
        .zip(off_tic(&sums, TIC_PART))
        .map(|((v, _), off)| absurd(v) || off)
        .collect()
}

/// Which scans (sum of the intensities, TIC of the index) do not add up to their TIC within `part` of it: none when half of them or more do not, because
/// the TIC of that function is then something else. The scans of zeros with a TIC (a part of the DAT that a stopped download left blank) have no vote:
/// they may be most of the function.
pub(super) fn off_tic(scans: &[(f64, f32)], part: f64) -> Vec<bool> {
    // a count is never rounded to 0; the low bytes of the last record written spell far less than one
    let blank = |sum: f64| sum < 0.5;
    let off = |&(sum, tic): &(f64, f32)| {
        let tic = f64::from(tic);
        let d = (sum - tic).abs();
        let blank = blank(sum) && tic >= 1.0;
        !d.is_finite() || blank || (d > TIC_COUNTS && d > part * sum.max(tic))
    };
    let fail: Vec<bool> = scans.iter().map(off).collect();
    let vote = || {
        scans
            .iter()
            .zip(&fail)
            .filter(|(s, f)| !(**f && blank(s.0)))
    };
    let trust = vote().next().is_none() || 2 * vote().filter(|x| *x.1).count() < vote().count();
    fail.into_iter().map(|f| trust && f).collect()
}

#[cfg(test)]
mod tests {
    use super::damaged;

    #[test]
    fn a_scan_whose_channels_do_not_add_up_to_its_tic_is_damaged() {
        let good = |k: f64| (vec![1000.0 + k, 500.0], 1500.0 + k as f32);
        let mut v = vec![
            good(1.0),
            good(2.0),
            good(3.0),
            (vec![90_000.0, 500.0], 1504.0),
        ];
        assert_eq!(damaged(&v), [false, false, false, true]);
        // the quantisation of the 2-byte records, and a scan with no signal
        v[3] = (vec![1010.0, 500.0], 1500.0);
        v[0] = (vec![1.0, 0.0], 0.0);
        assert_eq!(damaged(&v), [false; 4]);
        // a TIC that is never the sum says nothing about one scan; a value no detector gives does
        let odd = vec![(vec![5000.0], 9.0), (vec![7000.0], 9.0), (vec![1e40], 9.0)];
        assert_eq!(damaged(&odd), [false, false, true]);
    }

    #[test]
    fn scans_of_zeros_with_a_tic_are_damaged_even_when_they_are_most() {
        let (good, blank) = ((vec![1000.0, 500.0], 1500.0), (vec![0.0, 0.0], 1500.0));
        let still = (vec![0.0, 0.0], 0.0);
        let v = [good, still, blank.clone(), blank.clone(), blank.clone()];
        assert_eq!(damaged(&v), [false, false, true, true, true]);
        assert_eq!(damaged(&[blank.clone(), blank.clone()]), [true, true]);
        // where the TIC is never the sum, a zero is a zero
        let odd = (vec![5000.0], 90.0);
        let v = [odd.clone(), odd.clone(), odd, blank];
        assert_eq!(damaged(&v), [false; 4]);
    }
}
