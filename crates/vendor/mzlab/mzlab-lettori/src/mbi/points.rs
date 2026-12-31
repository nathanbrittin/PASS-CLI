//! The counts of one frame. Each scan of the drift time keeps only the stretches of the flight time that hold ions: `data-positions` has the first sample of every
//! stretch and the one after its last, `data-counts` the counts of all of them in a row; `index-positions` and `index-counts` say where each scan begins in the two,
//! and `at-tic` what the counts of the scan add up to.

use super::frames::whole;
use super::{broken, own};
use crate::hdf5::File;
use crate::tof_frames::Point;
use mzlab_core::error::Result;
use mzlab_core::readers::Limits;

/// The points of the frame whose counts are in the group at `addr`: those above or below zero.
pub fn read(file: &mut File, addr: u64, limits: &Limits) -> Result<Vec<Point>> {
    let members = file.members(addr).map_err(own)?;
    let mut of = |name: &str| -> Result<Vec<i64>> {
        let at = members.iter().find(|m| m.0 == name);
        let at = at
            .ok_or_else(|| broken(format!("a frame without {name}")))?
            .1;
        let mut d = file.dataset_at(at, name).map_err(own)?;
        whole(file, &mut d)
    };
    let (gates, counts) = (of("index-positions")?, of("index-counts")?);
    let (stretches, values, sums) = (of("data-positions")?, of("data-counts")?, of("at-tic")?);
    limits.fits(values.len() as u64 * size_of::<Point>() as u64)?;
    decode(&gates, &counts, &stretches, &values, &sums)
}

fn decode(
    gates: &[i64],
    counts: &[i64],
    stretches: &[i64],
    values: &[i64],
    sums: &[i64],
) -> Result<Vec<Point>> {
    if gates.len() != counts.len()
        || gates.len() != sums.len()
        || !stretches.len().is_multiple_of(2)
    {
        return Err(broken("the parts of a frame do not match"));
    }
    let astray = || broken("a scan does not say where its counts are");
    let last = stretches.len() / 2;
    let mut out = Vec::with_capacity(values.len());
    for (scan, (&from, &sum)) in gates.iter().zip(sums).enumerate() {
        let to = gates
            .get(scan + 1)
            .map_or(Ok(last), |g| usize::try_from(*g));
        let range = (usize::try_from(from), to);
        let (Ok(from), Ok(to)) = range else {
            return Err(astray());
        };
        let own = stretches
            .get(2 * from..2 * to.max(from))
            .ok_or_else(astray)?;
        // a scan with no ions may leave its place unsaid
        let mut at = usize::try_from(counts[scan]).unwrap_or(0);
        let mut got = 0i64;
        for g in own.chunks_exact(2) {
            let (a, b) = (u32::try_from(g[0]), u32::try_from(g[1]));
            let (Ok(a), Ok(b)) = (a, b) else {
                return Err(astray());
            };
            let n = b.checked_sub(a).ok_or_else(astray)? as usize;
            let y = at.checked_add(n).and_then(|end| values.get(at..end));
            for (bin, &y) in (a..b).zip(y.ok_or_else(astray)?) {
                let y = i32::try_from(y).map_err(|_| broken("a count out of range"))?;
                got += i64::from(y);
                if y != 0 {
                    out.push((bin, scan as u32, y));
                }
            }
            at += n;
        }
        // the file repeats the sum of a scan: other counts are of a damaged part
        if got != sum {
            return Err(broken(format!(
                "a scan of {got} counts, its total says {sum}"
            )));
        }
        if out.len() > values.len() {
            return Err(astray());
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn each_scan_takes_its_stretches_and_its_counts() {
        // three scans, the second without ions
        let (gates, counts) = ([0, 2, 2], [0, 5, 5]);
        let stretches = [10, 13, 20, 22, 11, 12];
        let values = [1, 0, 3, 4, 5, 6];
        let read = |sums: &[i64]| decode(&gates, &counts, &stretches, &values, sums);
        let want = [(10, 0, 1), (12, 0, 3), (20, 0, 4), (21, 0, 5), (11, 2, 6)];
        assert_eq!(read(&[13, 0, 6]).unwrap(), want);
        assert!(read(&[13, 0, 7]).is_err(), "another total");
        assert!(read(&[13, 0]).is_err(), "a total less");
        assert!(decode(&gates, &counts, &stretches, &values[..5], &[13, 0, 6]).is_err());
        assert!(decode(&gates, &counts, &[13, 10], &values, &[13, 0, 6]).is_err());
        assert!(decode(&[0, 9, 2], &counts, &stretches, &values, &[13, 0, 6]).is_err());
        assert!(decode(&[-1, 2, 2], &counts, &stretches, &values, &[13, 0, 6]).is_err());
    }
}
