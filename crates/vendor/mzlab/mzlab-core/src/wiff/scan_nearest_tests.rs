//! Scan blocks of a version no real file verified: read with the nearest layout only when their ranges and bytes bear it out.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use super::read_scan;

/// A scan block of `v` ranges (the first `[50, 5000, 0.1, 2]`, each next one starting 100 higher) whose stream holds two points of count 1.
fn block(v: u32, ranges_ok: bool) -> Vec<u8> {
    let mut b = vec![0u8; 44];
    b.extend([0xfe, 0xff, 0xff, 0xff]);
    b.extend(v.to_le_bytes());
    for k in 0..v {
        let r = if ranges_ok {
            [50.0 + 100.0 * f64::from(k), 5000.0, 0.1, 2.0]
        } else {
            [f64::NAN; 4]
        };
        r.iter().for_each(|x| b.extend(x.to_le_bytes()));
    }
    b.extend(2u32.to_le_bytes());
    b.extend([0x11, 0, 0, 0]);
    b
}

#[test]
fn a_block_of_an_unverified_version_is_read_with_the_nearest_layout_when_it_bears_out() {
    for v in [3, 4, 6, 8] {
        let mut b = block(v, true);
        let n = b.len() as u64;
        let p = read_scan(&mut b, n, 44, n).unwrap().expect("a scan");
        assert_eq!((p.version, p.mz.len()), (v as usize, 2));
        assert!(
            (p.mz[1] - 50.1).abs() < 1e-9 && p.intensity == [2.0, 2.0],
            "{:?}",
            p.intensity
        );
    }
}

#[test]
fn a_block_of_an_unverified_version_with_implausible_ranges_or_beyond_the_limit_is_refused() {
    for (v, ok) in [(4, false), (9, true), (0, true)] {
        let mut b = block(v, ok);
        let n = b.len() as u64;
        let e = read_scan(&mut b, n, 44, n).err().expect("refused");
        assert_eq!(e.key, "err.file.wiff");
    }
    // a head of two ranges relabelled version 4 reads its points as ranges: the old refusal
    let mut b = block(2, true);
    b[48] = 4;
    let n = b.len() as u64;
    assert!(read_scan(&mut b, n, 44, n).is_err());
}
