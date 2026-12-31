//! The runs of `runs.rs` and `mzidx_spill::Parts` against the same peaks taken one at a time: ordered, shuffled, on the edges of the buckets and out of the axis.
#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation
)]
use super::*;
use crate::mzidx::{Sect, NB};
use crate::mzidx_spill::read_parts;

/// Invented scans: some ordered, some not, dense and sparse, with the values around the edge of a bucket that `f32` rounds up.
fn scans() -> Vec<Spectrum> {
    let mut x = 88_172_645_463_325_252u64;
    let mut next = move || {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        x
    };
    let odd = [
        f64::NAN,
        -1.0,
        -0.0,
        0.0,
        f64::INFINITY,
        f64::NEG_INFINITY,
        1e300,
        9999.0,
        9_999.999_999,
        10_000.0,
        0.999_999_999,
    ];
    let mut of = |k: usize| {
        let n = [0, 1, 7, 900, 6000][k % 5];
        let mut mz: Vec<f64> = (0..n)
            .map(|_| match next() % 8 {
                0 => (next() % 1200) as f64,
                1 => (next() % 1200 + 1) as f64 - 1e-9,
                2 => (next() % 1200 + 1) as f64 - 1.0 / 1024.0,
                _ => (next() % 1_200_000_000) as f64 / 1e6,
            })
            .collect();
        if !k.is_multiple_of(3) {
            mz.sort_by(f64::total_cmp);
        }
        if k % 4 == 1 {
            mz.extend(odd);
        }
        let intensity = mz.iter().map(|_| (next() % 5000) as f32).collect();
        Spectrum {
            mz,
            intensity,
            ..Spectrum::default()
        }
    };
    let mut v: Vec<Spectrum> = (0..40).map(&mut of).collect();
    // a run longer than one buffer of the scratch file
    v.push(Spectrum {
        mz: (0..20_000)
            .map(|j| 500.0 + f64::from(j) / 20_000.0)
            .collect(),
        intensity: (0..20_000).map(|j| j as f32).collect(),
        ..Spectrum::default()
    });
    v.push(v[4].clone());
    v
}

fn bits(p: (f64, f64, u32)) -> (u64, u64, u32) {
    (p.0.to_bits(), p.1.to_bits(), p.2)
}

#[test]
fn the_buckets_are_counted_as_one_peak_at_a_time() {
    for s in scans() {
        let (mut a, mut a32) = (vec![0u32; NB], vec![0u32; NB]);
        tally(&s.mz, &mut a, &mut a32);
        let (mut b, mut b32) = (vec![0u32; NB], vec![0u32; NB]);
        for &mz in &s.mz {
            b[bucket(mz)] += 1;
            b32[bucket(f64::from(mz as f32))] += 1;
        }
        assert!(a == b && a32 == b32);
    }
}

/// Every partition gives back its peaks in the order they were written, through slots that fill in the middle of a run.
#[test]
fn the_scratch_file_gives_back_the_peaks_in_their_order() {
    let scans = scans();
    for narrow in [false, true] {
        let mut counts = vec![0u64; NB];
        for s in &scans {
            s.mz.iter().for_each(|&mz| counts[bucket(mz)] += 1);
        }
        let mut group = Group::nuovo(1, 1, narrow);
        let mut parts = Parts::new(&counts);
        let mut file = std::io::Cursor::new(Vec::new());
        let mut want: Vec<Vec<(u64, u64, u32)>> = vec![Vec::new(); NB];
        for (k, s) in scans.iter().enumerate() {
            let pos = k as u32;
            group
                .put(false, (s, pos), Some((&mut parts, &mut file)))
                .unwrap();
            for (j, &mz) in s.mz.iter().enumerate() {
                let it = s.intensity_f64(j);
                let (mz, it) = match narrow {
                    true => (f64::from(mz as f32), f64::from(it as f32)),
                    false => (mz, it),
                };
                want[bucket(mz)].push(bits((mz, it, pos)));
            }
        }
        parts.fine(&mut file).unwrap();
        let mut got: Vec<Vec<(u64, u64, u32)>> = vec![Vec::new(); NB];
        read_parts(&parts, &mut file, 0, NB, &mut |run| {
            for j in 0..run.len() {
                let (mz, it) = run.peak(j);
                got[bucket(mz)].push(bits((mz, it, run.pos)));
            }
        })
        .unwrap();
        assert!(got == want, "narrow {narrow}");
    }
}

/// A round holds the peaks of its buckets where one peak at a time puts them; the others are left out.
#[test]
fn a_round_is_filled_as_one_peak_at_a_time() {
    let scans = scans();
    let mut group = Group::nuovo(2, 1, false);
    for (k, s) in scans.iter().enumerate() {
        group.put(true, (s, k as u32), None).unwrap();
    }
    for (lo, hi) in [(0, NB), (0, 1), (150, 700), (1199, NB)] {
        let mut sec = Sec::<f64>::new(scans.len());
        sec.assorbi(&group);
        sec.begin_round(lo, hi).unwrap();
        for (k, s) in scans.iter().enumerate() {
            sec.fill(s, k as u32);
        }
        let mut want: Vec<Vec<(u64, u64, u32)>> = vec![Vec::new(); NB];
        for p in &group.kept {
            want[bucket(p.mz)].push(bits((p.mz, p.it, p.pos)));
        }
        let got: Vec<_> = sec
            .round
            .iter()
            .map(|p| bits((p.mz, p.it, p.pos)))
            .collect();
        assert!(got == want[lo..hi].concat(), "{lo}..{hi}");
    }
}
