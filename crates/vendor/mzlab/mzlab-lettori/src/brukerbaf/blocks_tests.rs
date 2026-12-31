use super::*;
use crate::brukerbaf::common_baf::{
    lines as line_block, profile as profile_block, samples, Coding,
};

const ALL: [Coding; 4] = [Coding::Plain, Coding::Zlib, Coding::Classes, Coding::Golomb];

#[test]
fn every_coding_gives_the_samples_back() {
    // small and large steps, zeros, a run, a step past the widest class
    let mut y = samples(&[(300, 40), (900, 9000), (1500, 3_000_000)]);
    y[2100] = 7;
    y[2199] = 1;
    let want: Vec<f64> = y.iter().map(|&v| f64::from(v)).collect();
    for c in ALL {
        assert_eq!(
            profile(&profile_block(4, &y, c), 4, &Limits::desktop()).unwrap(),
            want,
            "{c:?}"
        );
    }
}

/// The largest step in the code and the smallest past it, up and down; one sample more or less than the count is no spectrum.
#[test]
fn a_step_too_large_for_the_code_is_a_whole_sample() {
    let y = [0, 2031, 0, 2032, 0, 5000, 5001, 100, u32::MAX / 2, 3, 3];
    let b = profile_block(4, &y, Coding::Golomb);
    assert_eq!(
        profile(&b, 4, &Limits::desktop()).unwrap(),
        y.map(f64::from)
    );
    for n in [y.len() as u32 - 1, y.len() as u32 + 1] {
        let mut other = b.clone();
        other[32..36].copy_from_slice(&n.to_le_bytes());
        assert!(profile(&other, 4, &Limits::desktop()).is_err(), "{n}");
    }
}

/// The first sample is whole, whatever its size: a noisy detector starts at hundreds of counts.
#[test]
fn a_profile_that_starts_high_is_read() {
    for first in [0, 255, 256, 1700, 70_000] {
        let y = [first, 1310, 1290];
        let b = profile_block(4, &y, Coding::Golomb);
        let got = profile(&b, 4, &Limits::desktop()).unwrap();
        assert_eq!(got, y.map(f64::from));
    }
}

#[test]
fn a_run_of_zeros_keeps_its_two_ends() {
    let y = [0.0, 0.0, 3.0, 0.0, 0.0, 0.0, 5.0, 6.0];
    assert_eq!(
        without_gaps(&y),
        (
            vec![1.0, 2.0, 3.0, 5.0, 6.0, 7.0],
            vec![0.0, 3.0, 0.0, 0.0, 5.0, 6.0]
        )
    );
    assert_eq!(without_gaps(&[0.0; 5]), Default::default());
}

#[test]
fn a_block_of_another_spectrum_is_refused() {
    let b = profile_block(4, &[0, 1, 2], Coding::Plain);
    assert!(profile(&b, 5, &Limits::desktop()).is_err());
    assert!(lines(&line_block(4, &[(1.0, 2.0)]), 5).is_err());
}

#[test]
fn a_block_cut_short_is_an_error_not_fewer_points() {
    let y = samples(&[(300, 40), (900, 9000)]);
    for c in ALL {
        let b = profile_block(1, &y, c);
        for n in [28, 40, b.len() - 1] {
            assert!(
                profile(&b[..n], 1, &Limits::desktop()).is_err(),
                "{c:?} cut at {n}"
            );
        }
    }
}

#[test]
fn a_zlib_profile_that_ends_inside_a_sample_is_an_error() {
    use std::io::Write;
    let good = profile_block(1, &[1, 2], Coding::Zlib);
    let head = u32_at(&good, 8).unwrap().max(28) as usize;
    let block = |raw: &[u8]| {
        let mut z = flate2::write::ZlibEncoder::new(Vec::new(), flate2::Compression::fast());
        z.write_all(raw).unwrap();
        let body = z.finish().unwrap();
        let mut b = good[..head].to_vec();
        b[24..28].copy_from_slice(&(body.len() as u32).to_le_bytes());
        b.extend(body);
        b
    };
    let one = 1f32.to_le_bytes();
    assert_eq!(profile(&block(&one), 1, &Limits::sito()).unwrap(), [1.0]);
    let more = [&one[..], &[1, 2, 3]].concat();
    assert!(profile(&block(&more), 1, &Limits::sito()).is_err());
}

#[test]
fn a_declared_size_past_the_limit_is_refused_before_it_is_held() {
    for c in [Coding::Classes, Coding::Golomb] {
        let mut b = profile_block(1, &[0, 3, 5], c);
        b[32..36].copy_from_slice(&u32::MAX.to_le_bytes());
        assert!(profile(&b, 1, &Limits::sito()).is_err(), "{c:?}");
    }
}

#[test]
fn lines_have_their_positions_and_intensities() {
    let points = [(10.25, 5.0f32), (99.5, 7.5)];
    let (x, y) = lines(&line_block(3, &points), 3).unwrap();
    assert_eq!((x, y), (vec![10.25, 99.5], vec![5.0, 7.5]));
    assert_eq!(lines(&line_block(3, &[]), 3).unwrap(), Default::default());
}
