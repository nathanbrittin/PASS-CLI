//! The spectral entropy similarity and its peak pairing.
#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation
)]
/// `matches` as the plain double loop over every (i, j).
fn reference(a: &[f64], ai: &[f64], b: &[f64], bi: &[f64], tol: f64) -> Vec<(usize, usize)> {
    let mut c: Vec<(usize, usize, f64)> = Vec::new();
    for i in 0..a.len() {
        for j in 0..b.len() {
            if (a[i] - b[j]).abs() <= tol {
                c.push((i, j, ai[i] * bi[j]));
            }
        }
    }
    crate::sortc::by(&mut c, |x, y| {
        y.2.partial_cmp(&x.2)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then(x.0.cmp(&y.0))
            .then(x.1.cmp(&y.1))
    });
    let (mut ua, mut ub) = (vec![false; a.len()], vec![false; b.len()]);
    let mut out = Vec::new();
    for (i, j, _) in c {
        if !ua[i] && !ub[j] {
            ua[i] = true;
            ub[j] = true;
            out.push((i, j));
        }
    }
    out
}

#[test]
fn the_sorted_search_finds_the_pairs_of_the_double_loop() {
    let mut seed = 7u64;
    let mut r = || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        (seed % 20_000) as f64 / 100.0
    };
    let it = |v: &[f64]| {
        (0..v.len())
            .map(|k| ((k * 7) % 5) as f64 + 1.0)
            .collect::<Vec<_>>()
    };
    for n in [0usize, 1, 5, 60, 300] {
        let mut a: Vec<f64> = (0..n).map(|_| 50.0 + r()).collect();
        let mut b: Vec<f64> = (0..n + 3).map(|_| 50.0 + r()).collect();
        b.extend_from_slice(&a[..n / 2]);
        a.sort_by(f64::total_cmp);
        let unsorted = b.clone();
        b.sort_by(f64::total_cmp);
        for tol in [0.0, 0.01, 0.5, 3.0] {
            for bb in [&b, &unsorted] {
                let (ai, bi) = (it(&a), it(bb));
                assert_eq!(
                    super::matches(&a, &ai, bb, &bi, tol),
                    reference(&a, &ai, bb, &bi, tol),
                    "n={n} tol={tol}"
                );
            }
        }
    }
}

// The site's wasm takes `ln` and `pow` from libm, a native build from the system library, and the two differ in the last bit on
// some values: the entropy, and so the similarity in the site and the app, is the same only if it uses libm everywhere.
#[test]
fn entropy_gives_the_bits_of_libm_on_every_face() {
    for n in 1..2000u32 {
        let p: Vec<f64> = (1..=7)
            .map(|k| f64::from(n * 37 % 1013 + k * 101) / 9973.0)
            .collect();
        let want = -p.iter().map(|&v| v * libm::log(v)).sum::<f64>();
        assert_eq!(
            super::entropy(&p).to_bits(),
            want.to_bits(),
            "entropy of {p:?}"
        );
    }
}

/// A spectrum with no intensity shares nothing: similarity 0 (the formula alone gives 1 - ln 2 / ln 4 = 0.5), as in ms_entropy.
#[test]
fn an_empty_spectrum_has_similarity_zero() {
    let (mz, it) = (vec![100.0, 150.0, 200.0], vec![10.0, 50.0, 100.0]);
    for (emz, eit) in [(vec![], vec![]), (vec![120.0, 180.0], vec![0.0, 0.0])] {
        assert_eq!(super::entropy_similarity(&mz, &it, &emz, &eit, 0.02), 0.0);
        assert_eq!(super::entropy_similarity(&emz, &eit, &mz, &it, 0.02), 0.0);
    }
    assert_eq!(super::entropy_similarity(&[], &[], &[], &[], 0.02), 0.0);
}

#[test]
fn disjoint_spectra_have_exact_entropy_similarity_zero() {
    for (b_mz, b_it) in [
        (vec![150.0], vec![1.0]),
        (vec![150.0, 200.0], vec![1.0, 1.0]),
        (vec![150.0, 200.0, 250.0], vec![1.0, 2.0, 3.0]),
    ] {
        let s = super::entropy_similarity(&[100.0], &[1.0], &b_mz, &b_it, 0.02);
        assert_eq!(s.to_bits(), 0.0_f64.to_bits(), "got {s:e} for {b_it:?}");
    }
    let zero_pair = super::entropy_similarity(
        &[100.0, 150.0],
        &[1.0, 0.0],
        &[150.0, 200.0],
        &[1.0, 1.0],
        0.02,
    );
    assert_eq!(zero_pair.to_bits(), 0.0_f64.to_bits());
    // Weak true matches stay strictly positive in both operand orders without any hidden epsilon.
    for (a_mz, a_it, b_mz, b_it) in [
        (vec![100.1], vec![1.0], vec![100.1, 260.5], vec![1.0, 1.0e6]),
        (
            vec![100.1, 140.2],
            vec![1.0, 1.0e24],
            vec![100.1, 260.5],
            vec![1.0, 1.0e24],
        ),
    ] {
        let ab = super::entropy_similarity(&a_mz, &a_it, &b_mz, &b_it, 0.02);
        let ba = super::entropy_similarity(&b_mz, &b_it, &a_mz, &a_it, 0.02);
        assert!(ab > 0.0, "expected positive weak match, got {ab:e}");
        assert_eq!(ab.to_bits(), ba.to_bits());
    }
}
