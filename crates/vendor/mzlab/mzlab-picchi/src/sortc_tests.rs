//! Tests of the sibling module (loaded with `#[path]`, so they see its private items).

use super::*;

#[test]
fn sorts_like_the_standard_stable_sort() {
    let mut seed = 7u64;
    let mut r = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        (seed >> 33) as u32
    };
    for n in [0usize, 1, 2, 15, 16, 17, 31, 32, 33, 100, 1000, 5000] {
        let a: Vec<(u32, u32)> = (0..n).map(|i| (r() % 20, i as u32)).collect();
        let (mut x, mut y) = (a.clone(), a.clone());
        by(&mut x, |p, q| p.0.cmp(&q.0));
        y.sort_by_key(|p| p.0);
        assert_eq!(x, y, "n = {n}");
        let (mut z, mut w) = (a.clone(), a.clone());
        by_key(&mut z, |p| p.1 % 7);
        w.sort_by_key(|p| p.1 % 7);
        assert_eq!(z, w);
        let mut s: Vec<String> = a.iter().map(|p| format!("{}-{}", p.0, p.1)).collect();
        let mut t = s.clone();
        any_by(&mut s, |p, q| p.len().cmp(&q.len()));
        t.sort_by_key(|p| p.len());
        assert_eq!(s, t);
    }
}

#[test]
fn any_by_is_stable_on_many_sequences_with_ties() {
    let mut seed = 5u64;
    let mut r = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        (seed >> 33) as u32
    };
    for round in 0..10_000u32 {
        let n = (r() % 40) as usize;
        let a: Vec<(u32, String)> = (0..n)
            .map(|i| (r() % (1 + round % 6), format!("v{i}")))
            .collect();
        let (mut x, mut y) = (a.clone(), a);
        any_by(&mut x, |p, q| p.0.cmp(&q.0));
        y.sort_by_key(|p| p.0);
        assert_eq!(x, y, "round {round}");
    }
}

#[test]
fn slice_sorts_like_the_standard_stable_sort() {
    let mut seed = 99u64;
    let mut r = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        (seed >> 33) as u32
    };
    for round in 0..1000 {
        let n = (r() % 70) as usize;
        let a: Vec<(u32, usize)> = (0..n).map(|i| (r() % (3 + round % 9), i)).collect();
        let (mut x, mut y) = (a.clone(), a.clone());
        slice_by(&mut x, |p, q| p.0.cmp(&q.0));
        y.sort_by_key(|p| p.0);
        assert_eq!(x, y, "round {round}");
        let (mut z, mut w) = (a.clone(), a.clone());
        slice_by_key(&mut z, |p| std::cmp::Reverse(p.0));
        w.sort_by_key(|p| std::cmp::Reverse(p.0));
        assert_eq!(z, w);
        let mut s: Vec<String> = a.iter().map(|p| format!("{}", p.0)).collect();
        let mut u = s.clone();
        slice_ord(&mut s);
        u.sort();
        assert_eq!(s, u);
    }
}

#[test]
fn one_nan_no_longer_leaves_the_numbers_unsorted() {
    let mut old = [1.0, f64::NAN, 3.0, 2.0];
    by(&mut old, |a, b| b.partial_cmp(a).unwrap_or(Ordering::Equal));
    assert_eq!(old[0], 1.0, "the comparator this replaces: 3 is not first");
    let mut v = [1.0, f64::NAN, 3.0, 2.0, f64::NAN, 0.0, -0.0];
    by(&mut v, |a, b| desc_nan_last(*a, *b));
    assert_eq!(
        v[..5].iter().map(|x| x.to_bits()).collect::<Vec<_>>(),
        [3.0f64, 2.0, 1.0, 0.0, -0.0].map(f64::to_bits)
    );
    assert!(v[5].is_nan() && v[6].is_nan());
    by(&mut v, |a, b| asc_nan_last(*a, *b));
    assert_eq!(
        v[..5].iter().map(|x| x.to_bits()).collect::<Vec<_>>(),
        [0.0f64, -0.0, 1.0, 2.0, 3.0].map(f64::to_bits)
    );
    assert!(v[5].is_nan() && v[6].is_nan());
}

#[test]
fn nth_on_total_keys_is_what_a_total_cmp_sort_places() {
    let mut seed = 3u64;
    let mut r = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        (seed >> 33) as u32
    };
    let odd = [
        0.0,
        -0.0,
        f64::NAN,
        -f64::NAN,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::MIN_POSITIVE,
        -5e-324,
    ];
    for n in [1usize, 2, 3, 16, 17, 100, 2401] {
        for spread in [1u32, 4, 1000] {
            let v: Vec<f64> = (0..n)
                .map(|_| match r() % 9 {
                    0 => odd[(r() % 8) as usize],
                    _ => (f64::from(r() % spread) - f64::from(spread / 2)) * 0.25,
                })
                .collect();
            let mut sorted = v.clone();
            by(&mut sorted, |a, b| a.total_cmp(b));
            for k in [0, n / 2, n - 1] {
                let mut keys: Vec<i64> = v.iter().map(|&x| total_key(x)).collect();
                let got = from_total_key(nth(&mut keys, k));
                assert_eq!(
                    got.to_bits(),
                    sorted[k].to_bits(),
                    "n {n} spread {spread} k {k}"
                );
            }
        }
    }
    for x in odd {
        assert_eq!(from_total_key(total_key(x)).to_bits(), x.to_bits());
    }
}

/// Slices that a selection with the middle element as pivot reads again and again: the time on the bell of a peak grew with the square of its length.
#[test]
fn nth_on_smooth_signals_is_what_a_sort_places() {
    let n = 200_000usize;
    let shapes: [&dyn Fn(usize) -> usize; 7] = [
        &|i| i,
        &|i| n - i,
        &|i| i.min(n - i),
        &|i| i.max(n - i),
        &|i| i % 17,
        &|_| 3,
        &|i| if i % 2 == 0 { i } else { n - i },
    ];
    for (s, f) in shapes.iter().enumerate() {
        let v: Vec<f64> = (0..n).map(|i| f(i) as f64).collect();
        let mut sorted = v.clone();
        by(&mut sorted, |a, b| a.total_cmp(b));
        for k in [0, 1, n / 3, n / 2, n - 1] {
            let mut w = v.clone();
            assert_eq!(nth(&mut w, k), sorted[k], "shape {s} k {k}");
            assert!(w[..k].iter().all(|x| *x <= w[k]) && w[k..].iter().all(|x| *x >= w[k]));
        }
    }
}

#[test]
fn by_first_is_the_stable_sort_of_std() {
    let points: Vec<(f64, f64)> = (0..500)
        .map(|k| (f64::from((k * 7919) % 97), f64::from(k)))
        .chain([(f64::NAN, 1.0), (-0.0, 2.0), (0.0, 3.0)])
        .collect();
    let mut want = points.clone();
    #[allow(clippy::disallowed_methods)]
    want.sort_by(|a, b| a.0.total_cmp(&b.0));
    let bits = |v: &[(f64, f64)]| {
        v.iter()
            .map(|p| (p.0.to_bits(), p.1.to_bits()))
            .collect::<Vec<_>>()
    };
    let mut got = points;
    by_first(&mut got);
    assert_eq!(bits(&got), bits(&want));
    by_first(&mut got);
    assert_eq!(bits(&got), bits(&want));
}
