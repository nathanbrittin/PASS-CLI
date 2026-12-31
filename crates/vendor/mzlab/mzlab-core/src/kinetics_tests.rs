//! `fit_decay` and `fit_consecutive` against a plain grid search (three grids for the decay, one of 500 constants for `k2`): never a worse
//! sse, and the constant beside the one of the grid. Then exact data, late series and uneven times.

use super::*;
use crate::tracestat::linspace;

fn old_best(
    ks: &[f64],
    yy: &[f64],
    shape: &dyn Fn(f64) -> Vec<f64>,
    clamp0: bool,
) -> (f64, f64, f64) {
    let rows: Vec<(f64, f64)> = ks
        .iter()
        .map(|&k| {
            let e = shape(k);
            let ee = psum(&e.iter().map(|v| v * v).collect::<Vec<_>>());
            let mut a =
                psum(&e.iter().zip(yy).map(|(a, b)| a * b).collect::<Vec<_>>()) / ee.max(1e-300);
            if clamp0 {
                a = a.max(0.0);
            }
            (a, sum_sq(yy.iter().zip(&e).map(|(y, v)| y - a * v)))
        })
        .collect();
    let i = argmin(&rows.iter().map(|r| r.1).collect::<Vec<_>>());
    (rows[i].0, ks[i], rows[i].1)
}

fn old_decay(t: &[f64], yy: &[f64]) -> (f64, f64, f64) {
    let mut ks = vec![0.0];
    ks.extend(rate_grid(t, 160));
    let shape = |k: f64| t.iter().map(|x| libm::exp(-k * x)).collect::<Vec<f64>>();
    for _ in 0..2 {
        let rows: Vec<f64> = ks
            .iter()
            .map(|&k| old_best(&[k], yy, &shape, false).2)
            .collect();
        let i = argmin(&rows);
        ks = linspace(ks[i.saturating_sub(1)], ks[(i + 1).min(ks.len() - 1)], 60);
        ks.retain(|&k| k >= 0.0);
        if ks.is_empty() {
            ks = vec![0.0];
        }
    }
    old_best(&ks, yy, &shape, false)
}

fn old_shape(t: &[f64], k1: f64, k2: f64) -> Vec<f64> {
    let d = k2 - k1;
    if d.abs() < 1e-6 * k1.max(1e-9) {
        return t.iter().map(|x| k1 * x * libm::exp(-k1 * x)).collect();
    }
    t.iter()
        .map(|x| k1 / d * (libm::exp(-k1 * x) - libm::exp(-k2 * x)))
        .collect()
}

fn ci(v: &Value, k: &str) -> Vec<f64> {
    match v.get(k) {
        Some(Value::Arr(a)) => a.iter().map(|x| x.f64().unwrap_or(f64::NAN)).collect(),
        _ => Vec::new(),
    }
}

/// Series of 1 to 20 points: falls, rises, a hump, flat and all-zero ones, repeated and unsorted times.
fn series() -> Vec<(Vec<f64>, Vec<f64>)> {
    let mut rng = Pcg64::new(7);
    let mut out = Vec::new();
    for (n, k, noise) in [
        (1, 0.1, 0.0),
        (2, 0.1, 0.0),
        (3, 0.05, 0.02),
        (6, 0.2, 0.05),
        (8, 0.0, 0.1),
        (20, 0.5, 0.01),
    ] {
        let jitter: Vec<f64> = rng
            .integers(1000, 2 * n)
            .iter()
            .map(|&v| v as f64 / 1000.0 - 0.5)
            .collect();
        let t: Vec<f64> = (0..n)
            .map(|i| [0.0, 5.0, 5.0, 15.0, 30.0, 10.0, 60.0, 45.0][i % 8] + (i / 8) as f64 * 7.0)
            .collect();
        let fall: Vec<f64> = t
            .iter()
            .zip(&jitter)
            .map(|(x, j)| libm::exp(-k * x) * (1.0 + noise * j))
            .collect();
        let hump: Vec<f64> = t
            .iter()
            .zip(&jitter[n..])
            .map(|(x, j)| x * libm::exp(-0.08 * x) * (1.0 + noise * j))
            .collect();
        let rise: Vec<f64> = fall.iter().map(|v| 1.0 - v).collect();
        out.extend([
            (t.clone(), fall),
            (t.clone(), hump),
            (t.clone(), rise),
            (t.clone(), vec![0.0; n]),
            (t, vec![3.5; n]),
        ]);
    }
    out
}

#[test]
fn the_fits_are_never_worse_than_the_grid_and_stay_beside_it() {
    let beside = |k: f64, grid: f64| (k - grid).abs() <= 0.05 * grid;
    for (t, y) in series() {
        let mut times = t.clone();
        times.sort_by(f64::total_cmp);
        times.dedup();
        let any = times.len() < 3; // many constants fit one or two times exactly
        let (_, k, sse) = old_decay(&t, &y);
        let got = fit_decay(&t, &y, 20, 3);
        let what = format!("t {t:?} y {y:?}");
        let room = 1e-20 * sum_sq(y.iter().copied());
        assert!(
            get(&got, "sse") <= sse * (1.0 + 1e-9) + room,
            "decay {what}"
        );
        assert!(
            any || beside(get(&got, "k"), k),
            "decay {} {k} {what}",
            get(&got, "k")
        );
        for k1 in [0.02, 1.5] {
            let (_, k2, sse) = old_best(&rate_grid(&t, 500), &y, &|k2| old_shape(&t, k1, k2), true);
            let (o, sse_out) = fit_consecutive(&t, &y, k1, 8, 5);
            let got = get(&o.done(), "k2");
            assert!(sse_out <= sse * (1.0 + 1e-9) + room, "k1 {k1} {what}");
            assert!(any || beside(got, k2), "k1 {k1}: {got} {k2} {what}");
        }
    }
}

fn first_order(t: &[f64], k: f64) -> Vec<f64> {
    let start = t.iter().copied().fold(f64::INFINITY, f64::min);
    t.iter()
        .map(|x| 1e5 * libm::exp(-k * (x - start)))
        .collect()
}

#[test]
fn a_known_rate_is_found_with_a_last_point_far_from_the_others() {
    let t = [0.0, 5.0, 10.0, 15.0, 30.0, 60.0, 1440.0];
    for k in [0.002, 0.03, 0.1, 0.5] {
        let f = fit_decay(&t, &first_order(&t, k), 20, 0);
        assert!(
            (get(&f, "k") / k - 1.0).abs() < 1e-3,
            "k {k}: {}",
            get(&f, "k")
        );
        assert!((get(&f, "half_life") * k / std::f64::consts::LN_2 - 1.0).abs() < 1e-3);
        let c = ci(&f, "k_ci");
        assert!(c[0] <= k * 1.001 && c[1] >= k * 0.999, "k {k}: {c:?}");
    }
    let mut y = Vec::new();
    consecutive_shape(&t, 0.1, 0.2, &mut y);
    let (o, _) = fit_consecutive(&t, &y, 0.1, 8, 0);
    assert!((get(&o.done(), "k2") / 0.2 - 1.0).abs() < 0.02);
}

#[test]
fn a_series_that_starts_late_has_the_rate_of_the_same_series_from_zero() {
    let t = [1440.0, 1445.0, 1450.0, 1460.0, 1500.0];
    let f = fit_decay(&t, &first_order(&t, 0.3), 20, 0);
    assert!((get(&f, "k") / 0.3 - 1.0).abs() < 1e-3, "{}", get(&f, "k"));
}

/// k1 = 0.6 from 1440 min: `A` at time 0 was e^864 (null in JSON) and the product, fitted on underflowed exponentials, had k2 0.028.
#[test]
fn a_late_series_counts_from_its_first_time_and_says_so() {
    let t = [1440.0, 1445.0, 1450.0, 1460.0, 1500.0];
    let f = fit_decay(&t, &first_order(&t, 0.6), 20, 0);
    assert!((get(&f, "A") / 1e5 - 1.0).abs() < 1e-3, "{}", get(&f, "A"));
    assert_eq!(get(&f, "t_zero"), 1440.0);
    let from: Vec<f64> = t.iter().map(|x| x - 1440.0).collect();
    let mut y = Vec::new();
    consecutive_shape(&from, 0.6, 0.2, &mut y);
    let (late, _) = fit_consecutive(&t, &y, 0.6, 8, 0);
    let (zero, _) = fit_consecutive(&from, &y, 0.6, 8, 0);
    let (late, zero) = (late.done(), zero.done());
    assert!((get(&late, "k2") / 0.2 - 1.0).abs() < 0.02);
    for k in ["s", "k2", "sse"] {
        assert_eq!(get(&late, k), get(&zero, k), "{k}");
    }
    assert_eq!(get(&late, "t_max"), 1440.0 + get(&zero, "t_max"));
    assert!(zero.get("t_zero").is_none());
    // a series that starts a little after 0 keeps the clock of its times
    let f = fit_decay(&[10.0, 20.0, 40.0], &[50.0, 25.0, 6.25], 8, 0);
    assert!(f.get("t_zero").is_none() && (get(&f, "A") - 100.0).abs() < 0.5);
}

/// Exact data: the interval had both bounds on one point of the grid, 3e-5 below the true rate (#6943); k2 came in steps of 2 %.
#[test]
fn exact_data_give_the_exact_constants_inside_their_intervals() {
    let t: Vec<f64> = (0..12).map(f64::from).collect();
    let inside = |v: &Value, key: &str, k: f64| {
        let ci = v.get(key).unwrap().arr();
        let (a, b) = (ci[0].f64().unwrap(), ci[1].f64().unwrap());
        assert!(a < k && k < b && b - a < 1e-6 * k, "{key} {a} {b}");
    };
    for k in [0.2, 0.0713, 1.37] {
        let y: Vec<f64> = t.iter().map(|x| 1e5 * libm::exp(-k * x)).collect();
        let v = fit_decay(&t, &y, 250, 123);
        assert!((get(&v, "k") / k - 1.0).abs() < 1e-10);
        inside(&v, "k_ci", k);
    }
    for k2 in [0.1, 0.4567, 0.2, 0.20001] {
        let mut y = Vec::new();
        consecutive_shape(&t, 0.2, k2, &mut y);
        let v = fit_consecutive(&t, &y, 0.2, 250, 123).0.done();
        assert!(
            (get(&v, "k2") / k2 - 1.0).abs() < 1e-9,
            "{k2} {}",
            get(&v, "k2")
        );
        inside(&v, "k2_ci", k2);
    }
}

#[test]
fn the_rows_of_the_grid_have_the_bits_of_one_row_at_a_time() {
    for n in [1, 2, 5, 7, 8, 9, 13, 16, 23, 128, 129, 150] {
        let t: Vec<f64> = (0..n).map(|i| (i / 2) as f64 * 3.7).collect();
        let y: Vec<f64> = t
            .iter()
            .enumerate()
            .map(|(i, x)| 1e5 * libm::exp(-0.03 * x) * (0.9 + 0.01 * (i * 7 % 23) as f64) - 2e4)
            .collect();
        let grid = decay_grid(&t);
        for clamp0 in [false, true] {
            let (mut wk, mut e, mut w) = (Work::default(), Vec::new(), Vec::new());
            grid.rows(&y, clamp0, &mut wk);
            assert_eq!(
                (wk.scale.len(), wk.sse.len()),
                (grid.ks.len(), grid.ks.len())
            );
            for (i, &k) in grid.ks.iter().enumerate() {
                e.clear();
                e.extend(t.iter().map(|x| libm::exp(-k * x)));
                let ee = psum_of(&mut w, e.iter().map(|v| v * v));
                let (a, sse) = row(&e, ee, &y, clamp0, &mut w);
                let got = (wk.scale[i].to_bits(), wk.sse[i].to_bits());
                assert_eq!(got, (a.to_bits(), sse.to_bits()), "n {n} k {k}");
            }
        }
    }
}
