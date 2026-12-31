//! The exact McNemar test of two methods on the same cases, for the agreement report of the Flow.

/// Exact two-sided McNemar test on paired 0/1 outcomes.
///
/// Discordant pairs:
/// - `n10 = count(a == 1 && b == 0)` (solo a)
/// - `n01 = count(a == 0 && b == 1)` (solo b)
///
/// Returns `(n10, n01, p_value)`.
/// Under the null, discordant pairs follow Binomial(n10 + n01, 0.5).
pub fn mcnemar_exact(a: &[i32], b: &[i32]) -> (usize, usize, f64) {
    let mut n10 = 0usize;
    let mut n01 = 0usize;
    for (&x, &y) in a.iter().zip(b.iter()) {
        if x == 1 && y == 0 {
            n10 += 1;
        } else if x == 0 && y == 1 {
            n01 += 1;
        }
    }
    let p = mcnemar_p_value(n10, n01);
    (n10, n01, p)
}

/// Numerically stable exact McNemar p-value for `n = n10 + n01` up to > 1000 without overflow.
pub fn mcnemar_p_value(n10: usize, n01: usize) -> f64 {
    let n = n10 + n01;
    if n == 0 {
        return 1.0;
    }
    let k = n10.min(n01);
    if k * 2 >= n {
        return 1.0;
    }
    if n <= 1022 {
        let mut p = 0.5_f64.powi(n as i32);
        let mut sum = p;
        for i in 1..=k {
            p = p * (n - i + 1) as f64 / i as f64;
            sum += p;
        }
        (2.0 * sum).min(1.0)
    } else {
        let mut log_p = 0.0_f64;
        for j in 1..=k {
            log_p += libm::log((n - j + 1) as f64 / j as f64);
        }
        log_p -= n as f64 * std::f64::consts::LN_2;
        if log_p < -740.0 {
            return 0.0;
        }
        let mut cur = libm::exp(log_p);
        let mut sum = cur;
        for i in (1..=k).rev() {
            cur = cur * i as f64 / (n - i + 1) as f64;
            sum += cur;
            if cur == 0.0 && sum > 0.0 {
                break;
            }
        }
        (2.0 * sum).min(1.0)
    }
}
