//! The time of the maximum of a product over the half-life of its parent in the same series, and its median and range over the series of a study.
//! A product still rising at the last time has not shown its maximum: its ratio is a lower bound, and the statistics it reaches are lower bounds too.

use crate::json::Value;
use crate::jsonb::{text, Obj};

/// The ratio of one series; `still_rising` = the maximum lies after the last time, so `value` is a lower bound.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Ratio {
    pub value: f64,
    pub still_rising: bool,
}

/// The ratio of a product with its maximum at `t_max` in a series that ends at `last`, all in the unit of `half_life`; `None` without a half-life.
pub fn ratio(t_max: f64, last: f64, half_life: f64, still_rising: bool) -> Option<Ratio> {
    let value = if still_rising { last } else { t_max } / half_life;
    (half_life > 0.0 && half_life.is_finite() && value.is_finite()).then_some(Ratio {
        value,
        still_rising,
    })
}

fn median(sorted: &[f64]) -> f64 {
    let m = sorted.len() / 2;
    if sorted.len() % 2 == 1 {
        sorted[m]
    } else {
        0.5 * (sorted[m - 1] + sorted[m])
    }
}

/// `n` series with a ratio, `n_still_rising` of them, the median, the smallest and the largest, and in `at_least` the statistics that are lower bounds:
/// those that would grow if the series still rising had their maximum at any later time. `None` without a ratio.
pub fn summary(ratios: &[Ratio]) -> Option<Obj> {
    if ratios.is_empty() {
        return None;
    }
    let of = |late: bool| {
        let mut v: Vec<f64> = ratios
            .iter()
            .map(|r| {
                if late && r.still_rising {
                    f64::INFINITY
                } else {
                    r.value
                }
            })
            .collect();
        crate::sortc::by(&mut v, f64::total_cmp);
        [median(&v), v[0], v[v.len() - 1]]
    };
    let (seen, later) = (of(false), of(true));
    let names = ["median", "min", "max"];
    let rising = ratios.iter().filter(|r| r.still_rising).count();
    let mut o = Obj::new()
        .i("n", ratios.len() as i64)
        .i("n_still_rising", rising as i64);
    for (k, v) in names.iter().zip(seen) {
        o.set(k, crate::jsonb::num(v));
    }
    let bounds = (0..3)
        .filter(|&i| later[i] > seen[i])
        .map(|i| text(names[i]));
    Some(o.put("at_least", Value::Arr(bounds.collect())))
}

#[cfg(test)]
#[path = "tmax_tests.rs"]
mod tests;
