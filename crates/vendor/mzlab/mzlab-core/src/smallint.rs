//! Small intensities: a file scaled to 1 or to 100, or written in volts or absorbance units, has values that one decimal rounds to nothing and that are far
//! below one count. The digits and the least noise of a trace follow its highest point there; from 100 up they are the ones of a file of counts.

use crate::json::round;

/// The highest point from which a trace is rounded and judged as counts.
const COUNTS: f64 = 100.0;

/// The decades under `COUNTS`: each one a value is below asks for one decimal more. A table and not a logarithm: exact at the decades, and no more code in the
/// small `.wasm` modules.
const DECADES: [f64; 11] = [
    10.0, 1.0, 1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-9,
];

/// The highest magnitude of `y` (0 without a finite value).
#[inline(never)]
fn top(y: &[f64]) -> f64 {
    let mut m = 0.0f64;
    for v in y {
        // NaN and infinity compare false: they never count
        let a = v.abs();
        if a < f64::INFINITY && a > m {
            m = a;
        }
    }
    m
}

/// Decimals that keep the highest point of `y` to `figures`: 1 from 100 up.
#[inline(never)]
fn figures(y: &[f64], figures: usize) -> usize {
    let t = top(y);
    if t >= COUNTS || t <= 0.0 {
        return 1;
    }
    (figures - 2 + DECADES.iter().filter(|&&d| t < d).count()).min(15)
}

/// Decimals of the intensities of one trace or spectrum: 1 from a highest point of 100 up, else as many as keep that point to nine figures. The noise under a
/// tall peak needs them: with six it is a few steps of the last digit, which reads as the counts of single ions.
pub fn decimals(y: &[f64]) -> usize {
    figures(y, 9)
}

/// Decimals of a value that is read and not computed on (a height, an area, a mean spectrum): 1 from 100 up, else as many as keep it to six figures.
pub fn shown_decimals(y: &[f64]) -> usize {
    figures(y, 6)
}

/// The intensities of a trace or spectrum rounded to its `decimals`.
#[inline(never)]
pub fn rounded(y: &[f64]) -> Vec<f64> {
    let d = decimals(y);
    y.iter().map(|&v| round(v, d)).collect()
}

/// One intensity (a height, an area) rounded to its `shown_decimals`.
#[inline(never)]
pub fn rounded_one(v: f64) -> f64 {
    round(v, shown_decimals(&[v]))
}

/// Decimals of the values of one table: three, or those that keep its `tallest` value to six figures when they are more. The small rows of a table have
/// the decimals of the tall ones, so that the rounding of a difference does not show as a value.
#[inline(never)]
pub fn table_decimals(tallest: f64) -> usize {
    shown_decimals(&[tallest]).max(3)
}

/// One mean intensity: three decimals, or those of `rounded_one` when they are more.
pub fn rounded_mean(v: f64) -> f64 {
    round(v, table_decimals(v))
}

/// A value a report shows with `d` decimals; under 1, where they would leave a digit or none, with those of `rounded_one`.
#[inline(never)]
pub fn rounded_or(v: f64, d: usize) -> f64 {
    if v.abs() < 1.0 {
        return rounded_one(v);
    }
    round(v, d)
}

/// The noise of a trace that shows none: one count, or a hundredth of its highest point when that is less.
#[inline(never)]
pub fn least_noise(y: &[f64]) -> f64 {
    let t = top(y);
    if t > 0.0 {
        (t / COUNTS).min(1.0)
    } else {
        1.0
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn counts_keep_one_decimal_and_one_count_of_noise() {
        assert_eq!(rounded(&[0.04, 51.617, 1234.56]), [0.0, 51.6, 1234.6]);
        assert_eq!(least_noise(&[0.0, 100.0]), 1.0);
        assert_eq!((decimals(&[]), least_noise(&[0.0])), (1, 1.0));
    }

    #[test]
    fn small_values_keep_their_figures_and_a_noise_of_their_size() {
        let y = [0.012345678912, 1.0];
        assert_eq!(rounded(&y), [0.01234568, 1.0]);
        assert_eq!((decimals(&y), shown_decimals(&y)), (8, 5));
        assert_eq!(rounded_one(-0.1234567), -0.123457);
        assert_eq!(rounded_or(1.23456, 3), 1.235);
        assert_eq!(rounded_or(0.00012345678, 3), 0.000123457);
        assert_eq!(least_noise(&[0.0, 2.0]), 0.02);
        assert_eq!((decimals(&[1e-300]), shown_decimals(&[1e-300])), (15, 15));
        assert_eq!((decimals(&[1e-3]), decimals(&[99.9])), (11, 7));
    }
}
