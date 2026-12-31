//! The rounding helpers of the grid walk give the library's values, ties, negatives and large magnitudes included.

use super::{ceil_f, even_f, floor_f};

#[test]
fn rounding_helpers_match_the_library() {
    let mut xs = vec![
        0.0,
        -0.0,
        0.5,
        -0.5,
        1.5,
        2.5,
        -2.5,
        1e-300,
        -1e-300,
        4503599627370495.5,
        2.0f64.powi(51),
        2.0f64.powi(53) + 2.0,
        -1e18,
        1e18,
    ];
    // a spread of fractions around many whole numbers, as the grid meets them
    let mut v: f64 = -1234.567;
    for _ in 0..20000 {
        xs.extend([v, v.round(), v.round() + 0.5, v.round() - 0.5]);
        v += 0.1234567;
    }
    for x in xs {
        // equal as numbers: a result of zero may lose its sign, which no comparison or cast of the walk sees
        assert_eq!(even_f(x), x.round_ties_even(), "{x}");
        assert_eq!(ceil_f(x), x.ceil(), "{x}");
        assert_eq!(floor_f(x), x.floor(), "{x}");
    }
}
