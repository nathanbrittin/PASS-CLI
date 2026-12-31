//! The size of a pixel of a MALDI image, from where the motor stood at each pixel: the folders of Bruker say the column and the row of a pixel and the place
//! of the target in micrometres, but not the step of the raster, which is in the `.mis` file beside them (docs/agenti/ion-image.md).

use super::SIZE;

/// A pixel: its region, its column and row, the place of the target in micrometres.
pub struct Stop {
    pub region: i64,
    pub at: [f64; 2],
    pub motor: [f64; 2],
}

/// Mean of the columns, the rows and the two places of the motor of a region, and its pixels.
#[derive(Default)]
struct Middle {
    sum: [f64; 4],
    n: f64,
}

fn four(s: &Stop) -> [f64; 4] {
    [s.at[0], s.at[1], s.motor[0], s.motor[1]]
}

/// Width and height of a pixel: the lengths of a step of one column and of one row in the grid that fits all the places best. The motor moves in steps of
/// its own (5 µm on an ultrafleXtreme) and the grid may be turned, so two neighbours alone say little. `None` for a single row or column, and for places
/// that are no grid.
pub fn step(stops: &[Stop]) -> Option<[f64; 2]> {
    let mut middles = std::collections::BTreeMap::<i64, Middle>::new();
    for s in stops {
        let m = middles.entry(s.region).or_default();
        m.n += 1.0;
        for (sum, v) in m.sum.iter_mut().zip(four(s)) {
            *sum += v;
        }
    }
    // each region from its own middle: two regions may be two pieces of the target
    let own = |s: &Stop| {
        let m = &middles[&s.region];
        let mut v = four(s);
        for (v, sum) in v.iter_mut().zip(m.sum) {
            *v -= sum / m.n;
        }
        v
    };
    let (mut xx, mut xy, mut yy) = (0.0, 0.0, 0.0);
    let mut to = [[0.0; 2]; 2];
    for [x, y, a, b] in stops.iter().map(own) {
        xx += x * x;
        xy += x * y;
        yy += y * y;
        for (t, v) in to.iter_mut().zip([a, b]) {
            t[0] += x * v;
            t[1] += y * v;
        }
    }
    let det = xx * yy - xy * xy;
    if det.is_nan() || det <= 1e-9 * xx * yy {
        return None;
    }
    // for each axis of the motor, what one column and one row add to it
    let move_of = to.map(|[x, y]| [(x * yy - y * xy) / det, (y * xx - x * xy) / det]);
    let [a, b] = move_of;
    let size = [0, 1].map(|i| (a[i] * a[i] + b[i] * b[i]).sqrt());
    let far = |[x, y, ma, mb]: [f64; 4]| {
        let (da, db) = (ma - a[0] * x - a[1] * y, mb - b[0] * x - b[1] * y);
        da * da + db * db
    };
    let off = (stops.iter().map(own).map(far).sum::<f64>() / stops.len() as f64).sqrt();
    let least = size[0].min(size[1]);
    (least > 0.0 && off < least / 2.0).then(|| size.map(three_digits))
}

/// Three digits, more than the motor is worth: 999.9997 is a raster of 1000.
fn three_digits(v: f64) -> f64 {
    format!("{v:.2e}").parse().unwrap_or(v)
}

/// The parameters of the run that say `size`.
pub fn params(size: Option<[f64; 2]>) -> impl Iterator<Item = (String, String)> {
    let named = |(n, v): (&str, f64)| (n.to_string(), v.to_string());
    SIZE.into_iter().zip(size.into_iter().flatten()).map(named)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A grid of `n` by `m` pixels of 30 by 70 µm, turned by `turn`, on a motor that moves by `grain`.
    fn grid(n: i64, m: i64, turn: f64, grain: f64) -> Vec<Stop> {
        let one = |k: i64| {
            let (x, y) = ((k % n) as f64, (k / n) as f64);
            let (a, b) = (30.0 * x, -70.0 * y);
            let (s, c) = (libm::sin(turn), libm::cos(turn));
            Stop {
                region: 0,
                at: [x + 100.0, y + 7.0],
                motor: [a * c - b * s - 4000.0, a * s + b * c + 900.0]
                    .map(|v| (v / grain).round() * grain),
            }
        };
        (0..n * m).map(one).collect()
    }

    #[test]
    fn the_step_is_the_one_of_the_grid_even_turned_and_on_a_coarse_motor() {
        assert_eq!(step(&grid(12, 9, 0.0, 0.001)), Some([30.0, 70.0]));
        assert_eq!(step(&grid(40, 30, 0.02, 0.001)), Some([30.0, 70.0]));
        let [x, y] = step(&grid(40, 30, 0.01, 5.0)).unwrap();
        assert!(
            (x - 30.0).abs() < 0.15 && (y - 70.0).abs() < 0.15,
            "{x} {y}"
        );
    }

    #[test]
    fn regions_far_from_each_other_have_one_step() {
        let mut all = grid(6, 5, 0.0, 0.001);
        all.extend(grid(4, 4, 0.0, 0.001).into_iter().map(|mut s| {
            s.region = 1;
            s.motor[0] += 31_234.0;
            s
        }));
        assert_eq!(step(&all), Some([30.0, 70.0]));
    }

    #[test]
    fn no_step_without_a_grid() {
        assert_eq!(step(&[]), None);
        assert_eq!(step(&grid(1, 1, 0.0, 1.0)), None);
        assert_eq!(step(&grid(9, 1, 0.0, 1.0)), None);
        let mut still = grid(5, 5, 0.0, 1.0);
        still.iter_mut().for_each(|s| s.motor = [10.0, 20.0]);
        assert_eq!(step(&still), None);
        let mut mixed = grid(5, 5, 0.0, 1.0);
        for (k, s) in mixed.iter_mut().enumerate() {
            s.motor[0] += (k * 7919 % 101) as f64 * 9.0;
        }
        assert_eq!(step(&mixed), None);
        let mut lost = grid(5, 5, 0.0, 1.0);
        lost[3].motor[1] = f64::NAN;
        assert_eq!(step(&lost), None);
    }

    #[test]
    fn the_parameters_of_a_run() {
        let two = |a: &str, b: &str| {
            [(SIZE[0], a), (SIZE[1], b)].map(|(n, v)| (n.to_string(), v.to_string()))
        };
        let all: Vec<_> = params(Some([40.0, 12.5])).collect();
        assert_eq!(all, two("40", "12.5"));
        assert_eq!(params(None).count(), 0);
    }
}
