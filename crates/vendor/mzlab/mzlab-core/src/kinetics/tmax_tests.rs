//! `tmax`: the ratio of one series and the statistics over several, with series still rising at the last time.

use super::*;

fn seen(v: f64) -> Ratio {
    Ratio {
        value: v,
        still_rising: false,
    }
}

fn rising(v: f64) -> Ratio {
    Ratio {
        value: v,
        still_rising: true,
    }
}

fn stats(r: &[Ratio]) -> (Vec<f64>, Vec<String>) {
    let v = summary(r).unwrap().done();
    let n =
        ["n", "n_still_rising", "median", "min", "max"].map(|k| v.get(k).unwrap().f64().unwrap());
    (
        n.to_vec(),
        v.get("at_least")
            .unwrap()
            .arr()
            .iter()
            .filter_map(|x| x.str().map(String::from))
            .collect(),
    )
}

#[test]
fn a_series_still_rising_gives_its_last_time_over_the_half_life() {
    assert_eq!(ratio(30.0, 60.0, 20.0, false), Some(seen(1.5)));
    assert_eq!(ratio(400.0, 60.0, 20.0, true), Some(rising(3.0)));
    for half in [0.0, f64::NAN, f64::INFINITY] {
        assert_eq!(ratio(30.0, 60.0, half, false), None);
    }
}

#[test]
fn only_the_statistics_that_a_later_maximum_would_move_are_lower_bounds() {
    assert_eq!(
        stats(&[seen(2.0), seen(1.0), seen(4.0)]),
        (vec![3.0, 0.0, 2.0, 1.0, 4.0], vec![])
    );
    // the one still rising is the largest: median and minimum are measured
    assert_eq!(
        stats(&[seen(2.0), rising(4.0), seen(1.0)]),
        (vec![3.0, 1.0, 2.0, 1.0, 4.0], vec!["max".into()])
    );
    // it is the smallest: all three can only grow
    assert_eq!(
        stats(&[rising(0.5), seen(2.0), seen(1.0)]).1,
        ["median", "min", "max"]
    );
    // two series, the median is their mean
    assert_eq!(
        stats(&[seen(1.0), rising(3.0)]),
        (
            vec![2.0, 1.0, 2.0, 1.0, 3.0],
            vec!["median".into(), "max".into()]
        )
    );
    assert_eq!(
        stats(&[rising(3.0), rising(5.0)]),
        (
            vec![2.0, 2.0, 4.0, 3.0, 5.0],
            vec!["median".into(), "min".into(), "max".into()]
        )
    );
    assert!(summary(&[]).is_none());
}
