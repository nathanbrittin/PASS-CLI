//! `baseline::integrate` and `peak_area` on synthetic traces with known areas: a Gaussian against zero (its analytic area and the plain trapezoid of
//! y), a level and a sloped line cutting through the peak (signed area and the part under the line from the error function), a triangle (exact).

use super::{integrate, peak_area, Baseline};

/// `h exp(-(t - c)^2 / 2 s^2)` sampled every `dt` min from `c - w` to `c + w`.
fn gauss(c: f64, s: f64, h: f64, w: f64, dt: f64) -> (Vec<f64>, Vec<f64>) {
    let n = (2.0 * w / dt).round() as usize;
    let rt: Vec<f64> = (0..=n).map(|i| c - w + i as f64 * dt).collect();
    let y = rt
        .iter()
        .map(|t| h * (-((t - c).powi(2)) / (2.0 * s * s)).exp())
        .collect();
    (rt, y)
}

/// The integral of the Gaussian from `c - x` to `c + x`.
fn g_int(s: f64, h: f64, x: f64) -> f64 {
    h * s * (2.0 * std::f64::consts::PI).sqrt() * libm::erf(x / (s * std::f64::consts::SQRT_2))
}

#[test]
fn from_zero_is_the_trapezoid_of_y_and_the_analytic_area() {
    let (c, s, h) = (5.0, 0.05, 1.0e6);
    let (rt, y) = gauss(c, s, h, 6.0 * s, 0.001);
    let n = rt.len() - 1;
    let r = integrate(&rt, &y, 0, n, |_| 0.0);
    let trap: f64 = (1..=n)
        .map(|j| (y[j] + y[j - 1]) / 2.0 * (rt[j] - rt[j - 1]))
        .sum();
    assert!((r.area - trap).abs() <= 1e-9 * trap);
    assert!((r.area - g_int(s, h, 6.0 * s)).abs() < 1e-6 * r.area);
    assert_eq!((r.below, r.height, rt[r.apex]), (0.0, h, c));
    // the Data view: counts x s, boundaries at the nearest points
    let v = peak_area(&rt, &y, c - 6.0 * s, c + 6.0 * s + 1e-4, Baseline::Zero).unwrap();
    assert_eq!(v, [r.area * 60.0, 0.0, h, c]);
}

#[test]
fn a_level_inside_the_peak_gives_the_signed_area_and_the_part_below() {
    let (c, s, h, w) = (2.0, 0.04, 2.0e5, 0.24);
    let (rt, y) = gauss(c, s, h, w, 0.0005);
    let lvl = h / 2.0;
    let r = integrate(&rt, &y, 0, rt.len() - 1, |_| lvl);
    let xh = s * (2.0 * std::f64::consts::LN_2).sqrt();
    let signed = g_int(s, h, w) - lvl * 2.0 * w;
    let below = lvl * 2.0 * (w - xh) - (g_int(s, h, w) - g_int(s, h, xh));
    assert!(
        (r.area - signed).abs() < 1e-5 * below,
        "{} {signed}",
        r.area
    );
    assert!(
        (r.below - below).abs() < 1e-5 * below,
        "{} {below}",
        r.below
    );
    assert!(r.area < 0.0 && r.below > 0.0);
    assert_eq!(r.height, h - lvl);
}

#[test]
fn a_sloped_line_through_the_peak() {
    // the integral of a line is the trapezoid of its ends, so the signed area is known whatever the slope
    let (c, s, h, w) = (3.0, 0.05, 1.0e4, 0.3);
    let (rt, y) = gauss(c, s, h, w, 0.0005);
    let line = Baseline::Line {
        t0: c - w,
        y0: 0.2 * h,
        t1: c + w,
        y1: 0.6 * h,
    };
    let r = integrate(&rt, &y, 0, rt.len() - 1, |t| line.at(t, 0.0).unwrap());
    let signed = g_int(s, h, w) - (0.2 + 0.6) / 2.0 * h * 2.0 * w;
    assert!((r.area - signed).abs() < 1e-6 * h, "{} {signed}", r.area);
    assert!(r.below > 0.0 && (r.area + r.below) > 0.0);
}

#[test]
fn a_triangle_split_where_it_crosses_the_line() {
    let (rt, y) = (vec![0.0, 1.0, 2.0], vec![0.0, 10.0, 0.0]);
    let r = integrate(&rt, &y, 0, 2, |_| 5.0);
    assert_eq!((r.area, r.below, r.height, r.apex), (0.0, 2.5, 5.0, 1));
    // all under the line: negative area and height
    let r = integrate(&rt, &y, 0, 2, |_| 20.0);
    assert_eq!((r.area, r.below, r.height, r.apex), (-30.0, 30.0, -10.0, 1));
    // one point: nothing
    assert_eq!(integrate(&rt, &y, 1, 1, |_| 0.0).area, 0.0);
}

#[test]
fn the_parameters_and_the_page_measure() {
    let num = |v: &'static [(&'static str, f64)]| {
        move |k: &str| v.iter().find(|(n, _)| *n == k).map(|(_, x)| *x)
    };
    assert_eq!(Baseline::from_params(None, num(&[])), Ok(Baseline::Edges));
    assert_eq!(
        Baseline::from_params(Some("zero"), num(&[])),
        Ok(Baseline::Zero)
    );
    let lvl = Baseline::from_params(Some("line"), num(&[("base_y0", 7.0)])).unwrap();
    assert_eq!(
        (lvl.at(-3.0, 0.0), lvl.at(9.0, 0.0), lvl.name()),
        (Some(7.0), Some(7.0), "line")
    );
    let sl = Baseline::from_params(
        Some("line"),
        num(&[
            ("base_t0", 1.0),
            ("base_y0", 0.0),
            ("base_t1", 3.0),
            ("base_y1", 4.0),
        ]),
    )
    .unwrap();
    assert_eq!(sl.at(2.0, 0.0), Some(2.0));
    assert!(Baseline::from_params(Some("line"), num(&[])).is_err());
    assert!(Baseline::from_params(Some("valley"), num(&[])).is_err());
    assert_eq!(Baseline::Edges.at(1.0, 0.0), None);
    let (rt, y) = (vec![0.0, 0.5, 1.0, 1.5], vec![1.0, 3.0, 1.0, 0.0]);
    assert_eq!(peak_area(&rt, &y, 0.1, 1.1, Baseline::Edges), None);
    // 0.1 -> point 0, 1.1 -> point 2; boundaries in any order
    assert_eq!(
        peak_area(&rt, &y, 1.1, 0.1, Baseline::Zero),
        Some([120.0, 0.0, 3.0, 0.5])
    );
}

#[test]
fn the_json_of_the_page() {
    let (rt, y) = (vec![0.0, 0.5, 1.0], vec![0.0, 4.0, 0.0]);
    let line = Baseline::Line {
        t0: 0.0,
        y0: 1.0,
        t1: 1.0,
        y1: 1.0,
    };
    assert_eq!(
        super::peak_area_json(&rt, &y, 0.0, 1.0, line).unwrap(),
        "{\"baseline\":\"line\",\"area\":60,\"below\":7.5,\"height\":3,\"rt\":0.5}"
    );
    assert_eq!(
        super::peak_area_json(&rt, &y, 0.0, 1.0, Baseline::Edges),
        None
    );
}

#[test]
fn no_mode_named_leaves_the_sloped_background_out_and_zero_counts_it() {
    // a Gaussian on the background 1000 + 4000 t: from zero the area holds the trapezoid of the background, the edge line takes it out
    let (c, s, h, w) = (3.0, 0.05, 1.0e5, 0.4);
    let (rt, g) = gauss(c, s, h, w, 0.001);
    let bg = |t: f64| 1000.0 + 4000.0 * t;
    let y: Vec<f64> = rt.iter().zip(&g).map(|(t, v)| v + bg(*t)).collect();
    let none = Baseline::from_params(None, |_| None).unwrap();
    assert_eq!((none, super::DEFAULT.name()), (Baseline::Edges, "edges"));
    let zero = Baseline::from_params(Some("zero"), |_| None).unwrap();
    let n = rt.len() - 1;
    let z = integrate(&rt, &y, 0, n, |t| zero.at(t, 0.0).unwrap());
    let back = (bg(c - w) + bg(c + w)) / 2.0 * 2.0 * w;
    let want = g_int(s, h, w) + back;
    assert!((z.area - want).abs() < 1e-6 * want, "{} {want}", z.area);
    let e = integrate(&rt, &y, 0, n, |t| {
        y[0] + (y[n] - y[0]) * (t - rt[0]) / (rt[n] - rt[0])
    });
    assert!(
        (e.area - g_int(s, h, w)).abs() < 1e-3 * g_int(s, h, w),
        "{}",
        e.area
    );
    // the old default is still a name the user can choose
    assert_eq!(
        Baseline::from_params(Some("edges"), |_| None),
        Ok(Baseline::Edges)
    );
}

/// A peak at 9.3 min on a little background, sampled every 0.005 min, and the line of a window 9.14-9.40 whose right edge was dragged out to 9.75.
fn dragged() -> (Vec<f64>, Vec<f64>) {
    let (mut rt, mut y) = gauss(9.3, 0.05, 1.0e6, 0.4, 0.005);
    y.iter_mut().for_each(|v| *v += 1.0e3);
    rt.iter_mut().for_each(|t| *t = (*t * 1e6).round() / 1e6);
    (rt, y)
}

#[test]
fn a_line_extended_past_its_points_is_held_at_zero_and_the_area_never_goes_below_the_trace() {
    let (rt, y) = dragged();
    // 3e5 at 9.14 falling to 0 at 9.40: unheld, it would reach -4.04e5 at 9.75 and the area would count the triangle under the axis
    let line = Baseline::Line {
        t0: 9.14,
        y0: 3.0e5,
        t1: 9.40,
        y1: 0.0,
    };
    assert!(line.line_at(9.75).unwrap() < -4.0e5);
    assert!(rt
        .iter()
        .all(|&t| line.at(t, 0.0).unwrap() >= 0.0 || t < 9.14));
    assert_eq!(line.at(9.75, 0.0), Some(0.0));
    let held = peak_area(&rt, &y, 9.14, 9.75, line).unwrap();
    let held_ref = integrate(&rt, &y, near(&rt, 9.14), near(&rt, 9.75), |t| {
        line.line_at(t).unwrap().max(0.0)
    });
    assert!(held[0] >= 0.0 && held[0] == held_ref.area * 60.0);
    // the same window against the unheld line (a level far below would do the same): the held area is smaller by what the triangle counted
    let raw = integrate(&rt, &y, near(&rt, 9.14), near(&rt, 9.75), |t| {
        line.line_at(t).unwrap()
    });
    let cut = super::clamped_removed(&rt, 9.14, 9.75, line, 0.0);
    assert!(cut > 0.0);
    assert!(
        (raw.area * 60.0 - held[0] - cut).abs() < 1e-9 * raw.area,
        "{} {} {cut}",
        raw.area * 60.0,
        held[0]
    );
    // the user is told: the JSON has the number only when it applies
    let json = super::peak_area_json(&rt, &y, 9.14, 9.75, line).unwrap();
    assert!(json.contains(&format!("\"clamped\":{cut}")), "{json}");
}

fn near(rt: &[f64], t: f64) -> usize {
    crate::peakq_lr::near_idx(rt, t)
}

#[test]
fn inside_its_two_points_a_line_gives_the_same_bytes_as_before() {
    let (rt, y) = dragged();
    for line in [
        Baseline::Line {
            t0: 9.14,
            y0: 3.0e5,
            t1: 9.40,
            y1: 0.0,
        },
        Baseline::Line {
            t0: 9.40,
            y0: 0.0,
            t1: 9.14,
            y1: 3.0e5,
        },
        Baseline::Line {
            t0: 0.0,
            y0: 1.0e3,
            t1: 0.0,
            y1: 0.0,
        },
    ] {
        let (lo, hi) = (9.14, 9.40);
        let before = integrate(&rt, &y, near(&rt, lo), near(&rt, hi), |t| {
            line.line_at(t).unwrap()
        });
        let v = peak_area(&rt, &y, lo, hi, line).unwrap();
        assert_eq!(v[0], before.area * 60.0, "{line:?}");
        assert_eq!(v[1], before.below * 60.0, "{line:?}");
        let json = super::peak_area_json(&rt, &y, lo, hi, line).unwrap();
        assert!(
            !json.contains("clamped") && json.ends_with(&format!("\"rt\":{}}}", v[3])),
            "{json}"
        );
    }
    // a point put below zero is held at 0 as well: the line is never under the zero line, inside its points or past them
    let neg = Baseline::Line {
        t0: 9.14,
        y0: 3.0e5,
        t1: 9.40,
        y1: -1.0e3,
    };
    assert_eq!(neg.at(9.75, 0.0), Some(0.0));
    assert_eq!(neg.at(9.0, 0.0), Some(neg.line_at(9.0).unwrap()));
    assert_eq!(neg.at(9.40, 0.0), Some(0.0));
}

#[test]
fn a_line_dragged_under_zero_never_counts_area_under_it() {
    let (rt, y) = dragged();
    let (lo, hi) = (9.14, 9.40);
    let under = Baseline::Line {
        t0: lo,
        y0: -2.0e4,
        t1: hi,
        y1: 5.0e3,
    };
    let held = Baseline::Line {
        t0: lo,
        y0: 0.0,
        t1: hi,
        y1: 5.0e3,
    };
    // the line is above 0 from the point where it crosses 0 on; before that it is 0
    for t in [lo, 9.2] {
        assert!(under.line_at(t).unwrap() < 0.0);
        assert_eq!(under.at(t, 0.0), Some(0.0));
    }
    assert_eq!(under.at(hi, 0.0), Some(5.0e3));
    // the area is the one of a line whose handle was never under zero, up to what the held part adds back (the triangle under zero is gone)
    let (u, h) = (
        peak_area(&rt, &y, lo, hi, under).unwrap(),
        peak_area(&rt, &y, lo, hi, held).unwrap(),
    );
    assert!(u[0] >= h[0] - 1e-6 * h[0].abs(), "{u:?} {h:?}");
    assert!(
        u[1] <= h[1] + 1e-9,
        "never more under the line than from zero"
    );
    let json = super::peak_area_json(&rt, &y, lo, hi, under).unwrap();
    assert!(json.contains("\"clamped\":"), "{json}");
    // a level under zero is zero
    let lvl = Baseline::Line {
        t0: 0.0,
        y0: -5.0e3,
        t1: 0.0,
        y1: -5.0e3,
    };
    assert_eq!(
        peak_area(&rt, &y, lo, hi, lvl),
        peak_area(&rt, &y, lo, hi, Baseline::Zero)
    );
}

#[test]
fn a_missing_intensity_gives_no_json_never_a_nan() {
    let rt = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0];
    let y = [0.0, 0.0, f64::NAN, 0.0, 0.0, 0.0, 0.0];
    assert!(super::peak_area_json(&rt, &y, 0.0, 6.0, Baseline::Zero).is_none());
    let ok = [0.0, 0.0, 5.0, 0.0, 0.0, 0.0, 0.0];
    let json = super::peak_area_json(&rt, &ok, 0.0, 6.0, Baseline::Zero).unwrap();
    assert!(!json.contains("NaN") && !json.contains("inf"), "{json}");
}

#[test]
fn empty_edges_input_is_unavailable_not_a_panic() {
    let pk = crate::peakq_lr::LrParams::default();
    assert!(crate::peakq_lr::lr_edges_detail(&[], &[], 1.0, 0.0, false, &pk).is_none());
    assert!(crate::peakq_lr::lr_edges_detail(&[1.0], &[], 1.0, 0.0, false, &pk).is_none());
}

#[test]
fn clamped_area_overflow_is_unavailable_even_when_the_peak_is_finite() {
    let rt = [0.0, 1.0, 2.0];
    let y = [0.0, 1.0, 0.0];
    let level = |h| Baseline::Line {
        t0: 0.0,
        y0: h,
        t1: 2.0,
        y1: h,
    };
    // Only the removed area overflows when converted from minutes to seconds.
    let base = level(-1e307);
    assert_eq!(
        peak_area(&rt, &y, 0.0, 2.0, base),
        Some([60.0, 0.0, 1.0, 1.0])
    );
    assert!(super::peak_area_json(&rt, &y, 0.0, 2.0, base).is_none());
    let finite = super::peak_area_json(&rt, &y, 0.0, 2.0, level(-2.0)).unwrap();
    assert!(finite.contains("\"clamped\":240}"), "{finite}");
}

#[test]
fn validate_before_locating_window_edges() {
    let rt = [0.0, 1.0, 2.0];
    let y = [0.0; 3];
    for bad in [f64::INFINITY, f64::NEG_INFINITY, f64::NAN] {
        let broken = [0.0, bad, 2.0];
        assert!(peak_area(&broken, &y, 0.0, 2.0, Baseline::Zero).is_none());
        assert!(peak_area(&rt, &broken, 0.0, 2.0, Baseline::Zero).is_none());
        assert!(peak_area(&rt, &y, bad, 2.0, Baseline::Zero).is_none());
        assert!(peak_area(&rt, &y, 0.0, bad, Baseline::Zero).is_none());
    }
    assert_eq!(
        super::peak_area_json(&rt, &y, 2.0, 0.0, Baseline::Zero).unwrap(),
        r#"{"baseline":"zero","area":0,"below":0,"height":0,"rt":0}"#
    );
}

/// A line that meets zero between two points: the held line has a corner there, and the area, the part under it and the part cut off are exact.
#[test]
fn a_line_that_meets_zero_between_two_points_is_split_there() {
    let line = |y0, y1| Baseline::Line {
        t0: 0.0,
        y0,
        t1: 2.0,
        y1,
    };
    for (y0, y1) in [(10.0, -10.0), (-10.0, 10.0)] {
        let got = peak_area(&[0.0, 2.0], &[0.0, 0.0], 0.0, 2.0, line(y0, y1)).unwrap();
        assert_eq!([got[0], got[1]], [-300.0, 300.0]);
        assert_eq!(
            super::clamped_removed(&[0.0, 2.0], 0.0, 2.0, line(y0, y1), 0.0),
            300.0
        );
    }
    // against the same trace read at a thousand times more points, which has a point almost on the corner: a trace that rises from 2 to 8
    let fine: Vec<f64> = (0..=2000).map(|i| f64::from(i) / 1000.0).collect();
    let y: Vec<f64> = fine.iter().map(|t| 2.0 + 3.0 * t).collect();
    let l = line(9.0, -4.0);
    let few = peak_area(&[0.0, 2.0], &[2.0, 8.0], 0.0, 2.0, l).unwrap();
    let many = peak_area(&fine, &y, 0.0, 2.0, l).unwrap();
    for k in 0..2 {
        assert!((few[k] - many[k]).abs() < 1e-3, "{few:?} {many:?}");
    }
    let cut = |t: &[f64]| super::clamped_removed(t, 0.0, 2.0, l, 0.0);
    assert!((cut(&[0.0, 2.0]) - cut(&fine)).abs() < 1e-3);
}
