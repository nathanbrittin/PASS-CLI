use super::*;
use crate::baseline::Baseline;

fn tri(h: f64) -> (Vec<f64>, Vec<f64>) {
    let rt: Vec<f64> = (0..=20).map(|i| i as f64 * 0.1).collect();
    let y = rt
        .iter()
        .map(|t| (h * (1.0 - (t - 1.0).abs())).max(0.0))
        .collect();
    (rt, y)
}

fn j(s: &str) -> serde_json::Value {
    serde_json::from_str(s).unwrap()
}

#[test]
fn ratio_is_sample_over_blank_on_the_same_bounds() {
    let (rt, ys) = tri(1000.0);
    let (_, yb) = tri(100.0);
    let (_, yb2) = tri(500.0);
    let s = Named {
        name: "S",
        rt: &rt,
        y: &ys,
    };
    let b = [
        Named {
            name: "B1",
            rt: &rt,
            y: &yb,
        },
        Named {
            name: "B2",
            rt: &rt,
            y: &yb2,
        },
    ];
    let v = j(&blank_ratio_json(&s, &b, 0.0, 2.0, Baseline::Zero, None).unwrap());
    assert!((v["blanks"][0]["ratio"].as_f64().unwrap() - 10.0).abs() < 1e-9);
    assert!((v["blanks"][1]["ratio"].as_f64().unwrap() - 2.0).abs() < 1e-9);
    assert!((v["sample"]["area"].as_f64().unwrap() - 60000.0).abs() < 1e-6);
}

#[test]
fn a_blank_that_cannot_divide_says_why() {
    let (rt, ys) = tri(1000.0);
    let zero = vec![0.0; rt.len()];
    let bad = vec![f64::NAN; rt.len()];
    let s = Named {
        name: "S",
        rt: &rt,
        y: &ys,
    };
    let b = [
        Named {
            name: "zero",
            rt: &rt,
            y: &zero,
        },
        Named {
            name: "bad",
            rt: &rt,
            y: &bad,
        },
        Named {
            name: "none",
            rt: &[],
            y: &[],
        },
    ];
    let v = j(&blank_ratio_json(&s, &b, 0.0, 2.0, Baseline::Zero, None).unwrap());
    for (i, why) in [
        "blank area is zero or below",
        "blank invalid",
        "blank empty",
    ]
    .iter()
    .enumerate()
    {
        assert!(v["blanks"][i].get("ratio").is_none());
        assert_eq!(v["blanks"][i]["reason"], *why);
    }
}

#[test]
fn edges_and_bad_bounds_give_nothing_and_a_quote_in_a_name_is_escaped() {
    let (rt, ys) = tri(10.0);
    let s = Named {
        name: "S\"x",
        rt: &rt,
        y: &ys,
    };
    assert!(blank_ratio_json(&s, &[], f64::NAN, 2.0, Baseline::Zero, None).is_none());
    let v = j(&blank_ratio_json(&s, &[], 0.0, 2.0, Baseline::Zero, None).unwrap());
    assert_eq!(v["sample"]["name"], "S\"x");
}

#[test]
fn with_edges_each_trace_loses_its_own_background() {
    // the same peak, 1000 high in the sample on a background of 500 and 100 high in the blank on 20: the ratio is 10
    let t: Vec<f64> = (0..200).map(|i| f64::from(i) * 0.01).collect();
    let on = |h: f64, bg: f64| -> Vec<f64> {
        let peak = |x: f64| h * (-0.5 * ((x - 1.0) / 0.05).powi(2)).exp();
        t.iter().map(|&x| bg + peak(x)).collect()
    };
    let (ys, yb) = (on(1000.0, 500.0), on(100.0, 20.0));
    let s = Named {
        name: "s",
        rt: &t,
        y: &ys,
    };
    let b = [Named {
        name: "b",
        rt: &t,
        y: &yb,
    }];
    let ratio = |own| {
        let v = j(&blank_ratio_json(&s, &b, 0.6, 1.4, Baseline::Edges, own).unwrap());
        assert_eq!(v["baseline"], "edges");
        v["blanks"][0]["ratio"].as_f64().unwrap()
    };
    assert!((ratio(None) - 10.0).abs() < 1e-3, "{}", ratio(None));
    // a high-resolution peak keeps the line its engine gave it, the blank its own edges
    let line = Baseline::Line {
        t0: 0.6,
        y0: 500.0,
        t1: 1.4,
        y1: 500.0,
    };
    assert!((ratio(Some(line)) - 10.0).abs() < 1e-3);
}
