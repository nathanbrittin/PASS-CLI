use super::*;

fn row(id: &'static str, phase: Phase, value: f64) -> Observation<'static> {
    Observation {
        id,
        reactor: "A",
        phase,
        measured: Some(value),
        basis: Basis::Concentration("mg/L"),
        irradiation_min: (phase == Phase::Light).then_some(10.0),
        adsorption_min: (phase == Phase::Adsorbed).then_some(30.0),
        reconstructed: false,
        reinjection: false,
    }
}

#[test]
fn independent_denominators_and_reactors() {
    let initial = row("initial", Phase::Initial, 100.0);
    let ads = row("ads", Phase::Adsorbed, 80.0);
    let light = row("light", Phase::Light, 40.0);
    let other = Observation {
        reactor: "B",
        id: "other",
        ..light
    };
    let second = Observation {
        reactor: "B",
        id: "second",
        ..initial
    };
    let repeat = Observation {
        id: "repeat",
        reinjection: true,
        ..ads
    };
    let out = reports(&[light, second, repeat, other, ads, initial]);
    assert_eq!(out[4].apparent_adsorption.as_ref().unwrap().percent, 20.0);
    let change = out[0].light_removal.as_ref().unwrap();
    assert_eq!(
        (change.baseline, change.endpoint, change.percent),
        ("ads", "light", 50.0)
    );
    assert_eq!(out[0].total_removal.as_ref().unwrap().percent, 60.0);
    assert_eq!(out[2], Report::default());
    assert!(out[3].light_removal.is_none());
    assert_eq!(out[3].total_removal.as_ref().unwrap().baseline, "second");
}

#[test]
fn no_guessed_or_incompatible_baseline() {
    let ads = row("ads", Phase::Adsorbed, 80.0);
    let light = row("light", Phase::Light, 0.0);
    for bad in [
        Observation {
            reconstructed: true,
            ..ads
        },
        Observation {
            measured: None,
            ..ads
        },
        Observation {
            measured: Some(0.0),
            ..ads
        },
        Observation {
            basis: Basis::Concentration("g/L"),
            ..ads
        },
        Observation {
            phase: Phase::ParallelDark,
            ..ads
        },
        Observation {
            phase: Phase::Adsorption,
            ..ads
        },
    ] {
        assert_eq!(reports(&[bad, light])[1], Report::default());
    }
    assert_eq!(
        reports(&[
            ads,
            light,
            Observation {
                id: "duplicate",
                ..ads
            }
        ])[1],
        Report::default()
    );
    assert_eq!(
        reports(&[ads, light])[1]
            .light_removal
            .as_ref()
            .unwrap()
            .percent,
        100.0
    );
}

#[test]
fn dark_only_signal_loss_is_relative() {
    let mut rows = [
        row("start", Phase::Initial, 100.0),
        row("ads", Phase::Adsorbed, 80.0),
        row("control", Phase::ParallelDark, 40.0),
    ];
    for r in &mut rows {
        r.basis = Basis::RelativeSignal;
    }
    let out = reports(&rows);
    assert_eq!(
        out[1].apparent_adsorption.as_ref().unwrap().basis,
        Basis::RelativeSignal
    );
    assert!(out
        .iter()
        .all(|r| r.light_removal.is_none() && r.total_removal.is_none()));
}

#[test]
fn light_clock_uses_shared_zero_only_when_confirmed_and_needed() {
    let end = row("end", Phase::Adsorbed, 80.0);
    let shared = Observation {
        irradiation_min: Some(0.0),
        ..end
    };
    let light = row("late", Phase::Light, 40.0);
    let zero = Observation {
        id: "zero",
        measured: Some(75.0),
        irradiation_min: Some(0.0),
        ..light
    };
    let earlier = Observation {
        id: "early",
        irradiation_min: Some(5.0),
        ..light
    };
    let dark = row("parallel", Phase::ParallelDark, 65.0);
    let other = Observation {
        reactor: "B",
        ..zero
    };
    let repeat = Observation {
        reinjection: true,
        ..light
    };
    assert!(irradiation_series(&[end, light], "A").is_none());
    let points = irradiation_series(&[light, dark, other, repeat, shared, earlier], "A").unwrap();
    assert_eq!(
        points.iter().map(|p| (p.id, p.minutes)).collect::<Vec<_>>(),
        [("end", 0.0), ("early", 5.0), ("late", 10.0)]
    );
    assert_eq!(shared.adsorption_min, Some(30.0));
    let distinct = irradiation_series(&[light, shared, zero], "A").unwrap();
    assert_eq!(distinct.len(), 2);
    assert_eq!((distinct[0].id, distinct[0].concentration), ("zero", 75.0));
}

#[test]
fn physical_series_requires_unambiguous_compatible_measurements() {
    let light = row("late", Phase::Light, 40.0);
    let zero = Observation {
        id: "zero",
        irradiation_min: Some(0.0),
        ..light
    };
    let shared = Observation {
        phase: Phase::Adsorbed,
        id: "end",
        ..zero
    };
    for bad in [
        Observation {
            measured: Some(0.0),
            ..zero
        },
        Observation {
            measured: None,
            ..zero
        },
        Observation {
            reconstructed: true,
            ..zero
        },
        Observation {
            basis: Basis::RelativeSignal,
            ..zero
        },
        Observation {
            basis: Basis::Concentration("g/L"),
            ..zero
        },
    ] {
        assert!(irradiation_series(&[shared, bad, light], "A").is_none());
    }
    assert!(irradiation_series(
        &[
            zero,
            Observation {
                id: "second",
                ..zero
            },
            light
        ],
        "A"
    )
    .is_none());
    assert!(irradiation_series(&[zero, light, light], "A").is_none());
}

#[test]
fn report_preserves_clock_and_denominators() {
    let input = r#"{"observations":[
        {"id":"end","reactor":"R","phase":"light","measured":40,"unit":"mg/L","irradiation_min":15},
        {"id":"start","reactor":"R","phase":"initial","measured":100,"unit":"mg/L"},
        {"id":"dark","reactor":"R","phase":"adsorbed","measured":80,"unit":"mg/L","adsorption_min":30}
    ]}"#;
    let out = crate::samples::route_all("photocatalysis", input).unwrap();
    assert_eq!(report_json(input).unwrap(), out);
    let doc = crate::json::parse(out.as_bytes()).unwrap();
    let rows = doc.get("rows").unwrap().arr();
    for (i, key, amount, percent) in [
        (0, "light_removal", 80., 50.),
        (0, "total_removal", 100., 60.),
        (2, "apparent_adsorption", 100., 20.),
    ] {
        let ratio = rows[i].get(key).unwrap();
        assert_eq!(ratio.get("denominator").unwrap().f64(), Some(amount));
        assert_eq!(ratio.get("percent").unwrap().f64(), Some(percent));
    }
    assert_eq!(
        rows[2]
            .get("observation")
            .unwrap()
            .get("adsorption_min")
            .unwrap()
            .f64(),
        Some(30.)
    );
    assert!(report_json(&input.replace("start", "end")).is_err());
    assert!(report_json(&input.replace("adsorbed", "dark")).is_err());
}

const FIT_INPUT: &str = r#"{"fit_irradiation":true,"observations":[
    {"id":"end","reactor":"R","phase":"light","measured":16,"unit":"mg/L","irradiation_min":10},
    {"id":"dark","reactor":"R","phase":"adsorbed","measured":90,"unit":"mg/L","adsorption_min":30},
    {"id":"zero","reactor":"R","phase":"light","measured":64,"unit":"mg/L","irradiation_min":0},
    {"id":"mid","reactor":"R","phase":"light","measured":32,"unit":"mg/L","irradiation_min":5}
]}"#;

#[test]
fn irradiation_fit_uses_the_light_zero_and_orders_the_sources() {
    let default_input = FIT_INPUT.replace(r#""fit_irradiation":true,"#, "");
    let default_report = report_json(&default_input).unwrap();
    assert!(!default_report.contains("irradiation_fits"));
    let out = report_json(FIT_INPUT).unwrap();
    let doc = crate::json::parse(out.as_bytes()).unwrap();
    let fits = doc.get("irradiation_fits").unwrap().arr();
    assert_eq!(fits.len(), 1);
    let fit = &fits[0];
    for (key, expected) in [("reactor", "R"), ("baseline", "zero"), ("unit", "mg/L")] {
        assert_eq!(fit.get(key).unwrap().str(), Some(expected));
    }
    let ids = fit.get("ids").unwrap().arr();
    assert_eq!(
        ids.iter().map(|v| v.str().unwrap()).collect::<Vec<_>>(),
        ["zero", "mid", "end"]
    );
    let decay = fit.get("decay").unwrap();
    assert_eq!(decay.get("n").unwrap().f64(), Some(3.));
    let k = decay.get("k").unwrap().f64().unwrap();
    assert!((k - std::f64::consts::LN_2 / 5.).abs() < 1e-6, "{k}");
}

#[test]
fn irradiation_fit_requires_three_distinct_times_and_measured_concentrations() {
    for input in [
        FIT_INPUT.replace(r#""id":"end""#, r#""id":"end","reinjection":true"#),
        FIT_INPUT.replace(r#""irradiation_min":0"#, r#""irradiation_min":1"#),
        FIT_INPUT.replace(r#""irradiation_min":10"#, r#""irradiation_min":5"#),
        FIT_INPUT.replace(r#""measured":64"#, r#""measured":64,"reconstructed":true"#),
        FIT_INPUT.replace(r#""unit":"mg/L""#, r#""basis":"relative_signal""#),
    ] {
        let out = report_json(&input).unwrap();
        let doc = crate::json::parse(out.as_bytes()).unwrap();
        assert_eq!(
            doc.get("irradiation_fits"),
            Some(&crate::json::Value::Arr(vec![])),
            "{out}"
        );
    }
}

#[test]
fn explicitly_unconfirmed_phase_is_rejected() {
    let input = FIT_INPUT.replace(r#""id":"mid""#, r#""id":"mid","phase_confirmed":false"#);
    assert!(report_json(&input).is_err());
}

#[test]
fn coincident_light_clocks_keep_each_reactors_baseline_after_shuffling() {
    let mut rows = [
        r#"{"id":"b2","reactor":"B","phase":"light","measured":4,"unit":"mg/L","irradiation_min":10}"#,
        r#"{"id":"a0","reactor":"A","phase":"adsorbed","measured":80,"unit":"mg/L","adsorption_min":30,"irradiation_min":0}"#,
        r#"{"id":"b-dark","reactor":"B","phase":"adsorbed","measured":96,"unit":"mg/L","adsorption_min":20,"irradiation_min":0}"#,
        r#"{"id":"a1","reactor":"A","phase":"light","measured":40,"unit":"mg/L","irradiation_min":5}"#,
        r#"{"id":"b0","reactor":"B","phase":"light","measured":64,"unit":"mg/L","irradiation_min":0}"#,
        r#"{"id":"a2","reactor":"A","phase":"light","measured":20,"unit":"mg/L","irradiation_min":10}"#,
        r#"{"id":"b1","reactor":"B","phase":"light","measured":16,"unit":"mg/L","irradiation_min":5}"#,
        r#"{"id":"repeat","reactor":"A","phase":"light","measured":1,"unit":"mg/L","irradiation_min":0,"reinjection":true}"#,
    ];
    let fit = |rows: &[&str]| {
        let input = format!(
            r#"{{"fit_irradiation":true,"observations":[{}]}}"#,
            rows.join(",")
        );
        let report = report_json(&input).unwrap();
        let doc = crate::json::parse(report.as_bytes()).unwrap();
        doc.get("irradiation_fits").unwrap().clone()
    };
    let fits = fit(&rows);
    rows.reverse();
    assert_eq!(fits, fit(&rows));
    assert_eq!(fits.arr().len(), 2);
    for (result, reactor, ids, halves) in [
        (&fits.arr()[0], "A", ["a0", "a1", "a2"], 1.0),
        (&fits.arr()[1], "B", ["b0", "b1", "b2"], 2.0),
    ] {
        assert_eq!(result.get("reactor").unwrap().str(), Some(reactor));
        assert_eq!(result.get("baseline").unwrap().str(), Some(ids[0]));
        let sources = result.get("ids").unwrap().arr();
        assert_eq!(
            sources.iter().map(|v| v.str().unwrap()).collect::<Vec<_>>(),
            ids
        );
        let k = result
            .get("decay")
            .unwrap()
            .get("k")
            .unwrap()
            .f64()
            .unwrap();
        assert!(
            (k - halves * std::f64::consts::LN_2 / 5.).abs() < 1e-6,
            "{k}"
        );
    }
}
