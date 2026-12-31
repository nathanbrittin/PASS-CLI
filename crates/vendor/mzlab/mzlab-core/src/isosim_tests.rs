use super::*;

const ADD: Adduct<'static> = Adduct {
    name: "[M+H]+",
    percent: 100.,
};
fn example() -> Simulation<'static> {
    Simulation {
        formula: "C6H12O6",
        adducts: &[ADD],
        charges: None,
        width: Width::None,
        profile: None,
        scale: 420.,
    }
}

#[test]
fn single_ion_matches_the_page_route() {
    for (width, arg) in [
        (Width::None, ""),
        (Width::Da(0.01), "&da=0.01"),
        (Width::Ppm(50.), "&ppm=50"),
        (Width::R200(12000.), "&r200=12000"),
    ] {
        let s = Simulation {
            width,
            profile: Some(10),
            scale: 100.,
            ..example()
        }
        .simulate()
        .unwrap();
        let text = crate::isofine::isotope_fine_route(&format!("n=C:6,H:13,O:6&z=1&min=0.1{arg}"))
            .unwrap();
        let doc = crate::json::parse(text.as_bytes()).unwrap();
        assert_eq!(s.centroids.len(), doc.arr().len());
        for (p, v) in s.centroids.iter().zip(doc.arr()) {
            assert!((p.mz - v.arr()[0].f64().unwrap()).abs() < 1e-8);
            assert!((p.rel - v.arr()[1].f64().unwrap()).abs() < 1e-8);
        }
        assert_eq!(s.profile.is_some(), width != Width::None);
    }
}

#[test]
fn two_adducts_are_weighted_before_scaling() {
    let second = Adduct {
        name: "[M+Na]+",
        percent: 25.,
    };
    let ions = [ADD, second];
    let s = Simulation {
        adducts: &ions,
        profile: Some(10),
        width: Width::Da(0.01),
        ..example()
    }
    .simulate()
    .unwrap();
    assert_eq!(s.centroids[0].rel, 420.);
    let sodium = Simulation {
        adducts: &ions[1..],
        width: Width::Da(0.01),
        ..example()
    }
    .simulate()
    .unwrap();
    assert!(s
        .centroids
        .iter()
        .any(|p| p.mz == sodium.centroids[0].mz && p.rel == 105.));
    let profile = s.profile.unwrap();
    assert_eq!(profile.len(), 6001);
    assert_eq!(profile.iter().map(|p| p.rel).fold(0., f64::max), 420.);
    assert!(profile.windows(2).all(|w| w[0].mz < w[1].mz));
}

#[test]
fn signed_charge_distributions_use_the_neutral_formula() {
    for (base, ion) in [("[M+H]+", "[M+2H]2+"), ("[M-H]-", "[M-2H]2-")] {
        let ad = |name| Adduct {
            name,
            percent: 100.,
        };
        let fixed = Simulation {
            adducts: &[ad(ion)],
            ..example()
        }
        .simulate()
        .unwrap();
        let spread = Simulation {
            adducts: &[ad(base)],
            charges: Some(Charges {
                center: 2.,
                width: 1.,
            }),
            ..example()
        }
        .simulate()
        .unwrap();
        assert!(spread.centroids.len() > fixed.centroids.len());
        for f in fixed.centroids {
            assert!(spread
                .centroids
                .iter()
                .any(|p| p.mz == f.mz && p.rel == f.rel));
        }
    }
}

#[test]
fn reject_bad_scales_empty_series_and_invalid_widths() {
    for v in [0., -1., f64::INFINITY, f64::NAN] {
        assert!(Simulation {
            scale: v,
            ..example()
        }
        .simulate()
        .is_err());
        assert!(Simulation {
            width: Width::Da(v),
            ..example()
        }
        .simulate()
        .is_err());
    }
    assert!(Simulation {
        adducts: &[],
        ..example()
    }
    .simulate()
    .is_err());
    assert!(Simulation {
        adducts: &[Adduct {
            name: "[M-H]-",
            percent: 100.
        }],
        charges: Some(Charges {
            center: 20.,
            width: 0.
        }),
        ..example()
    }
    .simulate()
    .is_err());
}

#[test]
fn zero_weight_does_not_extend_the_grid_and_concentrations_are_relative() {
    let run = |a, b, c, pts| {
        Simulation {
            adducts: &[
                Adduct {
                    name: "[M+H]+",
                    percent: a,
                },
                Adduct {
                    name: "[M+Na]+",
                    percent: b,
                },
                Adduct {
                    name: "[M+K]+",
                    percent: c,
                },
            ],
            width: Width::Da(0.1),
            profile: Some(pts),
            ..example()
        }
        .simulate()
        .unwrap()
    };
    let a = run(100., 25., 0., 10);
    let b = run(200., 50., 0., 0);
    let pairs = |ps: Vec<Peak>| ps.into_iter().map(|p| (p.mz, p.rel)).collect::<Vec<_>>();
    assert_eq!(pairs(a.centroids), pairs(b.centroids));
    assert_eq!(pairs(a.profile.unwrap()), pairs(b.profile.unwrap()));
    let single = Simulation {
        profile: Some(10),
        width: Width::Da(0.1),
        ..example()
    }
    .simulate()
    .unwrap();
    assert_eq!(
        pairs(single.profile.unwrap()),
        pairs(run(100., 0., 0., 10).profile.unwrap())
    );
}

#[test]
fn replace_json_only_accepts_synthetic_parameters() {
    let input = r#"{"formula":"C6H12O6","scale":420,"adducts":[{"name":"[M+H]+"}],"width_da":0.01,"profile_points":10}"#;
    let answer = simulate_text(input).unwrap();
    let doc = crate::json::parse(answer.as_bytes()).unwrap();
    assert_eq!(doc.get("mode").unwrap().str(), Some("profile"));
    for (x, y) in [("mz", "y"), ("pmz", "py")] {
        let xs = doc.get(x).unwrap().arr();
        let ys = doc.get(y).unwrap().arr();
        assert!(!xs.is_empty());
        assert_eq!(xs.len(), ys.len());
        assert_eq!(ys.iter().map(|v| v.f64().unwrap()).fold(0., f64::max), 420.);
    }
    for extra in [
        r#""observed":[],"#,
        r#""mz":[],"#,
        r#""file":"synthetic","#,
        r#""scale":1,"#,
        r#""r200":5000,"#,
    ] {
        assert!(simulate_text(&input.replacen('{', &format!("{{{extra}"), 1)).is_err());
    }
    assert!(simulate_text(&input.replace(r#""scale":420,"#, "")).is_err());
    assert!(simulate_text(&input.replace(r#""name":"#, r#""y":[],"name":"#)).is_err());
}

#[test]
fn non_ascii_charge_suffix_is_rejected_without_panicking() {
    for name in ["[M+2H]2＋", "[M-2H]2−", "[M+2H]2", "[M+2H]2-"] {
        assert!(ion_of("C6H12O6", name).is_err());
    }
}
