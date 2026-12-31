use super::*;

fn ms1(rt: f64) -> Scan {
    Scan {
        level: 1,
        rt,
        ..Default::default()
    }
}

/// An MSn scan with the filter path `stages` (m/z, CE), all CID.
fn msn(rt: f64, stages: &[(f64, f64)]) -> Scan {
    Scan {
        level: stages.len() as u8 + 1,
        rt,
        precursor: stages.last().map(|s| s.0),
        path: Some(
            stages
                .iter()
                .map(|(m, ce)| (*m, "CID".into(), *ce))
                .collect(),
        ),
        ..Default::default()
    }
}

/// An infusion from Tune: one path at a time, each held for 20 scans, an MS1 survey between the blocks.
fn tune_blocks() -> Vec<Scan> {
    let paths: [&[(f64, f64)]; 4] = [
        &[(317.2, 25.0)],
        &[(317.2, 25.0), (261.1, 30.0)],
        &[(317.2, 25.0), (299.2, 30.0)],
        &[(317.2, 25.0), (261.1, 30.0), (188.0, 35.0)],
    ];
    let mut v = vec![];
    let mut rt = 0.0;
    for p in paths {
        v.push(ms1(rt));
        for _ in 0..20 {
            rt += 0.01;
            v.push(msn(rt, p));
        }
    }
    v
}

/// A targeted LC run (PRM): 10 fixed precursors cycled after each MS1, 30 cycles.
fn prm() -> Vec<Scan> {
    let mut v = vec![];
    for c in 0..30 {
        let rt = c as f64 * 0.05;
        v.push(ms1(rt));
        for p in 0..10 {
            v.push(msn(
                rt + 0.001 * (p + 1) as f64,
                &[(150.0 + 20.0 * p as f64, 26.0)],
            ));
        }
    }
    v
}

#[test]
fn tune_blocks_are_an_infusion() {
    let got = infusione(&tune_blocks(), None, "sample.mzML").unwrap();
    assert_eq!(
        got,
        Infusione {
            reason: "blocks",
            levels: 4,
            nodes: 4,
            keys: 4
        }
    );
}

#[test]
fn cycled_fixed_precursors_need_a_hint() {
    let v = prm();
    assert_eq!(infusione(&v, None, "run_t10.mzML"), None);
    assert_eq!(infusione(&v, Some(true), "run_t10.mzML"), None);
    let m = infusione(&v, Some(false), "run_t10.mzML").unwrap();
    assert_eq!((m.reason, m.levels, m.nodes), ("method_without_lc", 2, 10));
    let n = infusione(&v, None, "dir/std_Infusion_MSn.mzML").unwrap();
    assert_eq!(n.reason, "name");
}

/// The same cycled list over a 30 min gradient: a method without an LC part (another vendor's pump) does not make it an infusion.
#[test]
fn a_prm_over_a_gradient_is_not_an_infusion_for_a_method_without_lc() {
    let long: Vec<Scan> = prm()
        .into_iter()
        .map(|s| Scan {
            rt: s.rt * 20.0,
            ..s
        })
        .collect();
    assert_eq!(infusione(&long, Some(false), "run_t10.mzML"), None);
    // only the name can still say infusion
    assert_eq!(
        infusione(&long, Some(false), "std_infusion.mzML")
            .unwrap()
            .reason,
        "name"
    );
}

#[test]
fn dda_is_never_an_infusion() {
    let mut v = vec![];
    for c in 0..200 {
        let rt = c as f64 * 0.02;
        v.push(ms1(rt));
        for p in 0..3 {
            v.push(msn(
                rt + 0.001,
                &[(100.0 + c as f64 * 1.7 + p as f64 * 0.31, 30.0)],
            ));
        }
    }
    assert_eq!(infusione(&v, Some(false), "direct_infusion.mzML"), None);
}

#[test]
fn constant_rt_or_one_scan() {
    let mut v = tune_blocks();
    v.iter_mut().for_each(|s| s.rt = 1.5);
    assert_eq!(
        infusione(&v, Some(true), "x.mzML").unwrap().reason,
        "constant_rt"
    );
    let one = infusione(&[ms1(3.0)], None, "x.mzML").unwrap();
    assert_eq!((one.reason, one.levels, one.nodes), ("constant_rt", 1, 0));
    assert_eq!(infusione(&[], None, "infusion.mzML"), None);
}

#[test]
fn energies_split_keys_but_not_nodes() {
    let mut v = vec![ms1(0.0)];
    for (i, ce) in [20.0, 30.0, 40.0].into_iter().enumerate() {
        for j in 0..12 {
            v.push(msn(1.0 + i as f64 + j as f64 * 0.01, &[(301.1, ce)]));
        }
    }
    let got = infusione(&v, None, "a.mzML").unwrap();
    assert_eq!((got.reason, got.nodes), ("blocks", 1));
}

#[test]
fn an_msn_infusion_is_one_item_not_survey_plus_product_ions() {
    let v = tune_blocks();
    assert!(shown(&v, None, "x.mzML").is_some());
    // a file of MS1 scans only, a run of constant RT and an LC run stay what they were
    assert!(shown(&[ms1(0.0), ms1(0.1), ms1(0.2)], None, "x.mzML").is_none());
    assert!(shown(&[msn(1.0, &[(317.2, 25.0)])], None, "x.mzML").is_none());
    assert!(shown(&prm(), None, "x.mzML").is_none());
}

#[test]
fn a_file_of_survey_scans_is_an_infusion_by_its_name_or_by_a_short_method_without_lc() {
    let run = |minutes: f64| -> Vec<Scan> {
        (0..50)
            .map(|i| ms1(f64::from(i) * minutes / 49.0))
            .collect()
    };
    let why = |minutes, lc, name| {
        shown(&run(minutes), lc, name).map(|i| (i.reason, i.levels, i.nodes, i.keys))
    };
    assert_eq!(
        why(2.0, None, "std_infusion_1.mzML"),
        Some(("name", 1, 0, 0))
    );
    assert_eq!(why(30.0, None, "Syringe.raw"), Some(("name", 1, 0, 0)));
    assert_eq!(
        why(2.0, None, "plate3-FIA-07.mzML"),
        Some(("name", 1, 0, 0))
    );
    assert_eq!(why(2.0, None, "direct_07.mzML"), Some(("name", 1, 0, 0)));
    // words that only contain them
    assert_eq!(why(2.0, None, "sofia_01.mzML"), None);
    assert_eq!(why(2.0, None, "undirected.mzML"), None);
    assert_eq!(
        why(2.0, Some(false), "a.raw"),
        Some(("method_without_lc", 1, 0, 0))
    );
    // the pump of another maker, an LC in the method, a file that does not say
    assert_eq!(why(20.0, Some(false), "a.raw"), None);
    assert_eq!(why(2.0, Some(true), "a.raw"), None);
    assert_eq!(why(2.0, None, "a.mzML"), None);
}

/// A cascade infusion: 90 MS1 scans over the run and, between the surveys, MSn scans down to MS8; each tree node (a path of fixed
/// precursors) is held for its own stretch of time at two energies, so there are more than 64 distinct keys.
fn deep_cascade() -> Vec<Scan> {
    let mut v = vec![];
    let mut rt = 0.0;
    let mut paths: Vec<Vec<f64>> = vec![vec![317.2]];
    for level in 3..=8 {
        let last = paths
            .iter()
            .filter(|p| p.len() == level - 2)
            .cloned()
            .collect::<Vec<_>>();
        for (i, p) in last.iter().enumerate() {
            for b in 0..2 {
                let mut q = p.clone();
                q.push(300.0 - level as f64 * 20.0 - (i * 2 + b) as f64 * 3.0);
                paths.push(q);
            }
        }
    }
    for (n, p) in paths.iter().enumerate() {
        for ce in [30.0, 35.0] {
            if n % 3 == 0 {
                v.push(ms1(rt));
            }
            for _ in 0..12 {
                rt += 0.01;
                let stages: Vec<(f64, f64)> = p.iter().map(|m| (*m, ce)).collect();
                v.push(msn(rt, &stages));
            }
        }
    }
    v
}

#[test]
fn a_deep_cascade_with_many_nodes_is_an_infusion() {
    let v = deep_cascade();
    let keys: std::collections::HashSet<String> = v
        .iter()
        .filter(|s| s.level > 1)
        .map(|s| key(s, false))
        .collect();
    assert!(keys.len() > 64, "{}", keys.len());
    let got = infusione(&v, None, "Infusione_Timololo.mzML");
    assert!(got.is_some(), "no infusion");
    assert!(shown(&v, None, "x.mzML").is_some());
}

#[test]
fn one_fixed_precursor_over_an_lc_run_is_not_an_infusion() {
    // a targeted MS2 of a standard (one precursor, one energy, every scan the same key) is an LC run
    let v: Vec<Scan> = (0..300)
        .map(|i| msn(i as f64 * 0.03, &[(243.0, 25.0)]))
        .collect();
    assert_eq!(infusione(&v, None, "BTZ_std_10ppm.mzML"), None);
    assert!(shown(&v, None, "BTZ_std_10ppm.mzML").is_none());
    // the same structure in a file that says infusion in its name keeps the hint, with its reason
    let n = infusione(&v, None, "BTZ_infusion.mzML").unwrap();
    assert_eq!(n.reason, "name");
}

#[test]
fn srm_scans_cycling_over_transitions_are_an_mrm_run_not_an_infusion() {
    // a triple quadrupole LC-SRM run: transitions cycle, and its method has no LC module (the method says `lc = false`)
    let cycled = |filter: &str| -> Vec<Scan> {
        (0..300)
            .map(|i| Scan {
                filter: filter.to_string(),
                ..msn(i as f64 * 0.01, &[([200.0, 300.0, 400.0][i % 3], 20.0)])
            })
            .collect()
    };
    let srm = cycled("+ c ESI SRM ms2 200.000 [100.0-100.1]");
    assert_eq!(infusione(&srm, Some(false), "run.raw"), None);
    assert_eq!(infusione(&srm, None, "infusion_run.raw"), None);
    // the same structure with ordinary product-ion scans still takes the method's word
    let plain = cycled("+ c ESI Full ms2 200.000 [50.0-250.0]");
    assert_eq!(
        infusione(&plain, Some(false), "run.raw").map(|m| m.reason),
        Some("method_without_lc")
    );
}

/// A DIA run: `windows` isolation windows of `width` m/z, side by side, after each MS1, for `minutes`.
fn dia(width: f64, windows: usize, minutes: f64) -> Vec<Scan> {
    let mut v = vec![];
    for c in 0..60 {
        let rt = c as f64 * minutes / 60.0;
        v.push(ms1(rt));
        for w in 0..windows {
            let lo = 400.0 + width * w as f64;
            let mut s = msn(rt + 0.001 * (w + 1) as f64, &[(lo + width / 2.0, 25.0)]);
            s.iso = Some((lo, lo + width));
            v.push(s);
        }
    }
    v
}

#[test]
fn the_name_of_a_dia_run_does_not_make_an_infusion_of_it() {
    for (width, windows) in [(20.0, 20), (2.0, 60)] {
        let run = dia(width, windows, 15.0);
        for name in ["x_direct_wash.raw", "qualifiant.mzML", "blank.raw"] {
            assert_eq!(infusione(&run, None, name), None, "{name} {width}");
        }
        // the plain word still counts, and so does a short run with any of them
        for name in ["infusion_1.raw", "syringe.mzML"] {
            assert_eq!(infusione(&run, None, name).unwrap().reason, "name");
        }
        let short = dia(width, windows, 1.0);
        let n = infusione(&short, None, "x_direct.raw").unwrap();
        assert_eq!(n.reason, "name");
    }
}

/// Each pair of precursors is measured in its own minute of the gradient, two scans after each survey.
#[test]
fn a_scheduled_prm_is_not_an_infusion_for_a_method_without_lc() {
    let run = |turns: bool| -> Vec<Scan> {
        let mut v = vec![];
        for (k, m) in [301.1, 455.3, 512.8].into_iter().enumerate() {
            for i in 0..40 {
                let rt = 1.0 + 4.0 * k as f64 + 0.025 * f64::from(i);
                v.push(ms1(rt));
                v.push(msn(rt + 0.01, &[(m, 27.0)]));
                v.push(msn(rt + 0.02, &[(m + if turns { 5.0 } else { 0.0 }, 27.0)]));
            }
        }
        v
    };
    assert_eq!(infusione(&run(true), Some(false), "run_t10.raw"), None);
    // one ion after the other, never in turns: the word of the method stands
    let single = infusione(&run(false), Some(false), "run_t10.raw").unwrap();
    assert_eq!(single.reason, "method_without_lc");
}
