//! The kind of a run from invented scan tables: DDA, DIA (wide and narrow windows), PRM and plain MS2.
use super::*;

fn ms2(rt: f64, centre: f64, width: f64, parent: bool) -> Scan {
    Scan {
        level: 2,
        rt,
        precursor: Some(centre),
        iso: Some((centre - width / 2.0, centre + width / 2.0)),
        parent: parent.then_some(1),
        ..Default::default()
    }
}

/// `cycles` cycles over `centres`, one scan per centre, a cycle every 0.1 min.
fn cycle(centres: &[f64], width: f64, cycles: usize, parent: bool) -> Vec<Scan> {
    (0..cycles)
        .flat_map(|c| {
            centres
                .iter()
                .map(move |m| ms2(c as f64 * 0.1, *m, width, parent))
                .collect::<Vec<_>>()
        })
        .collect()
}

fn kind(survey: bool, v: &[Scan]) -> Option<(&'static str, &'static str)> {
    classify(survey, &v.iter().collect::<Vec<_>>())
}

#[test]
fn wide_windows_cycling_are_dia_even_when_tied_to_a_survey() {
    let v = cycle(&[400.0, 420.0, 440.0, 460.0], 20.0, 20, true);
    assert_eq!(kind(true, &v), Some(("DIA", "wide_windows_cycling")));
}

#[test]
fn narrow_windows_that_tile_the_range_are_dia() {
    let centres: Vec<f64> = (0..12).map(|i| 400.0 + 3.0 * i as f64).collect();
    let v = cycle(&centres, 3.0, 10, true);
    assert_eq!(kind(true, &v), Some(("DIA", "tiled_windows_cycling")));
}

#[test]
fn a_precursor_list_cycling_over_the_run_is_prm_with_or_without_survey() {
    let v = cycle(&[301.1, 455.3, 512.8, 689.4], 2.0, 40, false);
    assert_eq!(kind(false, &v), Some(("PRM", "precursor_list_cycling")));
    let tied = cycle(&[301.1, 455.3, 512.8, 689.4], 2.0, 40, true);
    assert_eq!(kind(true, &tied), Some(("PRM", "precursor_list_cycling")));
}

/// A triple quadrupole that alternates a full scan and the product ions of one ion: no scan was picked from the survey.
#[test]
fn one_ion_in_many_scans_is_the_ion_of_the_method() {
    for tied in [false, true] {
        let v = cycle(&[512.8, 512.8], 1.0, 30, tied);
        assert_eq!(kind(tied, &v), Some(("PRM", "precursor_list_cycling")));
    }
    // a few scans of one ion tied to a survey can be an excerpt of a DDA run
    let few = cycle(&[512.8], 1.0, 8, true);
    assert_eq!(kind(true, &few), Some(("DDA", "tied_to_survey")));
}

#[test]
fn a_dda_run_stays_dda_and_untied_scans_stay_ms2() {
    let v: Vec<Scan> = (0..60)
        .map(|i| ms2(i as f64 * 0.05, 300.0 + 7.3 * i as f64, 2.0, true))
        .collect();
    assert_eq!(kind(true, &v), Some(("DDA", "tied_to_survey")));
    let untied: Vec<Scan> = (0..60)
        .map(|i| ms2(i as f64 * 0.05, 300.0 + 7.3 * i as f64, 2.0, false))
        .collect();
    assert_eq!(kind(true, &untied), Some(("MS2", "no_rule")));
}

#[test]
fn a_dda_run_cut_in_time_stays_dda_though_its_first_scans_lost_their_survey() {
    // the background ions of a sparse run come back all the time: over 5 scans per centre, as in a precursor list
    let mut v: Vec<Scan> = (0..300)
        .map(|i| {
            let ion = if i % 8 == 0 {
                310.0 + 2.7 * i as f64
            } else {
                301.0 + 11.3 * (i % 7) as f64
            };
            ms2(i as f64 * 0.01, ion, 2.0, i >= 2)
        })
        .collect();
    assert_eq!(kind(true, &v), Some(("DDA", "tied_to_survey")));
    let survey = Scan {
        level: 1,
        ..Default::default()
    };
    assert!(of_file(&[&survey], &v.iter().collect::<Vec<_>>()).1);
    // a scan without its survey in the middle of the run is no cut
    v[150].parent = None;
    assert_eq!(kind(true, &v), Some(("PRM", "precursor_list_cycling")));
}

#[test]
fn scans_without_windows_have_no_rule() {
    let v = vec![Scan {
        level: 2,
        ..Default::default()
    }];
    assert_eq!(kind(true, &v), None);
    // each after a survey scan, but nothing was picked from it: no DDA
    let all_ions = Scan {
        parent: Some(1),
        ..v[0].clone()
    };
    let survey = Scan {
        level: 1,
        ..Default::default()
    };
    assert_eq!(of_file(&[&survey], &[&all_ions, &all_ions]), (None, false));
}

#[test]
fn srm_scans_of_a_triple_quadrupole_are_not_prm() {
    let v: Vec<Scan> = cycle(&[301.1, 455.3], 0.7, 40, false)
        .into_iter()
        .map(|s| Scan {
            filter: "+ c ESI SRM ms2 301.100 [200.000-200.010]".into(),
            ..s
        })
        .collect();
    let all: Vec<&Scan> = v.iter().collect();
    assert_eq!(of_file(&[], &all), (None, false));
}

#[test]
fn mode_is_one_word_for_every_part_of_a_file() {
    // a DDA file: both parts are `dda`, a DIA or PRM file the same, whatever the part's kind
    assert_eq!(mode("full", true, &["MS1", "DDA"], false, true), "dda");
    assert_eq!(mode("ms2", true, &["MS1", "DDA"], false, true), "dda");
    assert_eq!(mode("full", false, &["MS1", "DIA"], false, true), "dia");
    assert_eq!(mode("ms2", false, &["MS1", "PRM"], false, true), "prm");
    // a cycling precursor list on a low-resolution instrument is a product-ion scan; scans with no isolation window stay MS2
    assert_eq!(mode("ms2", false, &["PRM"], false, false), "ms2");
    assert_eq!(mode("ms2", false, &["MS1", "AIF"], false, true), "ms2");
    // the parts of an ordinary mixed file stay what they are
    assert_eq!(mode("full", false, &["MS1", "MS2"], false, true), "full");
    assert_eq!(mode("ms2", false, &["MS1", "MS2"], false, true), "ms2");
    assert_eq!(mode("ms2", false, &["EPI"], false, false), "ms2");
    assert_eq!(mode("ms2", false, &["PREC"], false, false), "scan");
    assert_eq!(mode("ms2", false, &["NL"], false, false), "scan");
    assert_eq!(mode("ms2", false, &["MSn"], false, true), "msn");
    // SIM only when every MS1 scan is SIM
    assert_eq!(mode("full", false, &["MS1", "SIM"], true, false), "sim");
    assert_eq!(mode("full", false, &["MS1", "SIM"], false, false), "full");
    // kinds without MS scans
    for (k, m) in [
        ("mrm", "mrm"),
        ("infusion", "infusion"),
        ("pda", "uv"),
        ("analog", "analog"),
        ("empty", "empty"),
    ] {
        assert_eq!(mode(k, false, &[], false, false), m);
    }
}

/// Nine runs of the same DDA method: a sample that fills the MS2 slots with different ions (`rich`) and a clean one that picks the same four ions every cycle.
/// Both are DDA; without the instrument's `d` flag the clean one would look like a precursor list.
#[test]
fn a_sparse_dda_run_is_dda_like_its_rich_twin() {
    let flag = |mut v: Vec<Scan>, d: bool| {
        for s in &mut v {
            s.filter = format!(
                "FTMS + p ESI {}Full ms2 {}@hcd30.00 [50.0000-400.0000]",
                if d { "d " } else { "" },
                s.precursor.unwrap_or(0.0)
            );
        }
        v
    };
    let rich: Vec<Scan> = (0..60)
        .map(|i| ms2(i as f64 * 0.05, 300.0 + 7.3 * i as f64, 1.2, true))
        .collect();
    let sparse = cycle(&[301.1, 455.3, 512.8, 689.4], 1.2, 40, true);
    for run in [rich, sparse.clone()] {
        assert_eq!(
            kind(true, &flag(run, true)),
            Some(("DDA", "tied_to_survey"))
        );
    }
    // the same scans with no flag keep the structural rule: a cycling list is PRM
    assert_eq!(
        kind(true, &flag(sparse, false)),
        Some(("PRM", "precursor_list_cycling"))
    );
}

/// A DDA run whose picks fill the mass range with no big gap tiles it like DIA windows; the `d` flag on every scan keeps it DDA, the same scans without it are DIA.
#[test]
fn a_dense_dda_run_is_dda_by_the_flag_and_dia_without_it() {
    let flag = |mut v: Vec<Scan>, d: bool| {
        for s in &mut v {
            s.filter = format!(
                "FTMS + p ESI {}Full ms2 {}@hcd30.00 [50.0000-400.0000]",
                if d { "d " } else { "" },
                s.precursor.unwrap_or(0.0)
            );
        }
        v
    };
    let centres: Vec<f64> = (0..12).map(|i| 400.0 + 3.0 * i as f64).collect();
    let dense = cycle(&centres, 3.0, 10, true);
    assert_eq!(
        kind(true, &flag(dense.clone(), true)),
        Some(("DDA", "tied_to_survey"))
    );
    assert_eq!(
        kind(true, &flag(dense, false)),
        Some(("DIA", "tiled_windows_cycling"))
    );
}

/// A file cut to one or two cycles is what it was cut from: wide windows that tile the range, or one as wide as MSe, are no DDA.
#[test]
fn a_short_excerpt_of_a_wide_window_run_is_dia() {
    let dia = Some(("DIA", "wide_windows_cycling"));
    let swath: Vec<f64> = (0..20).map(|i| 412.0 + 24.0 * i as f64).collect();
    for cycles in [1, 2] {
        assert_eq!(kind(true, &cycle(&swath, 25.0, cycles, true)), dia);
        assert_eq!(kind(true, &cycle(&[600.0], 1100.0, cycles, true)), dia);
    }
    // 5 m/z windows whose edges are rounded in the file
    assert_eq!(kind(true, &cycle(&[402.5, 460.0], 4.9999, 4, true)), dia);
    // a few wide-ish picks far apart stay DDA
    let picks = cycle(&[301.1, 455.3, 512.8], 8.0, 1, true);
    assert_eq!(kind(true, &picks), Some(("DDA", "tied_to_survey")));
}

/// A Q-TOF that isolates 5 m/z around each ion it picks and measures it a few times while it elutes: no DIA, though the windows are as wide.
#[test]
fn wide_picks_that_come_and_go_with_the_sample_are_dda() {
    let eluting: Vec<Scan> = (0..30)
        .flat_map(|i| {
            (0..6).map(move |k| {
                let rt = 1.0 + 0.3 * i as f64 + 0.02 * k as f64;
                ms2(rt, 200.0 + 31.7 * i as f64, 5.0, true)
            })
        })
        .collect();
    assert_eq!(kind(true, &eluting), Some(("DDA", "tied_to_survey")));
    // the same windows measured at every cycle are a DIA method with gaps
    let centres: Vec<f64> = (0..30).map(|i| 200.0 + 31.7 * i as f64).collect();
    let dia = Some(("DIA", "wide_windows_cycling"));
    assert_eq!(kind(true, &cycle(&centres, 5.0, 6, true)), dia);
}

#[test]
fn a_waters_mse_has_no_window_and_is_dia() {
    let scan = |filter: &str| Scan {
        level: 2,
        filter: filter.into(),
        parent: Some(1),
        ..Default::default()
    };
    let mse = vec![scan("function 2 MSe"); 4];
    assert_eq!(kind(true, &mse), Some(("DIA", "mse_whole_range")));
    assert_eq!(kind(false, &mse), None);
    let mut mixed = mse;
    mixed.push(scan("function 4 MS/MS"));
    assert_eq!(kind(true, &mixed), None);
    assert_eq!(kind(true, &[scan("function 2")]), None);
}

/// Pairs of precursors, each pair in its own time window of 1 min in a run of 12 min, as a scheduled PRM.
fn scheduled(d: bool) -> Vec<Scan> {
    let mut v = Vec::new();
    for (k, pair) in [[301.1, 306.1], [455.3, 460.3], [512.8, 517.8]]
        .iter()
        .enumerate()
    {
        for i in 0..20 {
            for m in pair {
                let mut s = ms2(1.0 + 4.0 * k as f64 + 0.05 * i as f64, *m, 1.2, true);
                s.filter = format!(
                    "FTMS + p NSI {}Full ms2 {m}@hcd27.00 [120.0000-900.0000]",
                    if d { "d " } else { "" }
                );
                v.push(s);
            }
        }
    }
    v
}

#[test]
fn a_scheduled_precursor_list_is_prm_by_its_filters_and_dda_with_the_flag() {
    let v = scheduled(false);
    assert!(!cycling(&v.iter().collect::<Vec<_>>()));
    assert_eq!(kind(true, &v), Some(("PRM", "precursor_list_cycling")));
    assert_eq!(
        kind(true, &scheduled(true)),
        Some(("DDA", "tied_to_survey"))
    );
    // another maker states nothing in a filter: the scans tied to a survey stay DDA
    let mut silent = scheduled(false);
    silent.iter_mut().for_each(|s| s.filter.clear());
    assert_eq!(kind(true, &silent), Some(("DDA", "tied_to_survey")));
}

#[test]
fn centres_at_a_constant_step_are_dia_when_no_width_is_stated() {
    // without a width the scan table gives each window 1 m/z
    let comb: Vec<f64> = (0..12).map(|i| 200.0 + 30.0 * f64::from(i)).collect();
    let mut centres = comb.clone();
    centres[0] += 0.5;
    let v = cycle(&centres, 1.0, 6, false);
    assert_eq!(kind(true, &v), Some(("DIA", "tiled_windows_cycling")));
    // a target list is not regular
    let list: Vec<f64> = comb
        .iter()
        .enumerate()
        .map(|(i, m)| m + (i % 3) as f64 * 7.0)
        .collect();
    let v = cycle(&list, 1.0, 6, false);
    assert_eq!(kind(false, &v), Some(("PRM", "precursor_list_cycling")));
}
