//! What a scan experiment takes from its method: the scanned range and the isolation window.

use super::*;

#[test]
fn a_scan_experiment_takes_the_range_of_its_method_and_an_mrm_one_none() {
    let experiment = |index, kind| methodinfo::Experiment {
        index,
        period: 0,
        kind,
        damaged: Vec::new(),
        fill: None,
        q1_resolution: None,
    };
    let scan = methodinfo::Kind::Scan {
        range: Some([110.0, 640.5]),
        ce: vec![25.0],
        ces: Vec::new(),
        dp: Vec::new(),
        precursor: None,
        code: None,
    };
    let method = Method {
        experiments: vec![
            experiment(0, scan),
            experiment(1, methodinfo::Kind::Mrm(Vec::new())),
        ],
        ..Method::default()
    };
    let mut all = vec![Experiment::default(); 2];
    activation(&mut all, &Some(method));
    let ranges: Vec<_> = all.iter().map(|e| e.range).collect();
    assert_eq!(ranges, [Some([110.0, 640.5]), None]);
}

#[test]
fn the_isolation_window_follows_the_resolution_of_q1() {
    let half = |code, q1| {
        half_width(&Experiment {
            code: Some(code),
            q1,
            ..Experiment::default()
        })
    };
    let codes = [None, Some(0), Some(1), Some(2), Some(3), Some(9)];
    let of = |code| codes.map(|q1| half(code, q1));
    assert_eq!(
        of(CODE_TOF_MSMS),
        [Some(0.5), Some(1.0), Some(0.5), Some(0.25), Some(2.0), None]
    );
    let trap = [
        Some(0.35),
        Some(1.0),
        Some(0.35),
        Some(0.25),
        Some(2.0),
        None,
    ];
    assert_eq!(of(CODE_PRODUCT), trap);
    assert_eq!(of(CODE_PRODUCT_ION), trap);
    // the resolution of Q1 says nothing of the ion Q3 stays on
    assert_eq!(of(modes::CODE_PRECURSOR_ION), [Some(0.35); 6]);
}
