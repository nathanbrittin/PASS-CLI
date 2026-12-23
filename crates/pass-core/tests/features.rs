use pass_core::features::{find, Feature};
use pass_core::preprocess::load_with_raw;
use pass_core::raw::RawStore;
use pass_core::{Params, RawSpectrum, Tolerance};
use std::{fs::File, path::PathBuf};

fn ms1(minutes: f32, height: f32) -> RawSpectrum {
    RawSpectrum {
        ms_level: 1,
        rt_s: minutes * 60.0,
        mz: vec![500.0],
        intensity: vec![height],
        ..Default::default()
    }
}

fn ms2(minutes: f32, precursor_mz: f32, charge: u8, tic: f32) -> RawSpectrum {
    RawSpectrum {
        ms_level: 2,
        rt_s: minutes * 60.0,
        precursor_mz,
        charge,
        tic,
        mz: vec![100.0],
        intensity: vec![tic],
        ..Default::default()
    }
}

fn run() -> RawStore {
    let mut raw = RawStore::default();
    for spectrum in [
        ms1(1.0, 10.0),
        ms1(1.5, 50.0),
        ms2(1.5, 500.0, 1, 5.0), // 2
        ms1(2.0, 100.0),
        ms2(2.0, 500.008, 1, 9.0), // 4: within 0.01 Da of the first
        ms2(2.0, 500.0, 2, 1.0),   // 5: another charge
        ms1(3.0, 5.0),
        ms1(4.5, 1.0),
        ms2(5.0, 500.0, 1, 3.0), // 8: the same ion, 3 min later
        ms1(5.0, 30.0),
        ms2(5.0, 700.0, 1, 3.0), // 10: an ion no MS1 spectrum shows
        ms2(5.0, 0.0, 1, 3.0),   // no precursor: in no feature
    ] {
        raw.push(&spectrum).unwrap();
    }
    raw
}

/// `(rt_apex, apex_intensity, charge, scans, best_scan)`.
fn rows(features: &[Feature]) -> Vec<(f32, f32, u8, Vec<u32>, u32)> {
    features
        .iter()
        .map(|f| (f.rt_apex, f.apex_intensity, f.charge, f.scans.clone(), f.best_scan))
        .collect()
}

#[test]
fn ms2_scans_are_grouped_by_ion_and_retention_time() {
    let raw = run();
    let features = find(&raw, Tolerance::default(), 1.0).unwrap();
    assert_eq!(
        rows(&features),
        [
            (2.0, 100.0, 2, vec![5], 5),
            (2.0, 100.0, 1, vec![2, 4], 4),
            (5.0, 30.0, 1, vec![8], 8),
            (5.0, 0.0, 1, vec![10], 10),
        ]
    );
    assert_eq!(features[1].precursor_mz, 500.008);
    assert!(features
        .iter()
        .all(|f| f.blank_intensity.is_none() && f.fold_change().is_none()));
    assert_eq!(features, find(&raw, Tolerance::default(), 1.0).unwrap());

    // A window that bridges the 3 min gap chains all three scans.
    let chained = find(&raw, Tolerance::default(), 3.0).unwrap();
    assert!(chained.iter().any(|f| f.scans == [2, 4, 8] && f.rt_apex == 2.0));

    for window in [-1.0, f32::NAN] {
        assert!(find(&raw, Tolerance::default(), window).is_err(), "{window}");
    }
}

#[test]
fn two_features_of_one_ion_never_share_an_apex() {
    let mut raw = RawStore::default();
    for spectrum in [
        ms2(1.5, 500.0, 1, 9.0),
        ms1(2.0, 1000.0),
        ms1(3.0, 40.0),
        ms2(3.2, 500.0, 1, 3.0),
        ms1(3.2, 20.0),
    ] {
        raw.push(&spectrum).unwrap();
    }
    // The second scan's window of 1.4 min alone would reach the first peak at 2 min.
    let features = find(&raw, Tolerance::default(), 1.4).unwrap();
    assert_eq!(
        rows(&features),
        [(2.0, 1000.0, 1, vec![0], 0), (3.0, 40.0, 1, vec![3], 3)]
    );
}

#[test]
fn every_ms2_scan_of_a_reference_run_is_in_exactly_one_feature() {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../tests/data/BSA1.mzML");
    let params = Params::default();
    let (_, raw) = load_with_raw(File::open(path).unwrap(), None::<&[u8]>, &params).unwrap();
    let features = find(&raw, params.ms1.tolerance, 1.0).unwrap();

    let mut grouped: Vec<u32> = features.iter().flat_map(|f| f.scans.iter().copied()).collect();
    grouped.sort_unstable();
    let scans = raw.scans();
    let expected: Vec<u32> = (0..raw.len() as u32)
        .filter(|&i| scans.level[i as usize] == 2 && scans.precursor_mz[i as usize] > 0.0)
        .collect();
    assert_eq!(grouped, expected);
    assert!(features.len() < expected.len());
    assert!(features.is_sorted_by(|a, b| a.rt_apex <= b.rt_apex));
    assert!(features.iter().all(|f| f.scans.contains(&f.best_scan)));
    assert!(features.iter().any(|f| f.apex_intensity > 0.0));
}
