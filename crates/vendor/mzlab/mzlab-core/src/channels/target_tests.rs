//! The channels of a precursor list: targets with the same nominal mass, and one target at several energies.

use super::tests::{da, scan};
use super::*;

/// `cycles` cycles over a list of (m/z, energy), a survey scan before each.
fn list(cycles: usize, targets: &[(f64, f64)]) -> Vec<Scan> {
    let mut v = vec![];
    for i in 0..cycles {
        let rt = i as f64 * 0.1;
        v.push(scan(1, rt, &[]));
        for (k, t) in targets.iter().enumerate() {
            v.push(scan(2, rt + 0.001 * (k + 1) as f64, &[*t]));
        }
    }
    v
}

fn ms2(c: &Channels) -> Vec<(&str, &str, &str, u32)> {
    c.v.iter()
        .filter(|x| x.livello == 2)
        .map(|x| (x.id.as_str(), x.label.as_str(), x.group.as_str(), x.n))
        .collect()
}

#[test]
fn targets_with_the_same_nominal_mass_are_a_channel_each() {
    let c = da(&list(
        20,
        &[(300.1512, 28.0), (300.1874, 28.0), (412.2, 28.0)],
    ));
    assert_eq!(
        ms2(&c),
        [
            (
                "ms:ms2 300.151 @cid",
                "MS² 300.151 @CID28",
                "ms|2|300.151|cid|28||",
                20
            ),
            (
                "ms:ms2 300.187 @cid",
                "MS² 300.187 @CID28",
                "ms|2|300.187|cid|28||",
                20
            ),
            ("ms:ms2 412 @cid", "MS² 412 @CID28", "ms|2|412|cid|28||", 20),
        ]
    );
}

#[test]
fn one_target_read_with_a_small_error_or_picked_ions_stay_one_channel() {
    let c = da(&list(20, &[(300.1512, 28.0), (300.1530, 28.0)]));
    assert_eq!(ms2(&c).len(), 1);
    // the ions a DDA run picks do not come back at the same m/z
    let mut v = list(20, &[(300.1512, 28.0)]);
    for i in 0..20 {
        v.push(scan(
            2,
            3.0 + 0.1 * i as f64,
            &[(300.2 + 0.01 * i as f64, 28.0)],
        ));
    }
    assert_eq!(ms2(&da(&v)).len(), 1);
}

#[test]
fn a_list_as_long_as_the_limit_keeps_its_channels_when_two_targets_split() {
    let mut targets: Vec<(f64, f64)> = (0..MAX_KEYS).map(|i| (300.1 + i as f64, 28.0)).collect();
    targets.push((300.2, 28.0));
    let c = da(&list(6, &targets));
    assert_eq!(ms2(&c).len(), MAX_KEYS + 1);
}

#[test]
fn a_target_at_two_energies_names_neither() {
    let c = da(&list(20, &[(300.1, 20.0), (300.1, 40.0)]));
    assert_eq!(
        ms2(&c),
        [("ms:ms2 300 @cid", "MS² 300 @CID", "ms|2|300|cid|||", 40)]
    );
}

#[test]
fn precursors_isolated_together_are_not_written_as_steps() {
    let mut v = list(20, &[(300.2, 28.0)]);
    for i in 0..20 {
        v.push(scan(
            2,
            3.0 + 0.1 * i as f64,
            &[(300.2, 28.0), (412.2, 28.0)],
        ));
    }
    let c = da(&v);
    let labels: Vec<&str> = ms2(&c).iter().map(|x| x.1).collect();
    assert_eq!(labels, ["MS² 300+412 @CID28", "MS² 300 @CID28"]);
}

/// A full-scan run whose lock-mass function is stated as MS2 (a Waters file through msconvert) opens as a full scan, one with a target beside it does not.
#[test]
fn the_lock_mass_function_is_no_targeted_experiment() {
    let mut v = list(20, &[(775.0, 5.0)]);
    let lock = crate::idxread::KINDS.len();
    for s in v.iter_mut().filter(|s| s.level == 2) {
        s.kind = lock as _;
    }
    assert_eq!(da(&v).experiment.proposed, "lc-full");
    v.extend(list(20, &[(412.2, 28.0)]));
    assert_eq!(da(&v).experiment.proposed, "lc-ms2-targeted");
}
