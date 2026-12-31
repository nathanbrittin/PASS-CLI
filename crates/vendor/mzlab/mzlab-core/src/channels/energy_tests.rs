//! The channels of the MS2 scans with no precursor (MSe, all-ion): one for each energy of the turn.

use super::tests::{da, scan};
use super::*;

/// An all-ion file: MS1, then one MS2 scan with no precursor for each energy of the turn.
fn all_ion(
    cycles: usize,
    energy: impl Fn(usize) -> Vec<Option<f64>>,
    act: Option<&str>,
) -> Channels {
    let mut scans = vec![];
    for i in 0..cycles {
        let rt = i as f64 * 0.1;
        scans.push(scan(1, rt, &[]));
        for (k, e) in energy(i).into_iter().enumerate() {
            scans.push(Scan {
                collision_energy: e,
                act: act.map(Into::into),
                ..scan(2, rt + 0.01 * (k + 1) as f64, &[])
            });
        }
    }
    da(&scans)
}

fn ms2(c: &Channels) -> Vec<(&str, &str, &str, u32)> {
    c.v.iter()
        .filter(|x| x.livello == 2)
        .map(|x| (x.id.as_str(), x.label.as_str(), x.group.as_str(), x.n))
        .collect()
}

#[test]
fn all_ion_energies_in_turn_are_a_channel_each() {
    let c = all_ion(20, |_| vec![Some(10.0), Some(40.2)], Some("hcd"));
    assert_eq!(
        ms2(&c),
        [
            ("ms:ms2 @hcd10", "MS² @HCD10", "ms|2||hcd|10||", 20),
            ("ms:ms2 @hcd40", "MS² @HCD40", "ms|2||hcd|40||", 20)
        ]
    );
    // no activation in the file, and one function that writes no energy
    let c = all_ion(20, |_| vec![None, Some(40.0)], None);
    assert_eq!(
        ms2(&c),
        [
            ("ms:ms2", "MS²", "ms|2|||||", 20),
            ("ms:ms2 @40", "MS² @40", "ms|2|||40||", 20)
        ]
    );
}

#[test]
fn one_all_ion_energy_keeps_the_id_and_a_ramp_names_none() {
    let c = all_ion(20, |_| vec![Some(20.0)], Some("hcd"));
    assert_eq!(
        ms2(&c),
        [("ms:ms2 @hcd", "MS² @HCD20", "ms|2||hcd|20||", 20)]
    );
    let c = all_ion(20, |i| vec![Some(10.0 + i as f64)], Some("hcd"));
    assert_eq!(ms2(&c), [("ms:ms2 @hcd", "MS² @HCD", "ms|2||hcd|||", 20)]);
}
