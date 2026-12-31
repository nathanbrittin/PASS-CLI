//! The channels of a scheduled MRM method.

use super::tests::srm;
use super::*;

/// A scheduled method: the same masses in two windows are two transitions, each with the time range of its own trace.
#[test]
fn one_pair_of_masses_in_two_windows_gives_two_transitions_with_their_own_times() {
    let mut chroms = vec![
        srm(0, 230.0, 162.0, 25.0, "first"),
        srm(1, 230.0, 190.0, 18.0, ""),
        srm(2, 230.0, 162.0, 25.0, "second"),
    ];
    let facts = Facts {
        srm_rt: Some((1.0, 9.0)),
        srm_windows: vec![Some((1.0, 3.0)), None, Some((7.0, 9.0))],
        ..Default::default()
    };
    let of = |chroms: &[Chrom]| {
        let c = Channels::da(&[], chroms, &facts, "m.mzML");
        (c.v[0].rt, c.v[1..].to_vec())
    };
    let (tic, v) = of(&chroms);
    assert_eq!(tic, (1.0, 9.0));
    assert_eq!(v[0].group, "srm|2|230.0>162.0||25||");
    assert_eq!(v[2].group, "srm|2|230.0>162.0||25||#2");
    assert_eq!(v[2].id, "srm:230>162@25#2");
    assert_eq!(v[2].label, "MRM 230→162 #2 @25 «second»");
    assert_eq!(
        [v[0].rt, v[1].rt, v[2].rt],
        [(1.0, 3.0), (1.0, 9.0), (7.0, 9.0)]
    );
    // another energy is the second channel of those masses too
    chroms[2].ce = Some(40.0);
    let (_, v) = of(&chroms);
    assert_eq!(
        (v[2].id.as_str(), v[2].group.as_str()),
        ("srm:230>162@40", "srm|2|230.0>162.0||40||#2")
    );
}

/// A method tells two compounds of the same nominal masses apart in the third decimal: two channels, each named by its own
/// masses whatever the order in the file; a second window of one of them is still its `#2`.
#[test]
fn masses_that_differ_in_the_third_decimal_are_two_channels() {
    let chroms = vec![
        srm(0, 230.101, 95.1, 45.0, "one"),
        srm(1, 230.102, 95.1, 45.0, "two"),
        srm(2, 230.102, 95.1, 45.0, "two again"),
        srm(3, 230.101, 80.0, 45.0, "other"),
    ];
    let c = Channels::da(&[], &chroms, &Facts::default(), "m.mzML");
    let groups: Vec<_> = c.v[1..].iter().map(|x| x.group.as_str()).collect();
    assert_eq!(
        groups,
        [
            "srm|2|230.101>95.1||45||",
            "srm|2|230.102>95.1||45||",
            "srm|2|230.102>95.1||45||#2",
            "srm|2|230.1>80.0||45||",
        ]
    );
}
