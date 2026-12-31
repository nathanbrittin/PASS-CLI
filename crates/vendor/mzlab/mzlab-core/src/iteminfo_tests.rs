//! `count_keys` (the counting of `ms2_exps`) finds its keys through a map: the same keys, counts and order as a scan of the list for each key.
use super::*;

/// The counting `ms2_exps` did before the map (`==` on the values), kept to compare.
fn by_scan(ms2: &[&Scan]) -> Vec<KeyCount> {
    let mut cnt: Vec<KeyCount> = vec![];
    for s in ms2 {
        let k = (
            s.precursor.filter(|p| *p != 0.0).map(|p| round(p, 1)),
            s.collision_energy,
        );
        match cnt.iter_mut().find(|(q, _)| *q == k) {
            Some(c) => c.1 += 1,
            None => cnt.push((k, 1)),
        }
    }
    cnt
}

#[test]
fn the_map_counts_the_keys_as_the_scan_of_the_list_did() {
    // -0.0 equals 0.0, a NaN equals nothing, None equals None
    let ce = [None, Some(0.0), Some(-0.0), Some(f64::NAN), Some(30.0)];
    let v: Vec<Scan> = (0..400u32)
        .map(|k| Scan {
            level: 2,
            precursor: match k % 7 {
                0 => None,
                1 => Some(-0.01),
                2 => Some(f64::NAN),
                _ => Some(150.0 + f64::from(k % 37) * 0.37),
            },
            collision_energy: ce[(k % 5) as usize],
            ..Scan::default()
        })
        .collect();
    let r: Vec<&Scan> = v.iter().collect();
    let (got, want) = (count_keys(&r), by_scan(&r));
    assert_eq!(format!("{got:?}"), format!("{want:?}"));
    assert!(got.len() > 100);
}

#[test]
fn centroid_and_profile_events_of_a_single_quadrupole_are_two_experiments() {
    let scan = |k: u32, filter: &str| Scan {
        level: 1,
        polarity: if k % 3 == 1 { -1 } else { 1 },
        profile: k % 3 == 2,
        filter: filter.into(),
        ..Scan::default()
    };
    let cycle = |k: u32| scan(k, &format!("Q1 event {} scan", k % 3 + 1));
    let v: Vec<Scan> = (0..9).map(cycle).collect();
    let parts = file_parts(&v, false);
    let named: Vec<(String, usize)> = parts
        .iter()
        .map(|p| {
            let n = v.iter().filter(|s| matches(s, Some(p))).count();
            (part_label(p, &v), n)
        })
        .collect();
    let want = ["Full Scan pos", "Full Scan neg", "Full Scan profile pos"];
    assert_eq!(named, want.map(|n| (n.to_string(), 3)));
    let tags: Vec<&str> = parts.iter().map(|p| p.tag.as_str()).collect();
    assert_eq!(tags, ["MS1 pos", "MS1 neg", "MS1 profile pos"]);
    // another maker's file that changes the kind of its scans stays one experiment per polarity
    let other: Vec<Scan> = (0..9).map(|k| scan(k, "ITMS + p Full ms")).collect();
    assert_eq!(file_parts(&other, false).len(), 2);
}
