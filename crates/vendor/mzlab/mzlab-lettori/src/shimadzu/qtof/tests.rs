//! Unit tests on invented bytes: the message reader, the runs of a profile, the calibration line. Whole files: `tests/shimadzu_qtof.rs`.
use super::params::{round4, Event};
use super::pb::Message;
use super::points::{centroids, profile, record, Head, HEAD};

#[test]
fn a_message_gives_its_fields_and_a_cut_one_is_none() {
    // field 1 = 300, field 2 = "ab", field 3 = 1.5
    let mut b = vec![0x08, 0xAC, 0x02, 0x12, 2, b'a', b'b', 0x19];
    b.extend(1.5f64.to_le_bytes());
    let m = Message::of(&b).unwrap();
    assert_eq!(m.int(1), Some(300));
    assert_eq!(m.double(3), Some(1.5));
    assert_eq!(m.int(2), None);
    assert!(Message::of(&b[..b.len() - 1]).is_none());
    assert!(Message::of(&[0x08]).is_none());
    // a varint longer than 64 bits
    assert!(Message::of(&[0xFF; 12]).is_none());
}

fn head(blocks: (u64, u64), width: usize) -> Head {
    Head {
        cycle: 1,
        scan_index: 0,
        size: 0,
        event: 1,
        level: 1,
        profile: true,
        width,
        window: (0, 511),
        blocks,
    }
}

fn runs(words: &[u32]) -> Vec<u8> {
    let mut b = vec![0u8; 32];
    for w in words {
        b.extend(&w.to_le_bytes()[..3]);
    }
    b
}

#[test]
fn a_stretch_of_equal_bins_gives_its_ends() {
    // 10 empty bins, 4 bins of 7, 2 bins (5 and 6), then empty to 512
    let equal = |n: u32, y: u32| 0x80_0000 | y << 8 | (n - 1);
    let b = runs(&[
        equal(10, 0),
        equal(4, 7),
        1,
        5,
        6,
        equal(256, 0),
        equal(240, 0),
    ]);
    let (points, sum) = profile(&head((0, 1), 3), &b).unwrap();
    assert_eq!(sum, 4 * 7 + 5 + 6);
    let want = [(9, 0), (10, 7), (13, 7), (14, 5), (15, 6), (16, 0)];
    assert_eq!(points, want);
}

#[test]
fn a_profile_that_does_not_fill_its_blocks_or_asks_for_too_many_is_none() {
    let b = runs(&[0x80_0000 | 99]);
    assert!(profile(&head((0, 1), 3), &b).is_none());
    assert!(profile(&head((0, u64::from(u32::MAX)), 3), &b).is_none());
    assert!(profile(&head((1, 0), 3), &b).is_none());
    assert!(profile(&head((0, 1), 2), &b).is_none());
}

#[test]
fn centroids_need_whole_points() {
    let mut b = 9u64.to_le_bytes().to_vec();
    b.extend([3, 1]);
    assert_eq!(centroids(&head((0, 1), 2), &b), Some(vec![(9, 259)]));
    assert!(centroids(&head((0, 1), 2), &b[1..]).is_none());
    assert!(centroids(&head((0, 1), 0), &b).is_none());
}

#[test]
fn a_record_past_the_end_is_none() {
    let mut b = vec![0u8; HEAD];
    b[0x18] = 1;
    assert!(record(&b, 0).is_none());
    assert!(record(&b, u64::MAX).is_none());
    b.push(0);
    assert!(record(&b, 0).is_some());
}

#[test]
fn intensities_and_masses_are_rounded_as_the_maker_does() {
    let e = Event {
        number: 1,
        level: 1,
        negative: false,
        divisor: 200,
        window: (100.0, 200.0),
    };
    assert_eq!([1, 2, 3].map(|y| e.scale(y)), [1, 1, 2]);
    assert_eq!(round4(123.456_78), 123.456_8);
}

#[test]
fn a_group_outside_the_scan_range_is_left_out_of_points_and_sum() {
    let empty = |n: u32| 0x80_0000 | (n - 1);
    let b = runs(&[empty(10), 0, 5, empty(1), 0, 6, empty(256), empty(243)]);
    let mut h = head((0, 1), 3);
    assert_eq!(
        profile(&h, &b),
        Some((vec![(9, 0), (10, 5), (11, 0), (12, 6), (13, 0)], 11))
    );
    h.window = (12, 511);
    assert_eq!(profile(&h, &b), Some((vec![(11, 0), (12, 6), (13, 0)], 6)));
}
