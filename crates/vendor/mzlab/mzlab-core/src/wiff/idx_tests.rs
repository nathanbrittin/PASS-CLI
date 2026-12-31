//! Index rows: offsets past 4 GiB and damaged rows that must place no block. Invented numbers.
use super::{parse, sound, Entry, HEADER, ROW};

fn offsets(all: &[u32]) -> Vec<u64> {
    let mut data = vec![0; HEADER];
    for o in all {
        let mut row = [0; ROW];
        row[..4].copy_from_slice(&o.to_le_bytes());
        data.extend(row);
    }
    parse(&data).iter().map(|e| e.offset).collect()
}

#[test]
fn a_section_of_more_than_4_gib_goes_on() {
    // the zeroed row in the middle places no block and starts nothing again
    let near = u32::MAX - 999;
    let found = offsets(&[0, 3_000_000_000, near, 0, 5_000, 90_000]);
    let turn = 1 << 32;
    let near = u64::from(near);
    assert_eq!(
        found,
        [0, 3_000_000_000, near, 0, turn + 5_000, turn + 90_000]
    );
}

#[test]
fn a_damaged_offset_moves_no_other_row() {
    assert_eq!(offsets(&[100, 7, 200]), [100, 7, 200]);
    assert_eq!(
        offsets(&[100, 3_000_000_000, 200]),
        [100, 3_000_000_000, 200]
    );
}

fn rows(all: &[(u64, u32, f64)]) -> Vec<bool> {
    let entry = |&(offset, size, time_ms)| Entry {
        offset,
        size,
        time_ms,
        tic: 1.0,
        points: 1.0,
        scan: true,
    };
    sound(&all.iter().map(entry).collect::<Vec<_>>())
}

#[test]
fn a_damaged_row_places_no_block() {
    let clean = [(44, 10, 1.0), (54, 1, 2.0), (55, 10, 2.0), (90, 10, 3.0)];
    assert_eq!(rows(&clean), [true; 4]);
    // partly zeroed: offset and time lost, the size left
    let part = [(44, 10, 1.0), (54, 10, 2.0), (0, 10, 0.0), (64, 10, 3.0)];
    assert_eq!(rows(&part), [true, true, false, true]);
    // a run of garbage in the middle, one entry far ahead and one far back
    let far = [
        (44, 10, 1.0),
        (900_000, 10, 2.0),
        (50, 10, 2.5),
        (54, 10, 3.0),
        (64, 10, 4.0),
    ];
    assert_eq!(rows(&far), [true, false, false, true, true]);
    // a time that goes back or runs away, also in the last row
    let time = [
        (44, 10, 4.0),
        (54, 10, 5.0),
        (64, 10, 1.0),
        (74, 10, 6.0),
        (84, 10, 1e300),
    ];
    assert_eq!(rows(&time), [true, true, false, true, false]);
    // `rows` gives every entry a current: one with no block is damaged
    assert_eq!(rows(&[(44, 10, 1.0), (54, 0, 2.0)]), [true, false]);
}
