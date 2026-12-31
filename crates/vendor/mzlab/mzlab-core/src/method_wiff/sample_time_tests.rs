//! The rows of `SampleTable` (invented values).
use super::*;

/// A table with one row for each (number, start time, batch name).
fn table(rows: &[(u16, u32, &str)]) -> Vec<u8> {
    let mut b = vec![0u8; ROWS_AT];
    b[4] = 4;
    b.extend((rows.len() as u16).to_le_bytes());
    for (n, time, batch) in rows {
        b.extend([0u8; 4]);
        b.extend(n.to_le_bytes());
        b.extend(0x34u16.to_le_bytes());
        b.extend([0u8; 10]);
        b.extend(time.to_le_bytes());
        b.extend([0, 0, 0, 0, 1, 0]);
        let text: Vec<u8> = batch.encode_utf16().flat_map(u16::to_le_bytes).collect();
        b.extend((text.len() as u16).to_le_bytes());
        b.extend(text);
    }
    b
}

// 2025-03-04 09:10:11 and 24 minutes later
const FIRST: u32 = 1_741_079_411;
const SECOND: u32 = FIRST + 24 * 60;

#[test]
fn each_sample_has_the_time_of_its_own_row() {
    let b = table(&[(1, FIRST, ""), (3, SECOND, "")]);
    assert_eq!(start(&b, 1), Some(FIRST));
    assert_eq!(start(&b, 3), Some(SECOND));
    assert_eq!(start(&b, 2), None);
    assert_eq!(timestamp(i64::from(SECOND)), "2025-03-04T09:34:11");
}

#[test]
fn the_rows_of_the_oldest_files_count_from_zero() {
    let b = table(&[(0, FIRST, ""), (1, SECOND, "")]);
    assert_eq!(start(&b, 1), Some(FIRST));
    assert_eq!(start(&b, 2), Some(SECOND));
    assert_eq!((start(&b, 0), start(&b, 3)), (None, None));
}

#[test]
fn the_batch_name_of_sciex_os_moves_the_next_row() {
    let b = table(&[(1, FIRST, "Batch A"), (2, SECOND, "Batch A")]);
    assert_eq!(start(&b, 2), Some(SECOND));
}

#[test]
fn a_short_table_or_a_row_without_a_time_states_nothing() {
    let b = table(&[(1, FIRST, ""), (2, SECOND, "")]);
    for len in 0..b.len() {
        let _ = start(&b[..len], 2);
    }
    assert_eq!(start(&b[..b.len() - 1], 2), None);
    assert_eq!(start(&table(&[(1, 0, "")]), 1), None);
}
