//! When each sample of a `.wiff` was acquired: the start time in its row of `SampleSubtree/SampleTable`, on the clock of the instrument PC.
//! After the 32-byte head: u32 0, u32 0, u16, u16 number of rows. A row is u32 0, u16 number of the sample, u16 flags, 10 bytes, u32 start time
//! (seconds since 1970 of the local clock), 6 bytes, u16 length and text (UTF-16LE: SCIEX OS writes the name of the batch, Analyst nothing).
//! The first Analyst QS programs number the rows from 0.

use super::filetime::timestamp;
use crate::ole::Ole;

const ROWS_AT: usize = 42;
const FIRST_ROW: usize = 44;
/// Bytes of a row up to its text.
const ROW: usize = 30;
/// 1995-01-01, before the first Analyst: a smaller number is not a start time.
const FIRST_YEAR: u32 = 788_918_400;

/// The start time of sample `n` as `YYYY-MM-DDThh:mm:ss`; `None` when the table does not state it.
pub(super) fn acquired(ole: &Ole, n: u32) -> Option<String> {
    start(&ole.read("SampleSubtree/SampleTable")?, n).map(|s| timestamp(i64::from(s)))
}

fn start(b: &[u8], n: u32) -> Option<u32> {
    let u16_at = |at: usize| Some(u16::from_le_bytes(b.get(at..at + 2)?.try_into().ok()?));
    let mut at = FIRST_ROW;
    let n = if u16_at(at + 4)? == 0 {
        n.checked_sub(1)?
    } else {
        n
    };
    for _ in 0..u16_at(ROWS_AT)? {
        let row = b.get(at..at + ROW)?;
        if u32::from(u16_at(at + 4)?) == n {
            let s = u32::from_le_bytes(row[18..22].try_into().ok()?);
            return (s >= FIRST_YEAR).then_some(s);
        }
        at += ROW + usize::from(u16_at(at + 28)?);
    }
    None
}

#[cfg(test)]
#[path = "sample_time_tests.rs"]
mod tests;
