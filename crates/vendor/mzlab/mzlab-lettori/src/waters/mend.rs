//! A `_FUNCnnn.IDX` with a damaged block (zeros of a bad sector, a copy that never finished): the rows around it are whole, and so is the DAT. The scans of a function lie one after the
//! other in the DAT, so the whole rows are the ones where each scan ends at the offset of the next. The others are kept in their place as `lost`, without a time, and counted.

use super::idx::{self, Row};
use mzlab_core::error::Result;
use mzlab_core::readers::Limits;
use std::ops::Range;

/// Rows in a line that show the layout and the width of the records: chance does not link three.
const SURE: usize = 3;
/// The widest record a DAT may hold, in bytes.
const WIDEST: usize = 64;

/// Whether offsets of `rows` go back or lie far past any DAT: a block of the index is damaged, or the rows are read in the wrong layout.
pub(super) fn skewed(rows: &[Row]) -> bool {
    rows.windows(2).any(|w| w[1].offset < w[0].offset) || rows.iter().any(|r| r.offset >> 40 != 0)
}

/// Whether the first rows are zeros that the acquisition did not leave: the first row that is not ends where the next begins only when it is whole and the
/// DAT starts with its scan.
pub(super) fn starts_blank(rows: &[Row]) -> bool {
    let n = rows.iter().take_while(|r| blank(r)).count();
    if n == 0 || n + 1 >= rows.len() {
        return false;
    }
    let (first, next) = (&rows[n], &rows[n + 1]);
    first.offset > 0
        || record(rows).is_some_and(|w| u64::from(first.count).saturating_mul(w) != next.offset)
}

/// Marks as lost the rows at the end of an index whose time is blank: the end of the index was never written, and its scans have no time. In a run only the
/// first scan can be at 0 minutes.
pub(super) fn ends_blank(rows: &mut [Row], dat_len: u64) {
    // the byte of the sign and of the exponent comes last
    let timed = |r: &Row| r.rt.to_bits() >> 24 != 0;
    let n = rows.iter().rposition(timed).map_or(0, |k| k + 1);
    if n == 0 {
        return;
    }
    let (whole, lost) = rows.split_at_mut(n);
    let width = idx::width(whole, dat_len).unwrap_or(0);
    let last = whole[n - 1];
    let at = last.offset + u64::from(last.count).saturating_mul(width);
    lost.fill(Row::unreadable(at.min(dat_len.max(last.offset))));
}

fn blank(r: &Row) -> bool {
    r.offset == 0 && r.count == 0 && r.mark == 0 && r.rt == 0.0
}

/// The rows of the damaged index `b`, and whether it is also cut inside a row; `None` when no run of rows fits the DAT, in either layout.
pub(super) fn mend(b: &[u8], limits: &Limits, dat_len: u64) -> Result<Option<(Vec<Row>, bool)>> {
    let mut best: Option<(usize, Vec<Row>, bool)> = None;
    for step in [idx::A, idx::B] {
        let whole = b.len() - b.len() % step;
        limits.ok_entries((whole / step) as u64)?;
        let mut rows = idx::rows_of(&b[..whole], step);
        let kept = keep(&mut rows, step, dat_len);
        if kept > best.as_ref().map_or(0, |x| x.0) {
            best = Some((kept, rows, whole < b.len()));
        }
    }
    Ok(best.map(|(_, rows, cut)| (rows, cut)))
}

/// Marks as lost the rows out of every run that fits, and says how many are kept (0: none, `rows` as they were).
fn keep(rows: &mut [Row], step: usize, dat_len: u64) -> usize {
    let Some(width) = record(rows) else {
        return 0;
    };
    let end = |r: &Row| r.offset.saturating_add(u64::from(r.count) * width);
    let runs = runs(rows, step, &end);
    let Some(top) = (0..runs.len()).max_by_key(|&i| runs[i].len()) else {
        return 0;
    };
    if runs[top].len() < SURE || rows[runs[top].start].offset > dat_len {
        return 0;
    }
    // the longest run is sure; the others stand when they lie on their side of it, in the DAT and in time
    let before = |a: &Row, b: &Row| end(a) <= b.offset && a.rt <= b.rt;
    let mut whole = vec![false; rows.len()];
    let mut edge = runs[top].start;
    for r in runs[..top].iter().rev() {
        if before(&rows[r.end - 1], &rows[edge]) {
            whole[r.clone()].fill(true);
            edge = r.start;
        }
    }
    let mut edge = runs[top].end - 1;
    for r in &runs[top + 1..] {
        if before(&rows[edge], &rows[r.start]) {
            whole[r.clone()].fill(true);
            edge = r.end - 1;
        }
    }
    whole[runs[top].clone()].fill(true);
    // a lost row takes the end of the whole one before it: the extent of that scan stays its own
    let mut at = 0;
    for (r, stays) in rows.iter_mut().zip(&whole) {
        if *stays {
            at = end(r);
        } else {
            *r = Row::unreadable(at);
        }
    }
    whole.iter().filter(|w| **w).count()
}

/// The runs of rows where each scan ends at the offset of the next. Next to a damaged block one row is left out, the one the block may have touched
/// with its offset still whole: the last before it in the layout with the offset first, the first after it in the one with the offset last.
fn runs(rows: &[Row], step: usize, end: &dyn Fn(&Row) -> u64) -> Vec<Range<usize>> {
    let follows = |w: &[Row]| {
        end(&w[0]) == w[1].offset && w[0].rt >= 0.0 && w[1].rt >= w[0].rt && !w.iter().any(blank)
    };
    let mut v = Vec::new();
    let mut from = 0;
    for k in 1..=rows.len() {
        if k < rows.len() && follows(&rows[k - 1..=k]) {
            continue;
        }
        let first = from + usize::from(step == idx::B && from > 0);
        let last = k - usize::from(step == idx::A && k < rows.len());
        if k - from > 1 {
            v.push(first..last);
        }
        from = k;
    }
    v
}

/// The bytes per record most scans have, from their offset to the next.
fn record(rows: &[Row]) -> Option<u64> {
    let mut votes = [0usize; WIDEST + 1];
    for w in rows.windows(2).filter(|w| w[0].count > 0) {
        let count = u64::from(w[0].count);
        let long = w[1].offset.saturating_sub(w[0].offset);
        if long.is_multiple_of(count) && long / count <= WIDEST as u64 {
            votes[(long / count) as usize] += 1;
        }
    }
    let top = (1..=WIDEST).max_by_key(|&w| votes[w])?;
    (votes[top] > 1).then_some(top as u64)
}
