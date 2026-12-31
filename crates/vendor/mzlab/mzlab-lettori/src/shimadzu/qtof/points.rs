//! One scan of `QTFL RawData`: a 64-byte head and its data, the centroids (times of flight, then intensities) or the profile (runs of bins).

/// The head of a scan record.
pub(super) const HEAD: usize = 64;
/// Bins of one block of a profile.
const BLOCK: u64 = 512;
/// The most blocks of a profile (a scan has some hundreds): what a damaged head can ask for stays small.
const MAX_BLOCKS: u64 = 1 << 14;

#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Head {
    /// Number of the cycle, from 1.
    pub cycle: u32,
    pub scan_index: u32,
    pub size: usize,
    pub event: u16,
    pub level: u16,
    pub profile: bool,
    /// Bytes of a value.
    pub width: usize,
    /// First and last bin of the scan range.
    pub window: (u64, u64),
    /// First and last block of the profile.
    pub blocks: (u64, u64),
}

fn u16_at(b: &[u8], at: usize) -> Option<u16> {
    Some(u16::from_le_bytes(b.get(at..at + 2)?.try_into().ok()?))
}

pub(super) fn u32_at(b: &[u8], at: usize) -> Option<u32> {
    Some(u32::from_le_bytes(
        b.get(at..at.checked_add(4)?)?.try_into().ok()?,
    ))
}

pub(super) fn u64_at(b: &[u8], at: usize) -> Option<u64> {
    Some(u64::from_le_bytes(
        b.get(at..at.checked_add(8)?)?.try_into().ok()?,
    ))
}

fn little(b: &[u8]) -> u32 {
    b.iter().rev().fold(0, |v, &c| v << 8 | u32::from(c))
}

/// The head at `at` of a data stream and the bytes of the scan after it; `None` when they are not all in the stream.
pub(super) fn record(stream: &[u8], at: u64) -> Option<(Head, &[u8])> {
    let b = stream.get(usize::try_from(at).ok()?..)?;
    let h = b.get(..HEAD)?;
    let word = |at| u32_at(h, at).map(u64::from);
    let head = Head {
        cycle: u32_at(h, 0)?,
        scan_index: u32_at(h, 0x14)?,
        size: u32_at(h, 0x18)? as usize,
        event: u16_at(h, 0x1C)?,
        level: u16_at(h, 0x1E)?,
        profile: u16_at(h, 0x22)? == 1,
        width: usize::from(h[0x24]),
        window: (word(0x28)?, word(0x2C)?),
        blocks: (word(0x30)?, word(0x34)?),
    };
    Some((head, b.get(HEAD..HEAD.checked_add(head.size)?)?))
}

/// The centroids: raw times of flight and raw intensities.
pub(super) fn centroids(h: &Head, b: &[u8]) -> Option<Vec<(u64, u32)>> {
    let size = 8 + h.width;
    if !matches!(h.width, 1 | 2 | 4) || !b.len().is_multiple_of(size) {
        return None;
    }
    let (times, values) = b.split_at(b.len() / size * 8);
    Some(
        times
            .chunks_exact(8)
            .zip(values.chunks_exact(h.width))
            .map(|(t, y)| (u64_at(t, 0).unwrap_or(0), little(y)))
            .collect(),
    )
}

/// A group of bins with ions being read: where the points before it end and the sum of its raw intensities.
struct Group {
    start: u64,
    before: usize,
    sum: u64,
}

/// The points of a profile, as bins and raw intensities, and the sum of the raw intensities (the file keeps it, so a damaged scan is told). Each group of
/// bins with ions is between two empty bins, a stretch of equal ones gives its ends, and a group outside the scan range is neither given nor in the sum.
pub(super) fn profile(h: &Head, b: &[u8]) -> Option<(Vec<(u64, u32)>, u64)> {
    let blocks = h.blocks.1.checked_sub(h.blocks.0)?;
    if blocks > MAX_BLOCKS || h.width != 3 {
        return None;
    }
    let (mut bin, end) = (h.blocks.0 * BLOCK, h.blocks.1 * BLOCK);
    // two bytes for each block, not needed to read the runs
    let mut at = 16 + (2 * blocks as usize).div_ceil(16) * 16;
    let mut word = || {
        let w = b.get(at..at + 3).map(little);
        at += 3;
        w
    };
    let (mut out, mut total) = (Vec::new(), 0);
    let mut group: Option<Group> = None;
    while bin < end {
        let v = word()?;
        let one = v & 0x80_0000 != 0;
        let n = u64::from(if one { v & 0xFF } else { v }) + 1;
        if bin + n > end {
            return None;
        }
        let equal = (v >> 8) & 0x7FFF;
        if one && equal == 0 {
            total += close(&mut out, group.take(), bin, h.window);
            bin += n;
            continue;
        }
        let g = group.get_or_insert_with(|| {
            let before = out.len();
            // the empty bin after the group before is also the one before this group when one bin divides them
            if out.last().is_none_or(|p: &(u64, u32)| p.0 + 1 < bin) {
                out.push((bin.saturating_sub(1), 0));
            }
            Group {
                start: bin,
                before,
                sum: 0,
            }
        });
        for j in 0..n {
            let y = if one { equal } else { word()? };
            g.sum += u64::from(y);
            if !one || j == 0 || j + 1 == n {
                out.push((bin + j, y));
            }
        }
        bin += n;
    }
    total += close(&mut out, group, bin, h.window);
    // what follows is padding
    let rest = b.get(at..).unwrap_or(&[]);
    (rest.iter().all(|&x| x == 0)).then_some((out, total))
}

/// Ends `group` before the empty bin `bin`, and gives its sum; a group outside the scan range is taken away.
fn close(out: &mut Vec<(u64, u32)>, group: Option<Group>, bin: u64, window: (u64, u64)) -> u64 {
    let Some(g) = group else { return 0 };
    if bin <= window.0 || g.start >= window.1 {
        out.truncate(g.before);
        return 0;
    }
    out.push((bin, 0));
    g.sum
}

/// The points of a profile with a point of no ions at each end of the scan range. A group on an edge of the range has points past it: that end is then not
/// added, so the m/z stay in order.
pub(super) fn ranged(points: Vec<(f64, u64)>, (low, high): (f64, f64)) -> (Vec<f64>, Vec<u64>) {
    let first = points.first().is_none_or(|p| p.0 > low).then_some((low, 0));
    let last = points
        .last()
        .is_none_or(|p| p.0 < high)
        .then_some((high, 0));
    first.into_iter().chain(points).chain(last).unzip()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_group_on_an_edge_keeps_the_masses_in_order() {
        let inside = ranged(vec![(101.0, 5)], (100.0, 400.0));
        assert_eq!(inside, (vec![100.0, 101.0, 400.0], vec![0, 5, 0]));
        let edges = vec![(99.9, 0), (100.1, 7), (399.9, 8), (400.1, 0)];
        assert_eq!(
            ranged(edges.clone(), (100.0, 400.0)),
            edges.into_iter().unzip()
        );
        assert_eq!(ranged(Vec::new(), (100.0, 400.0)).0, vec![100.0, 400.0]);
    }

    #[test]
    fn a_group_that_starts_at_the_last_bin_is_not_in_the_scan() {
        let head = Head {
            cycle: 1,
            scan_index: 0,
            size: 0,
            event: 1,
            level: 1,
            profile: true,
            width: 3,
            window: (1, 500),
            blocks: (0, 1),
        };
        // 2 bytes a block padded to 16, 16 bytes before; runs: 2 empty, 1 ion, 497 empty, 1 ion, 11 empty
        let mut b = vec![0u8; 32];
        for v in [
            0x80_0001,
            0x80_0900,
            0x80_0000 | 255,
            0x80_0000 | 240,
            0x80_0500,
            0x80_000A,
        ] {
            b.extend_from_slice(&u32::to_le_bytes(v)[..3]);
        }
        let (points, sum) = profile(&head, &b).unwrap();
        assert_eq!(sum, 9);
        assert_eq!(points, vec![(1, 0), (2, 9), (3, 0)]);
    }
}
