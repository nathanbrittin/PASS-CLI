//! `.dat`: a block for each scan of each cycle, with its own clock. The `.exp` beside it says where the cycles start, and puts the reading back in step after a damaged part.

use super::bytes::Cursor;
use std::collections::BTreeSet;

/// Written at the start of the file and each time the run is resumed.
pub(super) const MARK: &[u8] = crate::refusal::hiden_alone::MARK;
pub(super) const BLOCK: &[u8] = b"V1";
const EXP_FIELD: usize = 15;
const EXP_ROW: usize = 7 * EXP_FIELD;

#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Block {
    /// Its place in the cycle.
    pub(super) scan: usize,
    /// Where its values start, and how many they are.
    pub(super) at: usize,
    pub(super) points: usize,
    pub(super) offset: f64,
    /// Seconds since 1 January 1901, UTC.
    pub(super) clock: u32,
    /// Milliseconds since the start of the run.
    pub(super) elapsed: f64,
}

#[derive(Debug, Default, PartialEq)]
pub(super) struct Walk {
    pub(super) blocks: Vec<Block>,
    /// Blocks that the cycles should have and the file does not.
    pub(super) lost: usize,
}

/// Where each cycle starts, and how many were written over: MASsoft at times goes back in the `.dat` and writes on earlier cycles, whose rows stay
/// in the `.exp`. A row that cannot be read is left out: the cycles before it lead there.
pub(super) fn cycles(exp: &[u8]) -> (Vec<usize>, usize) {
    let mut places = BTreeSet::new();
    let mut again = 0;
    for row in exp.chunks(EXP_ROW) {
        let field = row.get(2 * EXP_FIELD..3 * EXP_FIELD);
        let text = field.and_then(|f| std::str::from_utf8(f).ok());
        if let Some(at) = text.and_then(|t| t.trim().parse().ok()) {
            again += usize::from(!places.insert(at));
        }
    }
    (places.into_iter().collect(), again)
}

/// Whether the first bytes of a text are those of an `.exp`.
pub(super) fn is_exp(head: &[u8]) -> bool {
    head.len() == EXP_ROW
        && head.chunks(EXP_FIELD).all(|f| {
            let digits = f.iter().take_while(|c| c.is_ascii_digit()).count();
            digits > 0 && f[digits..].iter().all(|c| *c == b' ')
        })
        && head.starts_with(b"105 ")
}

fn block(b: &[u8], at: usize) -> Option<Block> {
    head(b, at).filter(|k| k.points <= b.len().saturating_sub(k.at) / 8)
}

/// The block at `at` as its head tells it: the values may be cut.
fn head(b: &[u8], at: usize) -> Option<Block> {
    let mut c = Cursor::new(b, at);
    if !c.skip(BLOCK) {
        return None;
    }
    // one segment of 64-bit numbers: no other kind was ever met
    let (segments, kind) = (c.u32()?, c.u32()?);
    let (offset, clock, _day) = (c.f64()?, c.u32()?, c.u32()?);
    let (elapsed, points) = (c.f64()?, c.u32()? as usize);
    let at = c.at;
    let sound = (segments, kind) == (1, 4) && offset.is_finite() && elapsed.is_finite();
    sound.then_some(Block {
        scan: 0,
        at,
        points,
        offset,
        clock,
        elapsed,
    })
}

impl Block {
    fn end(&self) -> usize {
        self.at + 8 * self.points
    }

    pub(super) fn values<'a>(&self, b: &'a [u8]) -> impl Iterator<Item = f64> + 'a {
        let part = b.get(self.at..self.end()).unwrap_or_default();
        part.as_chunks::<8>()
            .0
            .iter()
            .map(|v| f64::from_le_bytes(*v))
    }
}

/// How many blocks the first whole cycle has, by the `.exp`.
pub(super) fn width(b: &[u8], cycles: &[usize]) -> Option<usize> {
    let count = |w: &[usize]| {
        let (mut at, mut n) = (w[0], 0);
        while at < w[1] {
            if b[at.min(b.len())..].starts_with(MARK) {
                at += MARK.len();
                continue;
            }
            at = block(b, at)?.end();
            n += 1;
        }
        (at == w[1] && n > 0).then_some(n)
    };
    cycles.windows(2).find_map(count)
}

/// The blocks of cycles of `scans` blocks, in the order of the file.
pub(super) fn walk(b: &[u8], scans: usize, cycles: &[usize]) -> Walk {
    let mut out = Walk::default();
    let (mut at, mut scan, mut next) = (0, 0, 0);
    while at < b.len() {
        while cycles.get(next).is_some_and(|c| *c < at) {
            next += 1;
        }
        if cycles.get(next) == Some(&at) {
            next += 1;
            if scan != 0 {
                out.lost += scans - scan;
                scan = 0;
            }
        }
        if b[at..].starts_with(MARK) {
            at += MARK.len();
            continue;
        }
        if let Some(found) = block(b, at) {
            at = found.end();
            out.blocks.push(Block { scan, ..found });
            scan = (scan + 1) % scans;
            continue;
        }
        // what is left of this cycle is lost, and those before the next one that starts with a block
        let sound = |c: &usize| *c > at && block(b, *c).is_some();
        let later = cycles.iter().skip(next).position(sound);
        let skipped = later.unwrap_or(cycles.len().saturating_sub(next));
        out.lost += scans * skipped + scans - scan;
        let scan_cut = std::mem::take(&mut scan);
        match later {
            Some(k) => at = cycles[next + k],
            None => {
                // the values before the cut, when the block is as long as the same scan was before
                let before = out.blocks.iter().rev().find(|k| k.scan == scan_cut);
                let same = |k: &Block| before.is_some_and(|p| p.points == k.points);
                let left = head(b, at).filter(same).map(|k| Block {
                    scan: scan_cut,
                    points: (b.len() - k.at) / 8,
                    ..k
                });
                out.blocks.extend(left.filter(|k| k.points > 0));
                return out;
            }
        }
    }
    // the file ends where a cycle is not whole, or before cycles that the .exp lists
    if scan != 0 {
        out.lost += scans - scan;
    }
    out.lost += scans * cycles.iter().filter(|c| **c >= b.len()).count();
    out
}
