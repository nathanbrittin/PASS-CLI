//! The blocks of a `.wiff.scan`. A block starts `PAYLOAD_SKIP` bytes after the offset of its index row.
//! A scan block holds the marker `fe ff ff ff`, the version `V` (u32, 1 to 3; the 3200 QTRAP writes 2), `V` ranges of four f64 `[start, end, step, scale]`
//! (counts above the start of a later range use its scale), a u32 point count `n` and the points as a nibble stream; a block of another version or the `ffffffff` of
//! the TOF instruments is a damaged block, never a scan or an MRM block read by mistake (`Tally`); an MRM block holds one f32 (cps) per transition.
//! The points are bins of width `step` from `start1` with a count each; the m/z is `start1 + bin * step` and the intensity
//! `count * scale`. Zero bins are not stored. Format found on 3200 QTRAP data; the stream codec is described in `docs/agenti/wiff.md`.

use crate::error::{Error, Result};
use crate::idxread::ReadAt;
use crate::wiff::points;

#[path = "pairs.rs"]
mod pairs;
use pairs::pairs;

pub const PAYLOAD_SKIP: u64 = 44;
pub const MARKER: [u8; 4] = [0xfe, 0xff, 0xff, 0xff];

/// m/z and intensity of one scan (profile points, increasing m/z).
pub struct Points {
    pub mz: Vec<f64>,
    pub intensity: Vec<f64>,
    /// The version of the block's head (1 to 3): a 3200 writes 2 for survey scans and 3 for enhanced product ion scans; another one marks the sample.
    pub version: usize,
    /// The ranges `[start, end, step, scale]` of the block's head (none for a TOF block): the fill time of a trap scan comes from them.
    pub ranges: Vec<[f64; 4]>,
}

/// Bytes a decoded point may hold at once: m/z and intensity (16), the f32 and f64 intensities of the spectrum (12), and 16 for a copy its caller makes.
const POINT_BYTES: usize = 44;
/// The memory one scan may take: the budget of the target (the site 192 MB, the app 1 GB).
const BUDGET: usize = if cfg!(target_family = "wasm") {
    crate::budget::WASM_BUDGET_MB
} else {
    crate::budget::NATIVE_BUDGET_MB
} << 20;

/// `n` zero bytes, or `error.memoryBudget` when the memory does not hold them: `n` is a length read from the file.
fn zeroed(n: usize) -> Result<Vec<u8>> {
    let mut v = crate::budget::try_vec(n)?;
    v.resize(n, 0);
    Ok(v)
}

/// Highest block version read with the nearest layout (versions 1 to 3 are verified on real files; 4 to this one are read only when the head and the bytes bear it out).
const NEAREST_MAX: usize = 8;
/// Longest header: marker (8) + `NEAREST_MAX` ranges + the point count (4).
pub const HEAD_MAX: usize = 12 + 32 * NEAREST_MAX;
const TOF_START: [u8; 4] = [0xff; 4];

pub(super) fn bad(detail: impl ToString) -> Error {
    Error::new("err.file.wiff").with("detail", detail)
}

/// Why a block is `Block::Damaged`: an error only when a whole sample has nothing else (`Tally::check`), or for `read_scan`.
#[derive(Clone, Copy)]
pub enum Cause {
    Tof,
    Version(usize),
    /// The bytes contradict the head: a head longer than the block, fewer points than it declares, points that do not fill the block.
    Bytes,
}

impl Cause {
    fn error(self) -> Error {
        match self {
            Cause::Tof => bad("TOF block"),
            Cause::Version(v) => bad(format!("scan block version {v}")),
            Cause::Bytes => bad("the bytes contradict the scan head"),
        }
    }
}

/// A block read: `Ok(None)` when it is not a scan, `Err` when its bytes make it a damaged one.
type Shape<T> = std::result::Result<Option<T>, Cause>;

fn f64_at(b: &[u8], at: usize) -> f64 {
    b.get(at..at + 8)
        .and_then(|s| <[u8; 8]>::try_from(s).ok())
        .map_or(0.0, f64::from_le_bytes)
}

fn u32_at(b: &[u8], at: usize) -> usize {
    b.get(at..at + 4)
        .and_then(|s| <[u8; 4]>::try_from(s).ok())
        .map_or(0, |a| u32::from_le_bytes(a) as usize)
}

/// Highest block version verified on real files.
pub const VERIFIED_MAX: usize = 3;

/// Ranges `[start, end, step, scale]` of a head of an unverified version: finite, a positive step and scale, a start not below 0 under its end, each start above the last.
fn ranges_plausible(r: &[[f64; 4]]) -> bool {
    let ok = |&[start, end, step, scale]: &[f64; 4]| {
        [start, end, step, scale].iter().all(|v| v.is_finite())
            && start >= 0.0
            && end > start
            && step > 0.0
            && scale > 0.0
    };
    r.iter().all(ok)
        && r.iter()
            .zip(r.iter().skip(1))
            .all(|(a, b)| b.first() > a.first())
}

/// The head of a scan block: ranges `[start, end, step, scale]`, the point count and the length of the head. `None` when the block is not a scan.
struct Head {
    ranges: Vec<[f64; 4]>,
    n: usize,
    len: usize,
}

fn head(scan: &mut dyn ReadAt, scan_len: u64, at: u64, end: u64) -> Result<Shape<Head>> {
    let avail =
        usize::try_from(end.min(scan_len).saturating_sub(at)).map_or(HEAD_MAX, |a| a.min(HEAD_MAX));
    if avail < 8 {
        return Ok(Ok(None));
    }
    let mut b = [0u8; HEAD_MAX];
    let Some(head_bytes) = b.get_mut(..avail) else {
        return Ok(Ok(None));
    };
    scan.read_at(at, head_bytes)?;
    if b[..4] == TOF_START {
        return Ok(Err(Cause::Tof));
    }
    if b[..4] != MARKER {
        return Ok(Ok(None));
    }
    let v = u32_at(&b, 4);
    if !(1..=NEAREST_MAX).contains(&v) {
        return Ok(Err(Cause::Version(v)));
    }
    let len = 12 + 32 * v;
    if avail < len {
        return Ok(Err(if v > VERIFIED_MAX {
            Cause::Version(v)
        } else {
            Cause::Bytes
        }));
    }
    let ranges: Vec<[f64; 4]> = (0..v)
        .map(|k| [0, 1, 2, 3].map(|j| f64_at(&b, 8 + 32 * k + 8 * j)))
        .collect();
    // a version no real file verified is read with the layout of the verified ones (one more range of four f64 per version) only when its ranges are plausible
    if v > VERIFIED_MAX && !ranges_plausible(&ranges) {
        return Ok(Err(Cause::Version(v)));
    }
    let n = u32_at(&b, len - 4);
    Ok(Ok(Some(Head { ranges, n, len })))
}

/// The version the head of the block of `r` states for a scan with points; `None` for any other block. The points are not read, so a damaged stream is not seen.
#[cfg(feature = "sciex")]
pub(in crate::wiff) fn stated_version(
    scan: &mut dyn ReadAt,
    scan_len: u64,
    r: &crate::wiff::Record,
) -> Result<Option<usize>> {
    let h = head(scan, scan_len, r.at, r.data_end())?.ok().flatten();
    Ok(h.filter(|h| h.n > 0).map(|h| h.ranges.len()))
}

/// Most bytes a block keeps after its points: the 3200 QTRAP files pad a stream of `u` bytes to `u + 4 - u % 4` (1 to 4), the reference writer adds none.
const PADDING: usize = 4;

/// The scan whose block starts at `at` (the payload) and whose data end before `end`; `None` when the block is not a scan.
/// An empty scan gives empty vectors; a block whose stream holds fewer points than its head declares is `err.file.wiff`.
pub fn read_scan<R: ReadAt>(
    scan: &mut R,
    scan_len: u64,
    at: u64,
    end: u64,
) -> Result<Option<Points>> {
    Ok(read_sized(scan, scan_len, at, end, 0, true)?
        .map_err(Cause::error)?
        .and_then(|s| match s {
            Scanned::Points(p) => Some(p),
            Scanned::Counted { .. } => None,
        }))
}

/// What `read_sized` returns for a scan: its points, or only their count when the caller does not need them.
enum Scanned {
    Points(Points),
    Counted { n: usize, version: usize },
}

/// What the bytes of a block hold (`read_block`): no scan head (an MRM block), a scan, or a scan head they contradict.
pub enum Block {
    Other,
    Scan(Points),
    /// A scan checked against its bytes but not decoded into m/z and intensity (`read_block_counted`): its point count and head version.
    Counted {
        n: usize,
        version: usize,
    },
    Damaged,
}

impl Block {
    /// The point count the index takes: `None` with no scan head, 0 for a damaged block (left out, never read as MRM values).
    pub fn count(&self) -> Option<u32> {
        match self {
            Block::Scan(p) => Some(u32::try_from(p.mz.len()).unwrap_or(u32::MAX)),
            Block::Counted { n, .. } => Some(u32::try_from(*n).unwrap_or(u32::MAX)),
            Block::Other => None,
            Block::Damaged => Some(0),
        }
    }
}

/// The damaged blocks of a sample: each is left out and counted; a sample with no other block (no scan, no MRM block) is refused with the reason of the
/// first, since nothing of it can be read.
#[derive(Default)]
pub struct Tally {
    usable: bool,
    first: Option<Cause>,
    pub damaged: usize,
    /// The highest unverified block version read with the nearest layout (0: none); the sample says it in `method/1.warnings` (`meta.versionGuessed`).
    pub guessed: usize,
}

impl Tally {
    /// Some block of the sample can be read.
    #[cfg(feature = "sciex")]
    pub(in crate::wiff) fn usable(&self) -> bool {
        self.usable
    }

    /// The count of damaged blocks, or the refusal of a sample that has nothing else.
    pub fn check(self) -> Result<usize> {
        match self.first {
            Some(c) if !self.usable => Err(c.error()),
            _ => Ok(self.damaged),
        }
    }
}

/// The block of the index row `r`, of `size` bytes (0: not known). Its points must take those bytes, up to `PADDING` left; a TOF block, a head of
/// an unknown version, or one whose length or point count the bytes contradict is `Block::Damaged`, which the callers leave out and count
/// (`warn.wiff.damaged`, `Tally`): one odd block never refuses the sample. The index row's value at +26 is not a point count on every file (sparse product-ion scans), so the block is judged by its bytes.
pub fn read_block(
    scan: &mut dyn ReadAt,
    scan_len: u64,
    r: &crate::wiff::Record,
    tally: Option<&mut Tally>,
) -> Result<Block> {
    read_block_with(scan, scan_len, r, tally, true)
}

/// As `read_block`, but a scan comes back as `Block::Counted`: the same checks of its bytes, without the m/z and intensity vectors (the index needs only the count).
pub fn read_block_counted(
    scan: &mut dyn ReadAt,
    scan_len: u64,
    r: &crate::wiff::Record,
    tally: Option<&mut Tally>,
) -> Result<Block> {
    read_block_with(scan, scan_len, r, tally, false)
}

fn read_block_with(
    scan: &mut dyn ReadAt,
    scan_len: u64,
    r: &crate::wiff::Record,
    tally: Option<&mut Tally>,
    keep: bool,
) -> Result<Block> {
    if let Some(t) = &r.tof {
        let b = crate::wiff::tof::read_block(scan, scan_len, r, t, keep)?;
        // counted as lost, and nothing more: a TOF block refuses no sample (`probe::step`)
        if let (Block::Damaged, Some(t)) = (&b, tally) {
            t.damaged += 1;
        }
        return Ok(b);
    }
    // a block is never read past its own length (the last block of a file runs to the end of the file)
    let b = match read_sized(scan, scan_len, r.at, r.data_end(), r.size as usize, keep)? {
        Ok(Some(Scanned::Points(p))) => Block::Scan(p),
        Ok(Some(Scanned::Counted { n, version })) => Block::Counted { n, version },
        Ok(None) => match pairs(scan, scan_len, r)? {
            Some(p) if keep => Block::Scan(p),
            Some(p) => Block::Counted {
                n: p.mz.len(),
                version: p.version,
            },
            None => Block::Other,
        },
        Err(c) => {
            if let Some(t) = tally {
                t.damaged += 1;
                t.first.get_or_insert(c);
            }
            return Ok(Block::Damaged);
        }
    };
    if let Some(t) = tally {
        t.usable = true;
        if let Block::Scan(Points { version, .. }) | Block::Counted { version, .. } = &b {
            t.guessed = t
                .guessed
                .max(if *version > VERIFIED_MAX { *version } else { 0 });
        }
    }
    Ok(b)
}

// one copy of the decoder whatever reader serves the bytes (the site's window and its member, the app's file): `dyn`, not generic
fn read_sized(
    scan: &mut dyn ReadAt,
    scan_len: u64,
    at: u64,
    end: u64,
    size: usize,
    keep: bool,
) -> Result<Shape<Scanned>> {
    let h = match head(scan, scan_len, at, end)? {
        Ok(Some(h)) => h,
        Ok(None) => return Ok(Ok(None)),
        Err(c) => return Ok(Err(c)),
    };
    let end = end.min(scan_len);
    // at most 10 bytes for a long skip and 10 for a long count per point; the block may still claim more than the memory holds (a calm error, never a trap)
    let len = usize::try_from(end - at)
        .unwrap_or(usize::MAX)
        .saturating_sub(h.len)
        .min(h.n.saturating_mul(20).saturating_add(16));
    // a byte holds at most two points: the count of the head is believed only up to that, and the points must fit the memory budget of the target
    let n = h.n.min(len.saturating_mul(2));
    if n.saturating_mul(POINT_BYTES) > BUDGET {
        return Err(Error::memory_budget());
    }
    let mut data = zeroed(len)?;
    if n > 0 {
        scan.read_at(at + h.len as u64, &mut data)?;
    }
    let Some(&[start, _, step, _]) = h.ranges.first() else {
        return Ok(Ok(None));
    };
    let start = truncate_milli(start);
    let (mut mz, mut intensity) = (Vec::new(), Vec::new());
    let (got, used) = if n == 0 {
        (0, 0)
    } else if keep {
        (mz, intensity) = (vec![0.0; n], vec![0.0; n]);
        points::walk(&data, n, |i, bin, count| {
            if let (Some(m), Some(y)) = (mz.get_mut(i), intensity.get_mut(i)) {
                (*m, *y) = (bin as f64, f64::from(count));
            }
        })
    } else {
        points::count(&data, n)
    };
    // a stream that ends before the points its head declares is a damaged block: never a scan read short
    if got != h.n {
        return Ok(Err(Cause::Bytes));
    }
    let left = size.saturating_sub(h.len).saturating_sub(used);
    if size > 0 && (h.len + used > size || left > PADDING) {
        return Ok(Err(Cause::Bytes));
    }
    let version = h.ranges.len();
    if !keep {
        return Ok(Ok(Some(Scanned::Counted { n: got, version })));
    }
    // PASS: zero bins are not stored; a zero is put at both ends of every gap, so that peaks on either side stay apart.
    let (mut mz, mut intensity) = zeros_at_gaps(mz, intensity, 1.0);
    for m in &mut mz {
        *m = start + *m * step;
    }
    apply_scales(&h.ranges, &mz, &mut intensity);
    Ok(Ok(Some(Scanned::Points(Points {
        mz,
        intensity,
        version,
        ranges: h.ranges,
    }))))
}

/// PASS: adds a zero `step` after and before each gap between the positions of consecutive points, which are multiples of `step`.
pub fn zeros_at_gaps(at: Vec<f64>, counts: Vec<f64>, step: f64) -> (Vec<f64>, Vec<f64>) {
    let gap = |w: &[f64]| w[1] - w[0] > 1.5 * step;
    let added: usize = at
        .windows(2)
        .filter(|w| gap(w))
        .map(|w| 1 + usize::from(w[1] - w[0] > 2.5 * step))
        .sum();
    if added == 0 {
        return (at, counts);
    }
    let mut out = (Vec::with_capacity(at.len() + added), Vec::with_capacity(at.len() + added));
    let mut push = |x: f64, y: f64| {
        out.0.push(x);
        out.1.push(y);
    };
    let mut before: Option<f64> = None;
    for (&x, &y) in at.iter().zip(&counts) {
        if let Some(p) = before.filter(|&p| gap(&[p, x])) {
            push(p + step, 0.0);
            if x - p > 2.5 * step {
                push(x - step, 0.0);
            }
        }
        push(x, y);
        before = Some(x);
    }
    out
}

/// Turns the counts into intensities: each times the scale of the last range that starts below its m/z, or of the first range.
fn apply_scales(ranges: &[[f64; 4]], mz: &[f64], counts: &mut [f64]) {
    let Some((first, later)) = ranges.split_first() else {
        return;
    };
    let mut scale = |from: usize, to: usize, by: f64| {
        for c in counts.get_mut(from..to).into_iter().flatten() {
            *c *= by;
        }
    };
    // the m/z of a block grow when its step does not go back (a damaged head may say anything): each range then holds one stretch of points
    if mz.is_sorted() {
        let mut end = mz.len();
        for r in later.iter().rev() {
            let from = mz
                .partition_point(|m| m.partial_cmp(&r[0]) != Some(std::cmp::Ordering::Greater))
                .min(end);
            scale(from, end, r[3]);
            end = from;
        }
        scale(0, end, first[3]);
        return;
    }
    for (i, m) in mz.iter().enumerate() {
        let r = later.iter().rev().find(|r| *m > r[0]).unwrap_or(first);
        scale(i, i + 1, r[3]);
    }
}

/// The start mass cut down to 0.001 as the vendor library does (msconvert agrees with it): a start stored one float step under a round value, such as
/// 49.99999 or 49.99999999999999, gives 49.999, not 50.000.
fn truncate_milli(x: f64) -> f64 {
    if !x.is_finite() {
        return x;
    }
    // the nearest thousandth, or the one below when that lies above `x`: `x * 1000` alone can round up to the whole number
    let near = (x * 1000.0).round();
    if near / 1000.0 > x {
        (near - 1.0) / 1000.0
    } else {
        near / 1000.0
    }
}

/// True when `x` is the head of a sparse (scheduled) MRM block: `-(N + 0.01)` (within the f32 rounding of N up to 1e5), or `-(N + 0.02)` of the
/// Triple Quad 7500, where only the transitions out of their window are left out and a measured zero is written. The second is taken only as the
/// very f32 of that number: a dense block whose first cps is negative noise stays dense.
// the rounding to f32 is what is compared
#[allow(clippy::cast_possible_truncation)]
pub fn sparse_head(x: f64) -> bool {
    let n = -x;
    x < 0.0
        && ((n.fract() - 0.01).abs() < 0.004
            || (n.floor() >= 1.0 && n as f32 == (n.floor() + 0.02) as f32))
}

/// The cps of each of `n` transitions of an MRM block starting at `at`.
pub fn read_mrm<R: ReadAt>(
    scan: &mut R,
    scan_len: u64,
    at: u64,
    n: usize,
) -> Result<Option<Vec<f64>>> {
    let Some(len) = n
        .checked_mul(4)
        .filter(|&l| at.saturating_add(l as u64) <= scan_len)
    else {
        return Ok(None);
    };
    let mut b = zeroed(len)?;
    scan.read_at(at, &mut b)?;
    Ok(Some(
        b.chunks_exact(4)
            .map(|c| f32::from_le_bytes([c[0], c[1], c[2], c[3]]) as f64)
            .collect(),
    ))
}

#[cfg(test)]
mod tests {
    use super::truncate_milli;

    #[test]
    fn start_mass_is_cut_to_a_thousandth() {
        // one float step under a round value gives the thousandth below, in f32 and in f64; exact values keep theirs
        assert_eq!(truncate_milli(f64::from(50.0_f32 - 4.0e-6)), 49.999);
        assert_eq!(truncate_milli(50.0), 50.0);
        assert_eq!(truncate_milli(100.05), 100.05);
        assert_eq!(truncate_milli(100.05_f64.next_down()), 100.049);
        assert_eq!(truncate_milli(149.98_f64.next_down()), 149.979);
        assert_eq!(truncate_milli(1.001), 1.001);
        assert_eq!(truncate_milli(200.0004), 200.0);
    }
}

#[cfg(test)]
#[path = "scan_nearest_tests.rs"]
mod tests_nearest;
