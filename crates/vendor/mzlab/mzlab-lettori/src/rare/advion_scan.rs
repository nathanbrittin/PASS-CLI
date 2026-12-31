//! The packed profile of one scan of a `.datx` (docs/agenti/rare.md): runs of zeros and of equal values, then the values that differ from the one before by a few counts.

use super::advion::FORMAT;
use super::broken;
use super::plain::Peaks;
use mzlab_core::error::Result;

/// Bits of a run and of a value, how many values and runs, bytes of the bitmap.
const HEAD: usize = 14;
/// Bits of the count of small steps after a value, and bytes of the number of all of them.
const STEPS: usize = 4;
const COUNT: usize = 4;

/// Whole numbers of `width` bits one after the other, from the least significant bit.
struct Packed<'a> {
    bytes: &'a [u8],
    width: usize,
}

impl Packed<'_> {
    fn at(&self, i: usize) -> u64 {
        let bit = i * self.width;
        let from = &self.bytes[(bit / 8).min(self.bytes.len())..];
        let mut b = [0; 8];
        let n = from.len().min(8);
        b[..n].copy_from_slice(&from[..n]);
        (u64::from_le_bytes(b) >> (bit % 8)) & ((1 << self.width) - 1)
    }
}

/// Cuts the scan into its parts, each on whole bytes.
struct Parts<'a>(&'a [u8]);

impl<'a> Parts<'a> {
    fn bytes(&mut self, n: usize) -> Option<&'a [u8]> {
        let (a, b) = self.0.split_at_checked(n)?;
        self.0 = b;
        Some(a)
    }

    /// `n` numbers of `width` bits. The widest that `Packed::at` can read has 56.
    fn numbers(&mut self, n: usize, width: usize) -> Option<Packed<'a>> {
        let bits = n.checked_mul(width).filter(|_| width <= 56)?;
        let bytes = self.bytes(bits.div_ceil(8))?;
        Some(Packed { bytes, width })
    }

    fn u32(&mut self) -> Option<usize> {
        let b = self.bytes(COUNT)?;
        Some(u32::from_le_bytes([b[0], b[1], b[2], b[3]]) as usize)
    }
}

/// The points of the scan on `axis`. In a profile a run of zeros gives its first and last point: those between say nothing more.
pub(super) fn decode(scan: &[u8], axis: &[f64], profile: bool) -> Result<Peaks> {
    if scan.len() == 4 * axis.len() {
        return Ok(plain(scan, axis, profile));
    }
    unpack(scan, axis, profile).ok_or_else(|| broken(FORMAT, "a scan that does not add up"))
}

/// A scan with so many counts that packing does not make it smaller: a `u32` for each point.
fn plain(scan: &[u8], axis: &[f64], profile: bool) -> Peaks {
    let y: Vec<f64> = (scan.chunks_exact(4))
        .map(|b| f64::from(u32::from_le_bytes([b[0], b[1], b[2], b[3]])))
        .collect();
    let inside = |i: usize| {
        let near = i.checked_sub(1).and_then(|a| y.get(a..=i + 1));
        near.is_some_and(|w| w.iter().all(|v| *v == 0.0))
    };
    (0..y.len())
        .filter(|i| !(profile && inside(*i)))
        .map(|i| (axis[i], y[i]))
        .unzip()
}

/// `None` when the parts of the scan do not fill it, or do not give a value to each point of the axis.
fn unpack(scan: &[u8], axis: &[f64], profile: bool) -> Option<Peaks> {
    let mut parts = Parts(scan);
    let widths = parts.bytes(HEAD - 3 * COUNT)?;
    let (run, value) = (usize::from(widths[0]), usize::from(widths[1]));
    let (values, runs, map) = (parts.u32()?, parts.u32()?, parts.u32()?);
    // bit 1: a run of zeros; bit 0: a run of the next value
    let zeros = Packed {
        bytes: parts.bytes(map)?,
        width: 1,
    };
    if runs > map.checked_mul(8)? {
        return None;
    }
    let lengths = parts.numbers(runs, run)?;
    let heights = parts.numbers(values, value)?;
    let all_steps = parts.u32()?;
    let steps_after = parts.numbers(values, STEPS)?;
    let steps = parts.bytes(all_steps)?;
    if !parts.0.is_empty() {
        return None;
    }

    let (mut mz, mut y) = (Vec::new(), Vec::new());
    let (mut at, mut v, mut s) = (0usize, 0usize, 0usize);
    for i in 0..runs {
        let n = usize::try_from(lengths.at(i)).ok()?;
        let place = axis.get(at..at.checked_add(n)?)?;
        at += n;
        if zeros.at(i) == 1 {
            match place {
                [first, .., last] if profile => mz.extend([*first, *last]),
                _ => mz.extend_from_slice(place),
            }
            y.resize(mz.len(), 0.0);
            continue;
        }
        if v == values {
            return None;
        }
        let mut height = heights.at(v) as i64;
        mz.extend_from_slice(place);
        y.resize(mz.len(), height as f64);
        // points within 127 counts of the one before are written as the difference
        for _ in 0..steps_after.at(v) {
            height += i64::from(steps.get(s)?.cast_signed());
            mz.push(*axis.get(at)?);
            y.push(height as f64);
            (at, s) = (at + 1, s + 1);
        }
        v += 1;
    }
    (at == axis.len() && v == values && s == all_steps).then_some((mz, y))
}
