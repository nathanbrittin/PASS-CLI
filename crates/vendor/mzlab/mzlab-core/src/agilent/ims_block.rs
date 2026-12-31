//! The profile of one drift bin, or of the sum of a frame, in `MSProfile.bin`.

use super::super::lcprofile::{bad, f64_at, run_points};
use crate::error::Result;

const MAX_POINTS: usize = 1 << 24;

/// Whether two totals of ions agree: the files hold whole counts, and every run seen repeats them exactly.
pub(super) fn agree(a: f64, b: f64) -> bool {
    (a - b).abs() <= 0.5 + 1e-6 * a.abs()
}

/// A block of `MSProfile.bin`: the time of the first point, the step, and the points that are not zero.
pub(super) struct Block {
    x0: f64,
    dx: f64,
    pub(super) y: Vec<(usize, i32)>,
}

impl Block {
    /// `x0` and `dx` (`f64`), the number of points (24 bits, then 0x90) and the run-length stream; without a stream every point is zero.
    /// `total` is the ion current its record gives: a block of other counts is damaged.
    pub(super) fn read(b: &[u8], points: u32, total: f64) -> Result<Block> {
        let head = b
            .get(..20)
            .ok_or_else(|| bad("a profile block without its header".into()))?;
        let n = u32::from_le_bytes([head[16], head[17], head[18], 0]);
        if head[19] != 0x90 || n != points || n as usize > MAX_POINTS {
            return Err(bad(format!(
                "a profile block of {n} points in an unknown encoding ({:#x})",
                head[19]
            )));
        }
        let (x0, dx) = (f64_at(head, 0), f64_at(head, 8));
        if !(x0.is_finite() && dx.is_finite() && dx > 0.0) {
            return Err(bad("a profile block without its flight times".into()));
        }
        let (mut y, mut sum) = (Vec::new(), 0.0);
        if b.len() > 20 {
            run_points(&b[16..], n as usize, |i, v| {
                if v > 0 {
                    y.push((i, v));
                    sum += f64::from(v);
                }
            })?;
        }
        if !agree(total, sum) {
            return Err(bad(format!(
                "a profile block of {sum} ions, its record says {total}"
            )));
        }
        Ok(Block { x0, dx, y })
    }

    /// The points that are not zero with the zeros beside them up to point `limit`, as `of(time, intensity)`.
    pub(super) fn points<T>(&self, limit: usize, of: impl Fn(f64, i32) -> T) -> Vec<T> {
        let mut out = Vec::with_capacity(self.y.len() * 3 / 2);
        let mut push = |i: usize, y: i32| out.push(of(self.x0 + i as f64 * self.dx, y));
        // the first point not written yet
        let mut next = 0;
        for (k, &(i, v)) in self.y.iter().enumerate() {
            if i > next {
                push(i - 1, 0);
            }
            push(i, v);
            next = i + 1;
            if next < limit && self.y.get(k + 1).is_none_or(|p| p.0 != next) {
                push(next, 0);
                next += 1;
            }
        }
        out
    }
}
