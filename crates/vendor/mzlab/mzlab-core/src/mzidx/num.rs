//! The numbers of a section (`f32` for the MS1 of a high-resolution file, `f64` otherwise), a peak, its order and its bucket of m/z.

use super::NB;
use std::cmp::Ordering;

pub(crate) trait Num: Copy + Default + Send {
    const SIZE: usize;
    /// Values rounded to 32 bits (the buckets are those of the rounded value).
    const F32: bool;
    fn from64(x: f64) -> Self;
    fn to64(self) -> f64;
    /// The little-endian bytes into `out`, which is `SIZE` long.
    fn le(self, out: &mut [u8]);
    /// The value `le` wrote.
    fn of_le(b: &[u8]) -> Self;
}
pub(super) fn get0<T: Copy + Default>(v: &[T], i: usize) -> T {
    v.get(i).copied().unwrap_or_default()
}

impl Num for f32 {
    const SIZE: usize = 4;
    const F32: bool = true;
    #[allow(clippy::cast_possible_truncation)] // f32 is the stored width of the profile arrays
    fn from64(x: f64) -> Self {
        x as f32
    }
    fn to64(self) -> f64 {
        self as f64
    }
    fn le(self, out: &mut [u8]) {
        out.copy_from_slice(&self.to_le_bytes());
    }
    fn of_le(b: &[u8]) -> Self {
        b.try_into().map_or(0.0, Self::from_le_bytes)
    }
}
impl Num for f64 {
    const SIZE: usize = 8;
    const F32: bool = false;
    fn from64(x: f64) -> Self {
        x
    }
    fn to64(self) -> f64 {
        self
    }
    fn le(self, out: &mut [u8]) {
        out.copy_from_slice(&self.to_le_bytes());
    }
    fn of_le(b: &[u8]) -> Self {
        b.try_into().map_or(0.0, Self::from_le_bytes)
    }
}

#[derive(Clone, Copy, Default)]
pub(crate) struct Peak<T> {
    pub(crate) mz: T,
    pub(crate) it: T,
    pub(crate) pos: u32,
}

/// Ascending, NaN last (as `np.argsort`).
pub(crate) fn by_mz<T: Num>(a: &Peak<T>, b: &Peak<T>) -> Ordering {
    let (x, y) = (a.mz.to64(), b.mz.to64());
    match (x.is_nan(), y.is_nan()) {
        (true, true) => Ordering::Equal,
        (true, false) => Ordering::Greater,
        (false, true) => Ordering::Less,
        _ => x.partial_cmp(&y).unwrap_or(Ordering::Equal),
    }
}

/// `floor(x)` clamped to `0..NB` (NaN in the last): for `x > 0` the cast truncates, which is the floor.
#[inline]
#[allow(clippy::cast_possible_truncation)] // `x` is in 0..NB here
pub(crate) fn bucket(x: f64) -> usize {
    if x.is_nan() || x >= (NB - 1) as f64 {
        NB - 1
    } else if x <= 0.0 {
        0
    } else {
        x as usize
    }
}
