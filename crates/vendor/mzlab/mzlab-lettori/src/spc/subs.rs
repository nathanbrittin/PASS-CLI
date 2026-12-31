//! The sub-files: where each one starts, its time and its points.

use super::arr;
use super::head::{Head, Values, SUB_LEN};
use crate::exchange::run::{Layout, Points};
use crate::exchange::{broken, by_mz};
use mzlab_core::error::Result;
use mzlab_core::idxread::ReadAt;
use mzlab_core::readers::Limits;

/// One sub-file: `at` is where its X values (when it has its own) or its Y values start.
#[derive(Debug, Clone, Copy)]
pub(super) struct Sub {
    at: u64,
    /// Points the file declares, and those it holds.
    pub(super) declared: u64,
    pub(super) held: u64,
    pub(super) z: f64,
    /// The scans of the instrument added in this one.
    pub(super) added: u32,
    values: Values,
}

pub(super) struct Subs {
    pub(super) list: Vec<Sub>,
    /// Sub-files the file declares and does not hold at all.
    pub(super) lost: usize,
    /// The X values every sub-file has, when they are the same.
    pub(super) x: Vec<f64>,
}

fn bytes(data: &mut dyn ReadAt, at: u64, n: u64) -> Result<Vec<u8>> {
    let mut b = vec![0; n as usize];
    data.read_at(at, &mut b)?;
    Ok(b)
}

fn floats(b: &[u8]) -> impl Iterator<Item = f32> + '_ {
    b.as_chunks::<4>().0.iter().map(|v| f32::from_le_bytes(*v))
}

impl Subs {
    pub(super) fn read(data: &mut dyn ReadAt, dim: u64, h: &Head, limits: &Limits) -> Result<Subs> {
        let mut at = h.len();
        let points = u64::from(h.points);
        let x = if h.own_x() {
            Vec::new()
        } else {
            // no file holds more points than bytes
            if points * 2 > dim {
                return Err(broken(format!("{points} points in a file of {dim} bytes")));
            }
            limits.fits(points * 8)?;
            if h.shared_x() {
                if at + points * 4 > dim {
                    return Err(broken("the file ends inside its X values"));
                }
                let b = bytes(data, at, points * 4)?;
                at += points * 4;
                floats(&b).map(f64::from).collect()
            } else {
                let step = (h.last - h.first) / (points.max(2) - 1) as f64;
                (0..points).map(|i| h.first + step * i as f64).collect()
            }
        };
        let declared = h.subs.unwrap_or(u32::MAX) as usize;
        if h.subs.is_some() && declared > limits.entries {
            return Err(broken(format!("{declared} sub-files")));
        }
        let mut list: Vec<Sub> = Vec::new();
        // the sub-files follow one another; the directory at the end of a file whose sub-files have their own X values only repeats where they are
        while list.len() < declared.min(limits.entries) && at + SUB_LEN < dim {
            let b = bytes(data, at, SUB_LEN)?;
            // no spectrum after the first has a header of zeros: the end of the copy did not arrive
            if h.own_x() && !list.is_empty() && b.iter().all(|v| *v == 0) {
                break;
            }
            let number = u16::from_le_bytes(arr(&b, 2));
            // the old files end with the last sub-file or with a text
            if h.old && usize::from(number) != list.len() & 0xFFFF {
                break;
            }
            let values = h.values(b[1] as i8);
            let own = u64::from(u32::from_le_bytes(arr(&b, 16)));
            let n = if h.own_x() { own } else { points };
            let size = values.bytes() + if h.own_x() { 4 } else { 0 };
            let start = at + SUB_LEN;
            let room = dim - start;
            if n > dim {
                break;
            }
            // the X values come before all the Y values: a cut in them leaves no pair
            let held = if h.own_x() {
                room.saturating_sub(n * 4) / values.bytes()
            } else {
                room / values.bytes()
            };
            let time = f64::from(f32::from_le_bytes(arr(&b, 4)));
            list.push(Sub {
                at: start,
                declared: n,
                held: held.min(n),
                z: if time.is_finite() { time } else { 0.0 },
                added: u32::from_le_bytes(arr(&b, 20)),
                values,
            });
            at = start + n * size;
            if !h.multi() {
                break;
            }
        }
        // files with an even Z may write only the step
        if h.step != 0.0 && list.len() > 1 && list.iter().all(|s| s.z == list[0].z) {
            let first = list[0].z;
            for (k, s) in list.iter_mut().enumerate() {
                s.z = first + h.step * k as f64;
            }
        }
        while list.last().is_some_and(|s| s.held == 0 && s.declared > 0) {
            list.pop();
        }
        let lost = h.subs.map_or(0, |_| declared - list.len());
        Ok(Subs { list, lost, x })
    }

    /// The Y values the file holds of sub-file `k`.
    pub(super) fn values(&self, data: &mut dyn ReadAt, k: usize) -> Result<Vec<f64>> {
        let s = self.list[k];
        let at = s.at + if self.x.is_empty() { s.declared * 4 } else { 0 };
        let b = bytes(data, at, s.held * s.values.bytes())?;
        let long = |v: &[u8; 4]| f64::from(i32::from_le_bytes(*v));
        let swapped = |v: &[u8; 4]| f64::from(i32::from_le_bytes([v[2], v[3], v[0], v[1]]));
        Ok(match s.values {
            Values::Float => floats(&b).map(f64::from).collect(),
            Values::Short(f) => {
                let v = b.as_chunks::<2>().0.iter();
                v.map(|v| f64::from(i16::from_le_bytes(*v)) * f).collect()
            }
            Values::Long(f) => b.as_chunks::<4>().0.iter().map(|v| long(v) * f).collect(),
            Values::Swapped(f) => b
                .as_chunks::<4>()
                .0
                .iter()
                .map(|v| swapped(v) * f)
                .collect(),
        })
    }

    /// The X values of the points `values` gives.
    pub(super) fn places(&self, data: &mut dyn ReadAt, k: usize) -> Result<Vec<f64>> {
        let s = self.list[k];
        if self.x.is_empty() {
            let b = bytes(data, s.at, s.held * 4)?;
            Ok(floats(&b).map(f64::from).collect())
        } else {
            Ok(self.x[..s.held as usize].to_vec())
        }
    }
}

impl Layout for Subs {
    fn points(&mut self, data: &mut dyn ReadAt, _c: usize, k: usize) -> Result<Points> {
        let y = self.values(data, k)?;
        let y = y.into_iter().map(|v| v as f32).collect();
        Ok(by_mz((self.places(data, k)?, y)))
    }
}
