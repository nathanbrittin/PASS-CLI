//! One spectrum: the header, the sections (precursors, parameters) and the points of its profile or line block.

use super::params::Values;
use super::{broken, bytes, f32_at, i32_at, u16_at, u32_at};
use mzlab_core::error::Result;
use mzlab_core::readers::Limits;

/// Bytes of the header of a profile block and of a line block.
const PROFILE_HEAD: usize = 96;
const LINE_HEAD: usize = 80;
/// Sections: the parameters, the precursors.
const PARAMETERS: u16 = 8;
const PRECURSORS: u16 = 10;
/// A record keeps no more precursors than this.
const STAGES: usize = 5;

pub struct Block {
    data: Vec<u8>,
    pub profile: bool,
    /// Where the points start.
    points: usize,
    /// In units of 64 microseconds.
    time: u32,
    pub values: Values,
    /// One for each stage of isolation.
    pub precursors: Vec<f64>,
}

impl Block {
    pub fn new(data: Vec<u8>, profile: bool) -> Result<Block> {
        let head = if profile { PROFILE_HEAD } else { LINE_HEAD };
        let word = |k: usize| u32_at(&data, 4 * k).unwrap_or(0);
        let (sections, time) = if profile {
            (word(12), word(23))
        } else {
            (word(8), word(9))
        };
        let points = head
            .checked_add(sections as usize)
            .filter(|&p| p <= data.len() && word(0) as usize == data.len())
            .ok_or_else(|| broken("the header of a spectrum"))?;
        let mut out = Block {
            profile,
            points,
            time,
            values: Values::new(),
            precursors: vec![],
            data: vec![],
        };
        let mut b = &data[head..points];
        while !b.is_empty() {
            let size = u16_at(b, 0).unwrap_or(0) as usize;
            let body = b
                .get(8..size)
                .ok_or_else(|| broken("a section of a spectrum"))?;
            match u16_at(b, 2) {
                // a count, then number and value of each
                Some(PARAMETERS) => {
                    let (pairs, _) = body.get(4..).unwrap_or_default().as_chunks::<8>();
                    let one = |p: &[u8; 8]| Some((u32_at(p, 0)?, bytes(p, 4)?));
                    out.values = pairs.iter().filter_map(one).collect();
                }
                // the kind of scan, how many precursors, then their m/z
                Some(PRECURSORS) => {
                    let n = (u32_at(body, 4).unwrap_or(0) as usize).min(STAGES);
                    let mz = (0..n).map(|k| f32_at(body, 8 + 4 * k).map_or(0.0, f64::from));
                    out.precursors = mz.collect();
                    if !out.precursors.iter().all(|m| m.is_finite() && *m > 0.0) {
                        return Err(broken("the m/z of a precursor"));
                    }
                }
                _ => {}
            }
            b = &b[size..];
        }
        out.data = data;
        Ok(out)
    }

    pub fn minutes(&self) -> f64 {
        f64::from(self.time) * 64.0 / 60e6
    }

    /// The m/z and the intensities.
    pub fn points(&self, limits: &Limits) -> Result<(Vec<f64>, Vec<f64>)> {
        let (words, rest) = self.data[self.points..].as_chunks::<4>();
        if !rest.is_empty() {
            return Err(broken("a part of a point"));
        }
        if self.profile {
            return self.grid(words, limits);
        }
        let (pairs, _) = words.as_chunks::<2>();
        let of = |w: [u8; 4]| f64::from(f32::from_le_bytes(w));
        let (mz, y): (Vec<f64>, Vec<f64>) = pairs.iter().map(|p| (of(p[0]), of(p[1]))).unzip();
        let ok = mz.is_sorted() && mz.iter().chain(&y).all(|v| v.is_finite());
        if ok {
            Ok((mz, y))
        } else {
            Err(broken("the lines of a spectrum"))
        }
    }

    /// A profile stands on a grid of whole steps, `m/z = step / steps for each unit`: a positive number is the next intensity, a negative one the step the next intensity is on.
    /// Of an empty stretch only the zeros beside the peaks are given.
    fn grid(&self, words: &[[u8; 4]], limits: &Limits) -> Result<(Vec<f64>, Vec<f64>)> {
        let head = |k: usize| i64::from(i32_at(&self.data, 4 * k).unwrap_or(0));
        let (unit, first, last) = (head(18), head(20), head(21));
        if unit <= 0 || first < 0 || last < first {
            return Err(broken("the m/z grid of a spectrum"));
        }
        // at most two zeros for each word, of 16 bytes a point
        limits.fits(words.len() as u64 * 48)?;
        let mut out: Vec<(i64, i32)> = Vec::new();
        let mut at = first;
        let zero = |out: &mut Vec<(i64, i32)>, p: i64| {
            let after = out.last().map_or(first, |l| l.0 + 1);
            if (after..=last).contains(&p) {
                out.push((p, 0));
            }
        };
        for w in words {
            let v = i32::from_le_bytes(*w);
            if v < 0 {
                let to = -i64::from(v);
                if to < at || to > last + 1 {
                    return Err(broken("a step outside the m/z grid"));
                }
                if to > at {
                    if !out.is_empty() {
                        zero(&mut out, at);
                    }
                    if to <= last {
                        zero(&mut out, to - 1);
                    }
                }
                at = to;
            } else if at > last {
                return Err(broken("a step outside the m/z grid"));
            } else {
                out.push((at, v));
                at += 1;
            }
        }
        if !out.is_empty() {
            zero(&mut out, at);
        }
        let mz = |p: &(i64, i32)| p.0 as f64 / unit as f64;
        Ok(out.iter().map(|p| (mz(p), f64::from(p.1))).unzip())
    }
}
