//! The chain of blocks of `Analysis.yep`: a marker, a header of 48 bytes and zlib data. The tables of the file that point at them are not needed: each block says where it ends,
//! and the next marker is close after it.

use super::{broken, u32_at};
use mzlab_core::error::Result;
use mzlab_core::idxread::ReadAt;
use mzlab_core::readers::Limits;
use std::io::Read;

/// How the file starts.
pub const MAGIC: &[u8] = b"Yellop";
/// The marker of a block with data.
const MARK: [u8; 4] = [0xFA, 0x0B, 0xDB, 0xDB];
/// Marker, compressed length, spare room, kind, number, two flags, five keys.
const HEAD: usize = 48;
/// The bytes read at once in search of a marker.
const WINDOW: u64 = 16 << 10;

/// Kinds of block: the run, who wrote it, the instrument, the sample, a spectrum, the table of the spectra (written when the run ends).
pub const RUN: u32 = 0x106;
pub const INSTRUMENT: u32 = 0x115;
pub const DEVICE: u32 = 0x113;
pub const SAMPLE: u32 = 0x125;
pub const WRITER: u32 = 0x136;
pub const SPECTRUM: u32 = 0x13B;
pub const TABLE: u32 = 0x13D;

/// The last key of a spectrum block: its lines, its profile; in spectrum 0 the dictionary of the parameters.
pub const LINES: u32 = 2000;
pub const PROFILE: u32 = 2010;
pub const DICTIONARY: u32 = 1010;

#[derive(Clone, Copy)]
pub struct Block {
    at: u64,
    len: u32,
    pub kind: u32,
    /// The number of the spectrum and what the block holds of it, in the kinds that have them.
    pub spectrum: u32,
    pub part: u32,
}

pub struct Source {
    pub data: Box<dyn ReadAt>,
    pub dim: u64,
}

impl Source {
    /// Every block in the order of the file, and whether the last one passes its end.
    pub fn blocks(&mut self, limits: &Limits) -> Result<(Vec<Block>, bool)> {
        let mut out = Vec::new();
        // `held` is the file from `start` on: one read serves the small blocks that follow one another
        let (mut start, mut held) = (0, Vec::new());
        let mut at = 0;
        while at < self.dim {
            let end = start + held.len() as u64;
            if at < start || (at + HEAD as u64 > end && end < self.dim) {
                held.resize(WINDOW.min(self.dim - at) as usize, 0);
                self.data.read_at(at, &mut held)?;
                start = at;
            }
            let b = held.get((at - start) as usize..).unwrap_or_default();
            let last = start + held.len() as u64 == self.dim;
            let Some(i) = b.windows(4).position(|w| w == MARK) else {
                if last {
                    break;
                }
                // a marker may lie across two windows
                at += (b.len() as u64).saturating_sub(3).max(1);
                continue;
            };
            at += i as u64;
            let Some(h) = b.get(i..i + HEAD) else {
                if last {
                    return Ok((out, true));
                }
                continue;
            };
            let v = |k: usize| u32_at(h, 4 * k).unwrap_or(0);
            let block = Block {
                at: at + HEAD as u64,
                len: v(1),
                kind: v(3),
                spectrum: v(9),
                part: v(10),
            };
            at = block.at + u64::from(block.len);
            if at > self.dim {
                return Ok((out, true));
            }
            out.push(block);
            limits.ok_entries(out.len() as u64)?;
        }
        Ok((out, false))
    }

    /// The data of a block, inflated.
    pub fn read(&mut self, b: &Block, limits: &Limits) -> Result<Vec<u8>> {
        limits.fits(u64::from(b.len))?;
        let mut packed = vec![0u8; b.len as usize];
        self.data.read_at(b.at, &mut packed)?;
        // the header does not say the inflated size: no more than what may be held, and a byte more tells it
        let mut out = Vec::new();
        flate2::read::ZlibDecoder::new(&packed[..])
            .take(limits.byte.saturating_add(1))
            .read_to_end(&mut out)
            .map_err(|e| broken(format!("the block at {}: {e}", b.at)))?;
        limits.fits(out.len() as u64)?;
        Ok(out)
    }
}
