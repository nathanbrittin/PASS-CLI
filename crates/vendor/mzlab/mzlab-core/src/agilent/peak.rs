//! `AcqData/MSPeak.bin`: the points of every scan, one block per scan at the offset its record gives. Format 1: `points` m/z values then `points` intensities,
//! all little-endian, either `f64` (16 bytes per point: 5977 GC/MS) or `f32` (8 bytes per point: the centroids of the GC/TQ 7000D). The file starts with 68 bytes of header that no record points into.

use super::scan::ScanRec;
use crate::error::{Error, Result};
use crate::idxread::ReadAt;

/// The largest block of points read at once (the same cap as the LC/MS blocks of `lcms.rs`).
const MAX_BLOCK: u64 = 1 << 26;

fn bad(detail: String) -> Error {
    Error::new("err.file.agilent").with("detail", detail)
}

/// Bytes per point of a GC block (`m/z` and intensity of the same width), or None when the size matches neither layout.
pub fn gc_width(rec: &ScanRec) -> Option<usize> {
    let n = rec.points as u64;
    match rec.bytes as u64 {
        b if b == n * 16 => Some(8),
        b if b == n * 8 => Some(4),
        _ => None,
    }
}

/// The m/z values and intensities of a scan as they are stored (`read_points_ext` checks and orders them).
pub fn read_points<R: ReadAt>(peak: &mut R, rec: &ScanRec) -> Result<(Vec<f64>, Vec<f64>)> {
    let n = rec.points as usize;
    if rec.uncompressed.is_some_and(|u| u != rec.bytes) {
        return Err(bad(format!(
            "scan {}: {} bytes stored for {} uncompressed (compressed spectra are not read)",
            rec.id,
            rec.bytes,
            rec.uncompressed.unwrap_or(0)
        )));
    }
    let width = match gc_width(rec) {
        Some(w) if rec.format == 1 => w,
        _ => {
            return Err(bad(format!(
                "scan {}: SpectrumFormatID {} with {} bytes for {} points is not a known layout",
                rec.id, rec.format, rec.bytes, rec.points
            )))
        }
    };
    // the block size comes from two numbers of the record: a crafted record must not size a multi-gigabyte buffer before one byte is read
    if rec.bytes as u64 > MAX_BLOCK {
        return Err(Error::memory_budget());
    }
    let mut raw = Vec::new();
    raw.try_reserve_exact(n * 2 * width)
        .map_err(|_| Error::memory_budget())?;
    raw.resize(n * 2 * width, 0);
    peak.read_at(rec.offset, &mut raw)?;
    let f = |k: usize| {
        if width == 8 {
            f64::from_le_bytes(raw[k * 8..k * 8 + 8].try_into().unwrap())
        } else {
            f32::from_le_bytes(raw[k * 4..k * 4 + 4].try_into().unwrap()) as f64
        }
    };
    let mz: Vec<f64> = (0..n).map(f).collect();
    let it: Vec<f64> = (n..2 * n).map(f).collect();
    Ok((mz, it))
}

#[cfg(test)]
#[path = "peak_tests.rs"]
mod tests;
