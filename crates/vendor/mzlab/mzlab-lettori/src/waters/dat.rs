//! The records of `_FUNCnnn.DAT` of a scanning function (the MRM and SIR channels are in `mrm.rs`). Three encodings, told apart by the width of the record, which follows from the
//! IDX (bytes of the scan / records of the scan): 6 bytes (ion counts), 8 bytes and 12 bytes (the same floating intensity word; the 12-byte record has 4 more bytes that are not read). The m/z of a
//! record is a small float whose exponent sits in the top bits; the calibration polynomial of `_HEADER.TXT` is applied to its square root (proportional to the flight time).

use super::folder::{damage, u16_at, u32_at};
use mzlab_core::error::Result;

/// The `Cal Function N` polynomial of `_HEADER.TXT`: of the m/z itself (`T0`, the quadrupoles) or of its square root (`T1`, the times of flight, whose
/// result is then squared).
#[derive(Debug, Clone, Default)]
pub(super) struct Calibration {
    pub(super) coef: Vec<f64>,
    pub(super) root: bool,
    /// The `Cal Modification` of the function: a second polynomial, of the calibrated m/z, that MassLynx writes when the calibration is changed after the run.
    pub(super) later: Option<Box<Calibration>>,
}

impl Calibration {
    /// The `c0,c1,...,ck,T1` of a `Cal Function` or `Cal Modification` line; `None` when the text is not that.
    pub(super) fn from_text(v: &str) -> Option<Calibration> {
        let mut parts: Vec<&str> = v.split(',').map(str::trim).collect();
        let kind = parts.pop()?;
        if kind != "T0" && kind != "T1" {
            return None;
        }
        let coef: Option<Vec<f64>> = parts.iter().map(|p| p.parse().ok()).collect();
        Some(Calibration {
            coef: coef?,
            root: kind == "T1",
            later: None,
        })
    }

    /// The calibration of the scan `row`: none for the scans the acquisition stored already calibrated (the polynomial is not applied twice).
    pub(super) fn for_row(&self, row: &super::idx::Row) -> Calibration {
        if row.calibrated() {
            Calibration::default()
        } else {
            self.clone()
        }
    }

    /// What the header of a scan says of its m/z calibration.
    pub(super) fn label(&self, stored: bool) -> &'static str {
        if stored {
            "as stored by the acquisition (bit 0x40 of the index mark, as in 0x4C: already calibrated)"
        } else if self.gives() && self.later.as_ref().is_some_and(|l| l.gives()) {
            "polynomial of _HEADER.TXT, then its Cal Modification line, applied by mzLab"
        } else if self.gives() {
            "polynomial of _HEADER.TXT applied by mzLab"
        } else {
            "none (no Cal Function line for this function)"
        }
    }

    /// Whether there is a correction: an instrument never calibrated writes a lone 0, or nothing.
    fn gives(&self) -> bool {
        self.coef.len() > 1
    }

    pub(super) fn apply(&self, mz: f64) -> f64 {
        if !self.gives() || mz <= 0.0 {
            return mz;
        }
        let t = if self.root { mz.sqrt() } else { mz };
        let v = self.coef.iter().rev().fold(0.0, |acc, &c| acc * t + c);
        let v = if self.root { v * v } else { v };
        self.later.as_ref().map_or(v, |l| l.apply(v))
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Encoding {
    /// 6 bytes: ion count (`u16` times a power of 4) and the m/z word.
    A,
    /// 8 bytes: intensity word (21-bit mantissa, 5-bit exponent) and the m/z word.
    D,
    /// 12 bytes: as the 8-byte record, then 4 bytes that are not read.
    E,
}

impl Encoding {
    pub(super) fn from_width(w: u64) -> Option<Encoding> {
        match w {
            6 => Some(Encoding::A),
            8 => Some(Encoding::D),
            12 => Some(Encoding::E),
            _ => None,
        }
    }

    pub(super) fn width(self) -> usize {
        match self {
            Encoding::A => 6,
            Encoding::D => 8,
            Encoding::E => 12,
        }
    }

    /// Whether the points of an index row are a profile. The 12-byte records are peaks; the shorter ones hold both, and the row says which.
    pub(super) fn profilo(self, row: &super::idx::Row) -> bool {
        self != Encoding::E && !row.centroid()
    }
}

/// 2^e built from its bits: the value `2f64.powi(e)` gives (a power of two is exact), without the call, for the small exponents of a record.
fn pow2(e: i32) -> f64 {
    f64::from_bits(((1023 + i64::from(e)) as u64) << 52)
}

/// m/z of the word of the encodings D and E: bit 26 is the leading one of a 27-bit mantissa, the top 5 bits the exponent.
fn mz_d(u: u32) -> Result<f64> {
    if u & (1 << 26) == 0 {
        return Err(damage("m/z word without the leading bit"));
    }
    Ok(f64::from(u & 0x07FF_FFFF) / f64::from(1u32 << 27) * pow2((u >> 27) as i32))
}

/// The largest power of 4 of an ion count that is read: with it every count is below `mrm::COUNTS_MAX`. The runs seen reach 9 (a GC-MS single quadrupole at
/// the top of a strong peak); a count is written with a power only when it does not fit 15 bits.
const POWER_MAX: u8 = 13;

/// The power of 4 of the ion count of a 6-byte record: the low nibble of the byte whose high nibble is the exponent of the m/z.
pub(super) fn power(r: &[u8]) -> u8 {
    r[2] & 0x0F
}

/// The ion count of a 6-byte record.
fn count(r: &[u8]) -> f64 {
    f64::from(u16_at(r, 0)) * pow2(2 * i32::from(power(r)))
}

/// The sum of the ion counts of a scan of 6-byte records: the TIC of its index row (`scans::ready`).
pub(super) fn sum_a(b: &[u8]) -> f64 {
    b.chunks_exact(Encoding::A.width()).map(count).sum()
}

/// m/z of the 4 bytes of the encoding A (from byte 2): high nibble the exponent, then a normalised 24-bit mantissa.
pub(super) fn mz_a(r: &[u8]) -> Result<f64> {
    let m = u32::from_le_bytes([r[3], r[4], r[5], 0]);
    if m & 0x80_0000 == 0 {
        return Err(damage("m/z word of the 6-byte record"));
    }
    Ok(f64::from(m) * pow2(i32::from(r[2] >> 4) - 24))
}

/// One record: its m/z (not yet calibrated) and intensity, `None` for a record without intensity; an error for a word no acquisition writes.
fn point(c: Encoding, r: &[u8]) -> Result<Option<(f64, f32)>> {
    if blank(r) {
        return Err(damage("record of zeros"));
    }
    Ok(match c {
        Encoding::A => {
            let n = count(r);
            if n == 0.0 {
                // PASS: kept, as msconvert keeps them.
                return Ok(Some((mz_a(r)?, 0.0)));
            }
            if power(r) > POWER_MAX {
                return Err(damage("ion count of the 6-byte record"));
            }
            Some((mz_a(r)?, n as f32))
        }
        Encoding::D | Encoding::E => {
            let word = u32_at(r, 0);
            let m = word & 0x001F_FFFF;
            if m == 0 {
                // PASS: msconvert keeps these points, and PASS's centroiding needs them between peaks.
                return Ok(Some((mz_d(u32_at(r, 4))?, 0.0)));
            }
            if m & (1 << 20) == 0 || word & (1 << 21) != 0 {
                return Err(damage("intensity word of the record"));
            }
            let e = ((word >> 22) & 0x1F) as i32;
            Some((mz_d(u32_at(r, 4))?, (f64::from(m) * pow2(e - 21)) as f32))
        }
    })
}

/// A record of zeros, m/z included: written over (a download that left a hole). A point without intensity keeps its m/z.
fn blank(r: &[u8]) -> bool {
    r.iter().all(|b| *b == 0)
}

/// Whether `point` would read record `r`: the same tests on its words, without the numbers (the check of a whole scan does no arithmetic).
fn sound(c: Encoding, r: &[u8]) -> bool {
    match c {
        Encoding::A if u16_at(r, 0) == 0 => !blank(r),
        Encoding::A => power(r) <= POWER_MAX && r[5] & 0x80 != 0,
        Encoding::D | Encoding::E => {
            let word = u32_at(r, 0);
            (word & 0x001F_FFFF == 0 && !blank(r))
                || (word & (1 << 20) != 0 && word & (1 << 21) == 0 && u32_at(r, 4) & (1 << 26) != 0)
        }
    }
}

/// Whether every record of scan `b` is one an acquisition writes: a scan that is not is left out of the index (`warn.waters.damaged`).
pub(super) fn whole(c: Encoding, b: &[u8]) -> bool {
    let w = c.width();
    b.len().is_multiple_of(w) && b.chunks_exact(w).all(|r| sound(c, r))
}

/// The points of one scan: calibrated m/z and intensity. Records without intensity are left out.
pub(super) fn decode(c: Encoding, b: &[u8], t: &Calibration) -> Result<(Vec<f64>, Vec<f32>)> {
    let w = c.width();
    if !b.len().is_multiple_of(w) {
        return Err(damage("scan size is no multiple of the record"));
    }
    let (mut mz, mut it) = (
        Vec::with_capacity(b.len() / w),
        Vec::with_capacity(b.len() / w),
    );
    for r in b.chunks_exact(w) {
        if let Some((x, i)) = point(c, r)? {
            mz.push(t.apply(x));
            it.push(i);
        }
    }
    Ok((mz, it))
}

#[cfg(test)]
#[path = "dat_tests.rs"]
mod tests;
