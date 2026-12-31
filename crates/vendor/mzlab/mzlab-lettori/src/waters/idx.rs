//! `_FUNCnnn.IDX`: one record per scan, in two layouts. Variant A (22 bytes) holds the offset in the DAT as `u32`; variant B (30 bytes) holds it as `u64` at byte 22. In both, bytes 4-7
//! hold the number of records of the scan in their low 22 bits and a mark in the top byte, then the TIC (`f32`) and the retention time in minutes (`f32`).

use super::folder::{damage, f32_at, read_error, u32_at};
use super::mend;
use mzlab_core::error::Result;
use mzlab_core::readers::Limits;

pub(super) const A: usize = 22;
pub(super) const B: usize = 30;
/// The top byte of the word at byte 4 in every record of the families seen: 0x18 continuum scans stored uncalibrated, 0x08 reference (lock mass) and MRM functions and the centroid scans of a quadrupole,
/// 0x4C centroid scans the acquisition stored already calibrated, 0x5C the same for the MS2 scans of a Fast DDA run.
const MARKS: [u8; 4] = [0x18, 0x4c, 0x08, 0x5c];
/// The bit of the mark that says the acquisition already calibrated the m/z: the polynomial of `_HEADER.TXT` is not applied again. The other bits do not
/// change the m/z.
const CALIBRATED: u8 = 0x40;
/// The bit of every mark an acquisition writes, and the one of a continuum scan: a quadrupole that stores peaks sets the first alone.
const WRITTEN: u8 = 0x08;
const CONTINUUM: u8 = 0x10;
/// Low bits of the word at byte 4: the records of the scan (the bits above are flags).
const COUNT: u32 = 0x003F_FFFF;

#[derive(Debug, Clone, Copy)]
pub(super) struct Row {
    pub(super) offset: u64,
    /// Records of the scan: points of a scan, channels of a SIR or MRM scan.
    pub(super) count: u32,
    /// The top byte of the word at byte 4 (`MARKS`).
    pub(super) mark: u8,
    pub(super) tic: f32,
    /// Minutes.
    pub(super) rt: f32,
    /// A scan past the end of a DAT cut short: `cuts` sets its `count` to 0, so 0 records alone do not say the acquisition found nothing.
    pub(super) lost: bool,
}

impl Row {
    /// A continuum scan stored as measured: no calibration and no lock mass correction of the acquisition.
    pub(super) fn measured_profile(&self) -> bool {
        self.mark & (CALIBRATED | CONTINUUM) == CONTINUUM
    }

    pub(super) fn calibrated(&self) -> bool {
        self.mark & CALIBRATED != 0
    }

    /// The row of a damaged block of the index: nothing of its scan is known but its place, the offset `at` where the scan before it ends.
    pub(super) fn unreadable(at: u64) -> Row {
        Row {
            offset: at,
            count: 0,
            mark: 0,
            tic: 0.0,
            rt: f32::NAN,
            lost: true,
        }
    }

    /// Whether the row is one of a damaged block (`unreadable`), not one past the end of a DAT cut short.
    pub(super) fn hole(&self) -> bool {
        self.lost && self.rt.is_nan()
    }

    /// Whether the row says its points are peaks. A row with no mark (a converter wrote it) says nothing.
    pub(super) fn centroid(&self) -> bool {
        self.mark & (WRITTEN | CONTINUUM) == WRITTEN
    }

    /// Whether the row is a scan of the acquisition: with records, or written with none (the instrument found no peak). A row lost with a cut DAT is not,
    /// nor one never written (no mark, no time).
    pub(super) fn acquired(&self) -> bool {
        self.count > 0 || (!self.lost && self.mark != 0 && self.rt.is_finite() && self.rt >= 0.0)
    }
}

/// Whether the rows `(offset, records)` fit a DAT of `dat_len` bytes: offsets never go back, the last one is inside the DAT, and some scan has an extent
/// (up to the next offset, or the end of the DAT) that is a whole number of records, the test `width` makes.
fn fits(rows: impl Iterator<Item = (u64, u32)>, dat_len: u64) -> bool {
    let (mut before, mut whole) = (0u64, false);
    let mut it = rows.peekable();
    while let Some((o, c)) = it.next() {
        if o < before {
            return false;
        }
        before = o;
        let fine = it.peek().map_or(dat_len, |n| n.0);
        whole |= c > 0 && fine > o && (fine - o).is_multiple_of(c as u64);
    }
    before <= dat_len && whole
}

/// Whether `b` is variant A: only when its size fits and, if it fits both, when the offsets of one variant alone fit the DAT; else (both or neither do, as
/// with a DAT that is missing or cut) when every record carries a known mark and the offsets never go back. An unknown mark is a notice (`mark_notes`), never
/// a reason to read the rows as the other variant.
fn variant_a(b: &[u8], dat_len: u64) -> bool {
    match (b.len().is_multiple_of(A), b.len().is_multiple_of(B)) {
        (true, false) => true,
        (false, _) => false,
        (true, true) => {
            let a = fits(
                b.chunks_exact(A)
                    .map(|r| (u32_at(r, 0) as u64, u32_at(r, 4) & COUNT)),
                dat_len,
            );
            let v = fits(
                b.chunks_exact(B)
                    .map(|r| (offset_b(r), u32_at(r, 4) & COUNT)),
                dat_len,
            );
            if a != v {
                return a;
            }
            let mut before = 0u32;
            b.chunks_exact(A).all(|r| {
                let o = u32_at(r, 0);
                let ok = MARKS.contains(&r[7]) && o >= before;
                before = o;
                ok
            })
        }
    }
}

fn offset_b(r: &[u8]) -> u64 {
    u32_at(r, 22) as u64 | (u32_at(r, 26) as u64) << 32
}

/// The whole rows of an index cut inside a row: as many as the variant its whole part reads as holds.
pub(super) fn whole_rows(b: &[u8], dat_len: u64) -> usize {
    let a = &b[..b.len() - b.len() % A];
    if variant_a(a, dat_len) {
        a.len() / A
    } else {
        b.len() / B
    }
}

/// The rows of an index that may be cut short, and whether it was. As written when they fit the DAT (`fits`); else, next to a DAT, the whole rows of the
/// variant whose rows fit (an index cut inside a row, even one whose size happens to be a whole number of rows of the other variant); else, with a damaged
/// block, the rows around it (`mend`); else as written, for `cuts` to judge. `None`: a size no whole number of rows of either variant, and no whole row that fits.
/// The last rows whose time was never written (`mend::ends_blank`) stay in their place as lost.
pub(super) fn read_cut(
    b: &[u8],
    limits: &Limits,
    dat_len: u64,
) -> Result<Option<(Vec<Row>, bool)>> {
    let mut v = best_rows(b, limits, dat_len)?;
    if let Some((rows, _)) = &mut v {
        mend::ends_blank(rows, dat_len);
    }
    Ok(v)
}

fn best_rows(b: &[u8], limits: &Limits, dat_len: u64) -> Result<Option<(Vec<Row>, bool)>> {
    let fit = |r: &[Row]| fits(r.iter().map(|x| (x.offset, x.count)), dat_len);
    let written = read(b, limits, dat_len)?;
    if written.as_deref().is_none_or(|r| !fit(r)) && dat_len > 0 {
        for step in [A, B] {
            let part = &b[..b.len() - b.len() % step];
            if part.len() == b.len() || part.is_empty() {
                continue;
            }
            if let Some(r) = read(part, limits, dat_len)?.filter(|r| fit(r)) {
                return Ok(Some((r, true)));
            }
        }
    }
    let holed = |r: &[Row]| mend::skewed(r) || mend::starts_blank(r);
    let mended = if written.as_deref().is_none_or(holed) && dat_len > 0 {
        mend::mend(b, limits, dat_len)?
    } else {
        None
    };
    if mended.is_some() {
        return Ok(mended);
    }
    Ok(written.map(|r| (r, false)))
}

/// The rows of `b`; `None` when its size is no whole number of rows of either variant (an index cut inside a row).
pub(super) fn read(b: &[u8], limits: &Limits, dat_len: u64) -> Result<Option<Vec<Row>>> {
    if b.is_empty() {
        return Ok(Some(Vec::new()));
    }
    if !b.len().is_multiple_of(A) && !b.len().is_multiple_of(B) {
        return Ok(None);
    }
    let a = variant_a(b, dat_len);
    let step = if a { A } else { B };
    limits.ok_entries((b.len() / step) as u64)?;
    Ok(Some(rows_of(b, step)))
}

/// The rows of `b` in the layout of `step` bytes a row (`A` or `B`).
pub(super) fn rows_of(b: &[u8], step: usize) -> Vec<Row> {
    let row = |r: &[u8]| Row {
        offset: if step == A {
            u32_at(r, 0) as u64
        } else {
            offset_b(r)
        },
        count: u32_at(r, 4) & COUNT,
        mark: r[7],
        tic: f32_at(r, 8),
        rt: f32_at(r, 12),
        lost: false,
    };
    b.chunks_exact(step).map(row).collect()
}

/// A notice for each mark of `rows` that is none of `MARKS`, with how many scans carry it and what its calibration bit did to their m/z.
pub(super) fn mark_notes(name: &str, k: u32, rows: &[Row]) -> Vec<(String, String)> {
    let mut v: Vec<(u8, usize)> = Vec::new();
    for r in rows
        .iter()
        .filter(|r| !r.hole() && !MARKS.contains(&r.mark))
    {
        match v.iter_mut().find(|x| x.0 == r.mark) {
            Some(x) => x.1 += 1,
            None => v.push((r.mark, 1)),
        }
    }
    v.into_iter()
        .map(|(m, n)| {
            let done = if m & CALIBRATED != 0 {
                "m/z kept as stored, as for 0x4C"
            } else {
                "polynomial applied as for 0x18"
            };
            let a = format!(
                "{name}: function {k}: unknown calibration flag 0x{m:02X} in {n} scans, {done}"
            );
            ("meta.notDecoded".to_string(), a)
        })
        .collect()
}

/// Bytes per record of a function: the first scan whose extent (up to the offset of the next scan, or up to the end of the DAT for the last) is a whole number of records.
pub(super) fn width(rows: &[Row], dat_len: u64) -> Option<u64> {
    (0..rows.len()).find_map(|k| {
        let r = rows[k];
        let fine = rows.get(k + 1).map_or(dat_len, |n| n.offset);
        let d = fine.checked_sub(r.offset)?;
        let c = r.count as u64;
        // `then`, not `then_some`: the division must not run for a scan of 0 records
        (c > 0 && d > 0 && d.is_multiple_of(c)).then(|| d / c)
    })
}

/// (offset, length) of scan `k` given the record width, inside a DAT of `dat_len` bytes.
pub(super) fn extension(rows: &[Row], k: usize, width: u64, dat_len: u64) -> Result<(u64, u64)> {
    let r = rows.get(k).ok_or_else(|| read_error("scan out of range"))?;
    let len = (r.count as u64)
        .checked_mul(width)
        .ok_or_else(|| damage("scan size"))?;
    match r.offset.checked_add(len) {
        Some(fine) if fine <= dat_len => Ok((r.offset, len)),
        _ => Err(damage("scan past the end of the DAT")),
    }
}
