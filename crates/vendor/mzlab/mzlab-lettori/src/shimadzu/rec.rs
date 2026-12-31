//! The records of the `MS Raw Data` stream of a `.qgd` (GC/MS) and of the `Mass Raw Data` storage of a `.lcd` (LCMS-2020 single quadrupole): one record per scan, found by the offsets of
//! `Spectrum Index`, each a header and `npk` points of a `u16` m/z (m/z × 20) and an intensity of `w` little-endian bytes. A `.qgd` MRM record has two `u16` before the intensity: Q1 and Q3
//! (both × 20). The layout is read from the files (docs/agenti/shimadzu.md); a record whose length is not `head + npk × size` is not decoded.

/// The counts of a 4-byte intensity. The top bit is a mark of the instrument: in the MRM of a triple quadrupole it sits on the points at and near the
/// ceiling of the detector. Without it the points add up to the TIC.
pub(super) const COUNTS: u32 = 0x7FFF_FFFF;
/// The counts of a value of `TIC Data`: the TIC of a record with a marked point carries the mark in its own top bit.
pub(super) const TIC_COUNTS: u64 = u64::MAX >> 1;

/// The widest intensity (bytes) a record may use.
const W_MAX: usize = 8;

/// How one record is laid out.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub(super) struct Shape {
    /// Bytes of the header.
    pub head: usize,
    /// Bytes of an intensity.
    pub w: usize,
    pub npk: usize,
    /// Points are (Q1, Q3, intensity): MRM of a triple quadrupole.
    pub mrm: bool,
    /// A SIM record of a `.qgd`: its unused channels are points of zeros.
    pub sim: bool,
    /// The event (`.lcd`: segment of the method that made the scan), 0 when the record has none.
    pub ev: u16,
}

impl Shape {
    /// Bytes of one point.
    fn point(&self) -> usize {
        (if self.mrm { 4 } else { 2 }) + self.w
    }
}

pub(super) fn u16_at(r: &[u8], at: usize) -> Option<u16> {
    Some(u16::from_le_bytes(r.get(at..at + 2)?.try_into().ok()?))
}

fn validate(r: &[u8], f: Shape) -> Option<Shape> {
    let ok =
        (1..=W_MAX).contains(&f.w) && f.npk.checked_mul(f.point())?.checked_add(f.head)? == r.len();
    ok.then_some(f)
}

/// The bytes of the header of a `.qgd` record.
const GC_HEAD: usize = 32;
/// The two places of `kind` in a `.qgd` record: a full scan has it at 20, SIM and MRM at 24. The other place is zero.
const GC_SCAN: usize = 20;
const GC_SIM: usize = 24;

/// Where `kind` sits in this `.qgd` record. One file can hold both (a Scan/SIM method writes a scan and a SIM record in turn), so each record is asked.
pub(super) fn gc_place(r: &[u8]) -> usize {
    match u16_at(r, GC_SCAN) {
        Some(k) if k != 0 => GC_SCAN,
        _ => GC_SIM,
    }
}

/// A SIM (or MRM) record of a `.qgd`, told by the place of its `kind`.
pub(super) fn gc_is_sim(r: &[u8]) -> bool {
    gc_place(r) == GC_SIM
}

/// (bytes of an intensity, MRM) from the `kind` of a `.qgd` record: the width, +100 for MRM; the width 1 stands for 4 bytes.
fn gc_kind(kind: usize) -> (usize, bool) {
    let mrm = kind >= 100;
    match if mrm { kind - 100 } else { kind } {
        1 => (4, mrm),
        w => (w, mrm),
    }
}

/// The layout of a `.qgd` record: `kind` and the point count sit at `ko` (`gc_place`).
pub(super) fn gc_shape(r: &[u8], ko: usize) -> Option<Shape> {
    let (kind, npk) = (usize::from(u16_at(r, ko)?), usize::from(u16_at(r, ko + 2)?));
    let (w, mrm) = gc_kind(kind);
    validate(
        r,
        Shape {
            head: GC_HEAD,
            w,
            npk,
            mrm,
            sim: ko == GC_SIM && !mrm,
            ev: 0,
        },
    )
}

/// The bytes of an intensity of a record of `Mass Raw Data` from its code at 52: 2 and 3 are the width itself, 1 stands for 4 bytes (the scans too
/// intense for 3).
fn lc_width(r: &[u8]) -> Option<usize> {
    u16_at(r, 52).map(|w| if w == 1 { 4 } else { usize::from(w) })
}

/// The bytes of the header of a record of `Mass Raw Data`.
pub(super) const LC_HEAD: usize = 64;

/// The flags of a record of `Mass Raw Data` at byte 44: negative polarity and profile data.
const LC_NEGATIVE: u8 = 0x04;
const LC_PROFILE: u8 = 0x10;
/// The bit every flag byte seen has; without it the byte is not the one described here and the polarity is not said.
const LC_KNOWN: u8 = 0x40;

/// The polarity of a record of `Mass Raw Data` (+1, -1, 0 when its flags are not the known ones).
pub(super) fn lc_polarity(r: &[u8]) -> i8 {
    match r.get(44) {
        Some(b) if b & LC_KNOWN == 0 => 0,
        Some(b) if b & LC_NEGATIVE != 0 => -1,
        Some(_) => 1,
        None => 0,
    }
}

/// The bytes that a profile scan of `Mass Raw Data` gives for itself: no points, `u16` samples after the head, their number in the `u32` at 60.
fn profile_len(r: &[u8]) -> Option<usize> {
    let n = u32::from_le_bytes(r.get(60..LC_HEAD)?.try_into().ok()?) as usize;
    let profile = r[44] & LC_PROFILE != 0 && n > 0;
    n.checked_mul(2)?.checked_add(LC_HEAD).filter(|_| profile)
}

/// A whole profile scan of `Mass Raw Data`. The record does not say the m/z of its samples: `profile::axis`.
pub(super) fn is_profile(r: &[u8]) -> bool {
    profile_len(r) == Some(r.len())
}

/// The layout of a record of `Mass Raw Data`: event at 8, code of the width of the intensity at 52, point count at 54, points from 64.
pub(super) fn lc_shape(r: &[u8]) -> Option<Shape> {
    validate(
        r,
        Shape {
            head: LC_HEAD,
            w: lc_width(r)?,
            npk: usize::from(u16_at(r, 54)?),
            mrm: false,
            sim: false,
            ev: u16_at(r, 8)?,
        },
    )
}

/// The layout of a profile record whose `npk` samples are given.
pub(super) fn lc_profile(r: &[u8], npk: usize) -> Option<Shape> {
    Some(Shape {
        head: LC_HEAD,
        w: 2,
        npk,
        mrm: false,
        sim: false,
        ev: u16_at(r, 8)?,
    })
}

/// Point `j` of a record already validated by `forma_*`: (m/z or Q1 × 20, Q3 × 20 for MRM, intensity).
pub(super) fn point(r: &[u8], f: &Shape, j: usize) -> (u16, Option<u16>, u64) {
    let p = f.head + j * f.point();
    let a = u16_at(r, p).unwrap_or(0);
    let (q3, y0) = if f.mrm {
        (u16_at(r, p + 2), p + 4)
    } else {
        (None, p + 2)
    };
    let mut y = 0u64;
    for (i, b) in r.get(y0..y0 + f.w).unwrap_or(&[]).iter().enumerate() {
        y |= u64::from(*b) << (8 * i);
    }
    if f.w == 4 {
        y &= u64::from(COUNTS);
    }
    (a, q3, y)
}

/// A hash of the m/z list of a record (to tell SIM, whose list repeats, from scans).
pub(super) fn fingerprint(r: &[u8], f: &Shape) -> u64 {
    let mut h = 0xcbf2_9ce4_8422_2325u64;
    for j in 0..f.npk {
        h = (h ^ u64::from(point(r, f, j).0)).wrapping_mul(0x0100_0000_01b3);
    }
    h
}

/// The length a record gives for itself: its head says the width of an intensity and the point count, so a record is followed by the next with no index (`gc` is the place of `kind` in a `.qgd`
/// record, `None` for `Mass Raw Data`). `None` when the head is short or says a width no record has.
fn own_len(r: &[u8], gc: Option<usize>) -> Option<usize> {
    let (head, w, npk, mrm) = match gc {
        Some(ko) => {
            let kind = usize::from(u16_at(r, ko)?);
            let (w, mrm) = gc_kind(kind);
            (GC_HEAD, w, usize::from(u16_at(r, ko + 2)?), mrm)
        }
        None if profile_len(r).is_some() => return profile_len(r),
        None => (LC_HEAD, lc_width(r)?, usize::from(u16_at(r, 54)?), false),
    };
    let f = Shape {
        head,
        w,
        npk,
        mrm,
        sim: false,
        ev: 0,
    };
    ((1..=W_MAX).contains(&w) && r.len() >= head).then_some(head + npk * f.point())
}

/// Where the records start when `Spectrum Index` is lost (a copy cut short): walks the raw stream record by record, each as long as its head says, and stops at the first one that is not
/// whole. Returns the start of every whole record (at most `n`) and the end of the last.
pub(super) fn rebuild(raw: &[u8], gc: bool, n: usize) -> Vec<u64> {
    let (mut at, mut v) = (0usize, Vec::new());
    while v.len() < n {
        let Some(len) = raw
            .get(at..)
            .and_then(|r| own_len(r, gc.then(|| gc_place(r))))
        else {
            break;
        };
        if at + len > raw.len() {
            break;
        }
        v.push(at as u64);
        at += len;
    }
    v.push(at as u64);
    v
}

/// The offsets of `Spectrum Index`: `n` 32-bit values, or 2 bytes and `n` 64-bit values (newer `.qgd`).
pub(super) fn offset(idx: &[u8], n: usize) -> Option<Vec<u64>> {
    if idx.len() == 4 * n {
        Some(
            idx.chunks_exact(4)
                .map(|c| u64::from(u32::from_le_bytes([c[0], c[1], c[2], c[3]])))
                .collect(),
        )
    } else if idx.len() == 8 * n + 2 {
        Some(
            idx[2..]
                .chunks_exact(8)
                .map(|c| u64::from_le_bytes(c.try_into().unwrap_or([0; 8])))
                .collect(),
        )
    } else {
        None
    }
}

#[cfg(test)]
#[path = "rec_tests.rs"]
mod tests;
