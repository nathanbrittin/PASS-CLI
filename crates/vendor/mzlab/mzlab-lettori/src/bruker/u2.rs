//! The matrix of a diode array in the `.u2` of HyStar 3 (docs/agenti/bruker.md, "The LC"): a header of 0x4700 bytes with the wavelengths, then a record per
//! spectrum, its first value and the steps down to each next one. Written from the files themselves; the scale is the one that gives the wavelength trace the
//! `.unt` of the same run holds in mAU.
use super::unt::{is_file, text};
use crate::traces::matrix;
use mzlab_core::wiff::dad::DadData;

/// The values of a spectrum (`u32`), their unit, the spectra (`u32`), the wavelengths (`f32`, room for 4096) and the records.
const VALUES: usize = 0x24;
const UNIT: usize = 0x40;
const SPECTRA: usize = 0x154;
const NM: usize = 0x700;
const DATA: usize = 0x4700;
/// A record: milliseconds (`u32`), the bytes after them (`u16`), the first value (`i32`), the steps (`i16`).
const STEPS: usize = 10;
/// mAU of a count.
const MAU: f64 = 0.01;

#[derive(Default)]
pub(super) struct U2 {
    pub(super) dad: Option<DadData>,
    /// 1 when spectra are missing.
    pub(super) lost: usize,
}

pub(super) fn is_name(name: &str) -> bool {
    name.to_ascii_lowercase().ends_with(".u2")
}

fn u32_at(b: &[u8], a: usize) -> usize {
    let v = b.get(a..a + 4).and_then(|v| v.try_into().ok());
    v.map_or(0, |v| u32::from_le_bytes(v) as usize)
}

/// The wavelengths: they rise, zeros fill the room of those a detector lacks.
fn wavelengths(b: &[u8]) -> Vec<f64> {
    let all = b.get(NM..DATA).unwrap_or_default().as_chunks::<4>().0;
    let all = all.iter().map(|v| f64::from(f32::from_le_bytes(*v)));
    let mut nm: Vec<f64> = Vec::new();
    for w in all.take(u32_at(b, VALUES)) {
        if !(100.0..=1200.0).contains(&w) || nm.last().is_some_and(|l| *l >= w) {
            break;
        }
        nm.push(w);
    }
    nm
}

pub(super) fn read(b: &[u8]) -> U2 {
    let mut out = U2::default();
    let said = u32_at(b, SPECTRA);
    if !is_file(b) {
        out.lost = 1;
        return out;
    }
    let body = b.get(DATA..).unwrap_or_default();
    if said == 0 && body.is_empty() {
        return out; // a run without a diode array: the header alone
    }
    let nm = wavelengths(b);
    if nm.len() < 2 || text(b, UNIT, 16).as_deref() != Some("mAU") {
        out.lost = 1;
        return out;
    }
    let mut rows: Vec<(f64, Vec<f32>)> = Vec::new();
    let mut rest = body;
    // a run that was stopped can leave the count at zero
    while said == 0 || rows.len() < said {
        let Some((ms, y, after)) = record(rest, nm.len()) else {
            break;
        };
        if rows.last().is_some_and(|r| r.0 >= ms) {
            break;
        }
        rows.push((ms, y));
        rest = after;
    }
    out.lost = usize::from(rows.is_empty() || rows.len() < said);
    if !rows.is_empty() {
        for r in &mut rows {
            r.0 /= 60_000.0;
        }
        out.dad = Some(matrix(nm, rows));
    }
    out
}

/// The time (ms) and the values of the record at the start of `b`, and what follows it.
fn record(b: &[u8], n: usize) -> Option<(f64, Vec<f32>, &[u8])> {
    let head = b.get(..STEPS)?;
    let size = 4 + usize::from(u16::from_le_bytes([head[4], head[5]]));
    let (one, after) = b.split_at_checked(size)?;
    let steps = one.get(STEPS..)?.as_chunks::<2>().0;
    let steps = steps.get(..n - 1)?.iter();
    let mut v = i64::from(i32::from_le_bytes(head[6..].try_into().ok()?));
    let mau = |v: i64| (v as f64 * MAU) as f32;
    let mut y = vec![mau(v)];
    for s in steps {
        v -= i64::from(i16::from_le_bytes(*s));
        y.push(mau(v));
    }
    Some((u32_at(b, 0) as f64, y, after))
}
