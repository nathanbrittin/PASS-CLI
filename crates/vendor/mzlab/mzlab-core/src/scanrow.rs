//! The rows of the scan table of an index (`SCAN_COLUMNS`, `docs/agenti/mzidx.md`) as `Scan`.

use crate::error::{Error, Result};
use crate::idxread::{Scan, KINDS};
use crate::json::{self, Value};
use crate::readers::Position;

/// `[membro, offset, length]` of a row of version 2, or `null`.
fn posizione(v: &Value) -> Option<Option<Position>> {
    if v.is_null() {
        return Some(None);
    }
    let n = |i: usize| v.at(i).and_then(Value::f64).filter(|x| *x >= 0.0);
    Some(Some(Position {
        membro: u16::try_from(n(0)? as u64).ok()?,
        offset: n(1)? as u64,
        length: u32::try_from(n(2)? as u64).ok()?,
    }))
}

/// The scan type of a row as `Scan::kind` holds it.
fn kind_of_row(r: &Value) -> u8 {
    r.at(20)
        .and_then(Value::str)
        .and_then(|k| KINDS.iter().position(|x| *x == k))
        .map_or(0, |i| i as u8 + 1)
}

/// The column of a row with the precursors written in full, which `scan_of_row` does not read (only the mzML writer does): the longest of all.
pub(crate) const PRECURSORS: usize = 17;

/// The scan of a row of the index: `start,end` (version 1) or `[membro,offset,length] | null, k` (version 2, `nativo`) in its first two columns.
pub(crate) fn scan_of_row(r: &Value, nativo: bool) -> Option<Scan> {
    let f = |i: usize| r.at(i).and_then(Value::f64);
    // an offset or a scan number is never negative or NaN: such a row is a damaged index, not a scan at 0
    let nn = |i: usize| f(i).filter(|x| *x >= 0.0);
    let s = |i: usize| r.at(i).and_then(Value::str).map(String::from);
    // A non-finite value is stored as null. Never fabricate a window centre from a missing edge.
    let window = r.at(11).filter(|v| !v.is_null());
    let iso = window.and_then(|v| {
        let (lo, hi) = (v.at(0)?.f64()?, v.at(1)?.f64()?);
        (lo.is_finite() && hi.is_finite() && lo <= hi).then_some((lo, hi))
    });
    let path = r.at(16).filter(|v| !v.is_null()).map(|v| {
        v.arr()
            .iter()
            .map(|x| {
                (
                    x.at(0).and_then(Value::f64).unwrap_or(0.0),
                    x.at(1).and_then(Value::str).unwrap_or("").to_string(),
                    x.at(2).and_then(Value::f64).unwrap_or(f64::NAN), // null: not stated
                )
            })
            .collect()
    });
    let (start, end, pos, k) = if nativo {
        (0, 0, posizione(r.at(0)?)?, Some(nn(1)? as usize))
    } else {
        (nn(0)? as u64, nn(1)? as u64, None, None)
    };
    let (mob, mob_unit) = match r.at(21).filter(|v| !v.is_null()) {
        Some(v) => {
            let unit = match v.at(1).and_then(Value::str) {
                Some("k0") => 1,
                Some("ms") => 2,
                _ => 0,
            };
            match v.at(0).and_then(Value::f64) {
                Some(x) if unit != 0 => (x as f32, unit),
                _ => (f32::NAN, 0),
            }
        }
        None => (f32::NAN, 0),
    };
    let mut scan = Scan {
        start,
        end,
        position: pos,
        k,
        level: f(2)? as u8,
        rt: f(3)?,
        polarity: f(4)? as i8,
        tic: f(5)?,
        precursor: f(6).filter(|p| p.is_finite()),
        collision_energy: f(7),
        filter: s(8).unwrap_or_default(),
        profile: r.at(9).and_then(Value::bool).unwrap_or(false),
        parent: f(10).map(|v| v as i64),
        iso,
        invalid_isolation: window.is_some() && iso.is_none(),
        act: s(12),
        res: f(13),
        an: s(14),
        pint: f(15),
        path,
        charge: f(18).map(|v| v as i64),
        native: s(19).unwrap_or_default(),
        kind: kind_of_row(r),
        mob,
        mob_unit,
        fill: f(22)
            .filter(|v| *v > 0.0 && v.is_finite())
            .map_or(f32::NAN, |v| v as f32),
        rt_span: f(23)
            .zip(f(3))
            .map(|(e, rt)| e - rt)
            .filter(|d| *d > 0.0 && d.is_finite())
            .map_or(0.0, |d| d as f32),
        shift: 0.0,
    };
    loss_apart(&mut scan);
    Some(scan)
}

/// The scans of the rows of an index (`scan_of_row`).
pub(crate) fn scans_of(rows: &[u8], nativo: bool) -> Result<Vec<Scan>> {
    // counted first: a `Vec` that doubles holds one and a half times its rows while it moves; no room is `error.memoryBudget`, not a trap
    let mut scans = crate::budget::scan_table(json::count_rows(rows))?;
    json::each_row(rows, PRECURSORS, |r| {
        scans.push(scan_of_row(r, nativo).ok_or_else(|| Error::new("error.badIndex"))?);
        Ok(())
    })?;
    Ok(scans)
}

/// The mass in the row of a neutral-loss or gain scan is its loss or gain, not a precursor; a window around it is the reader's, not one of the instrument.
fn loss_apart(scan: &mut Scan) {
    if matches!(scan.kind_name(), Some("NL" | "NG")) {
        scan.shift = scan
            .precursor
            .take()
            .filter(|l| *l > 0.0 && l.is_finite())
            .map_or(0.0, |l| l as f32);
        let l = f64::from(scan.shift);
        scan.iso = scan.iso.filter(|(a, b)| l < *a || l > *b);
    }
}

#[cfg(test)]
mod tests;
