//! The chromatograms of an mzML as the parse finishes them: the points of their arrays (`trace_points`, also for the index reader `mzmlhead`) and the
//! chromatogram with its kind and Q1/Q3 (`finish_chromatogram`), which keeps a trace whose own data are damaged.

use super::{build, lengths, Array, ArrayKind, Chrom, ChromKind, Chromatogram};
use crate::error::Result;
use crate::mzmlarray::{decode_array, Inflate, Want};
use crate::mzmlhead::chromid;

/// The (time in minutes, intensity) of a chromatogram's arrays, for the parse and for the index reader (`mzmlhead`) alike: the time and the intensity
/// array (the first other array when there is no intensity one), each with its own number type and zlib flag, the time in its own unit. Arrays
/// of different lengths are a damaged file (`err.file.mzmlLengths`), never cut to the shorter; `limit` caps the values an array may inflate to.
/// Without `with_y` only the time array is decoded (the intensity comes back empty and is not compared).
fn trace_points_raw(
    id: &str,
    index: usize,
    limit: usize,
    arrays: &[Array],
    with_y: bool,
    inf: &mut Inflate,
) -> Result<(Vec<f64>, Vec<f64>)> {
    let (mut t, mut y) = (Vec::new(), Vec::new());
    let mut minutes = 1.0;
    let mut found = false;
    for a in arrays {
        match a.kind {
            ArrayKind::Time => {
                t = decode_array(a.num, a.zlib, &a.text, limit, inf, Want::F64)?.0;
                minutes = a.minutes;
            }
            ArrayKind::Intensity if with_y => {
                y = decode_array(a.num, a.zlib, &a.text, limit, inf, Want::F64)?.0;
                found = true;
            }
            _ => {}
        }
    }
    if !found
        && with_y
        && let Some(a) = arrays
            .iter()
            .find(|a| matches!(a.kind, ArrayKind::Other | ArrayKind::Extra))
    {
        y = decode_array(a.num, a.zlib, &a.text, limit, inf, Want::F64)?.0;
    }
    if with_y && t.len() != y.len() {
        return Err(lengths(id, index, t.len(), y.len()));
    }
    if minutes != 1.0 {
        t.iter_mut().for_each(|v| *v *= minutes);
    }
    Ok((t, y))
}

/// `trace_points_raw` that refuses a NaN or infinite point (`err.file.nonFiniteTrace`): the index reader's and the page's rule.
pub(super) fn trace_points(
    id: &str,
    index: usize,
    limit: usize,
    arrays: &[Array],
    with_y: bool,
    inf: &mut Inflate,
) -> Result<(Vec<f64>, Vec<f64>)> {
    let (t, y) = trace_points_raw(id, index, limit, arrays, with_y, inf)?;
    crate::mzmlarray::finite_points(id, &t, &y)?;
    Ok((t, y))
}

/// The chromatogram of the parse: one whose own data are damaged keeps its header with no points, one with NaN or infinite points keeps the finite
/// ones (time and intensity together); the second item says whether it was damaged (counted in `Losses`).
pub(super) fn finish_chromatogram(c: Chrom, inf: &mut Inflate) -> Result<(Chromatogram, bool)> {
    let mut damaged = c.unreadable;
    let found = if c.unreadable {
        Ok((Vec::new(), Vec::new()))
    } else {
        trace_points_raw(&c.id, c.index, c.len, &c.arrays, true, inf)
    };
    let (mut t, mut y) = match found {
        Ok(p) => p,
        Err(e) if crate::readers::damages_one(&e) => {
            damaged = true;
            (Vec::new(), Vec::new())
        }
        Err(e) => return Err(e),
    };
    if !(t.iter().chain(&y).all(|v| v.is_finite())) {
        damaged = true;
        let keep: Vec<bool> = t
            .iter()
            .zip(&y)
            .map(|(a, b)| a.is_finite() && b.is_finite())
            .collect();
        let pick = |v: &mut Vec<f64>| {
            let mut k = keep.iter();
            v.retain(|_| *k.next().unwrap_or(&false));
        };
        pick(&mut t);
        pick(&mut y);
    }
    let kind = match c.id.as_str() {
        s if s == "TIC" || s.starts_with("TIC ") => ChromKind::Tic,
        s if s == "BPC" || s.starts_with("BPC ") => ChromKind::Bpc,
        "TWC" => ChromKind::Pda,
        _ if c.pda => ChromKind::Pda,
        s if c.pressure || s.starts_with("Pump Pressure") => ChromKind::Pressure,
        s if chromid::is_srm(s) => ChromKind::Srm,
        _ if c.srm => ChromKind::Srm,
        s if s.starts_with("SIC ") || chromid::is_sim(s) => ChromKind::Sic,
        _ if !c.ms_term => ChromKind::Analog,
        _ => ChromKind::Other,
    };
    let q1 = || c.q1.or_else(|| build::number_after(&c.id, "Q1="));
    let (q1, q3) = if kind == ChromKind::Srm {
        (q1(), c.q3.or_else(|| build::number_after(&c.id, "Q3=")))
    } else if kind == ChromKind::Sic {
        // msconvert names a SIM trace "SIM SIC Q1=<m/z> ..."; the plain "SIC <m/z>" of our own writer has no Q1
        (q1(), None)
    } else {
        (None, None)
    };
    Ok((
        Chromatogram {
            index: c.index,
            id: c.id,
            kind,
            q1,
            q3,
            unit: c.unit,
            time: t,
            intensity: y,
        },
        damaged,
    ))
}
