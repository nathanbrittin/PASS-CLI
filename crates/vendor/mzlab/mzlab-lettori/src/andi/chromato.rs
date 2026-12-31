//! ANDI-Chromatography (ASTM E1947, netCDF-3): one detector trace (FID, UV…) as an analog chromatogram. The points are `ordinate_values`; their times are `raw_data_retention` (seconds) or,
//! for a uniform sampling, `actual_delay_time + i * actual_sampling_interval`. A fill value is no value; a time is never made up.

use mzlab_core::error::{Error, Result};
use mzlab_core::idxread::ReadAt;
use mzlab_core::mzml::{ChromKind, Chromatogram};
use mzlab_core::readers::{ChromatogramEntry, Limits};

use super::ms::counts::is_fill;
use super::netcdf::{broken, scale, Cdf, Var};

/// A text the file keeps as a global attribute or as a `char` variable.
fn text(cdf: &Cdf, data: &mut dyn ReadAt, limits: &Limits, name: &str) -> Option<String> {
    cdf.text(name).map(str::to_string).or_else(|| {
        let v = cdf.find(name)?;
        cdf.strings(data, limits, v)
            .ok()?
            .into_iter()
            .find(|s| !s.is_empty())
    })
}

/// A scalar variable (or global attribute) as a number; a fill value is none. A variable the header declares and the file no longer
/// holds is damage, never taken as absent: the times would move without a word.
fn scalar(cdf: &Cdf, data: &mut dyn ReadAt, limits: &Limits, name: &str) -> Result<Option<f64>> {
    let mut x = cdf.number(name);
    if let (None, Some(v)) = (x, cdf.find(name)) {
        let n = cdf.elements(v).min(1);
        if cdf.held(v) < n {
            return Err(broken(&format!("{name} lies past the end of the file")));
        }
        let mut read = cdf.read(data, limits, v, 0, n)?;
        read.retain(|&y| !is_fill(v, y));
        scale(&mut read, v);
        x = read.first().copied();
    }
    Ok(x.filter(|x| x.is_finite() && *x != -9999.0))
}

/// Where the times of the points come from.
enum Times {
    /// `raw_data_retention`, one per point (NaN: that point has none).
    Each(Vec<f64>),
    /// Delay and sampling interval.
    Even(f64, f64),
}

/// The first `n` values of `v` that lie in the file, fills as NaN, `scale_factor`/`add_offset` applied.
fn read(cdf: &Cdf, data: &mut dyn ReadAt, limits: &Limits, v: &Var, n: u64) -> Result<Vec<f64>> {
    let mut x = cdf.read(data, limits, v, 0, n.min(cdf.held(v)))?;
    x.iter_mut()
        .filter(|y| is_fill(v, **y))
        .for_each(|y| *y = f64::NAN);
    scale(&mut x, v);
    Ok(x)
}

/// The time base of the `n` points, of which `held` are in the file. A `raw_data_retention` that was never written (all fill values) or
/// that a cut copy lost is no time base.
fn times(cdf: &Cdf, data: &mut dyn ReadAt, limits: &Limits, n: u64, held: u64) -> Result<Times> {
    if let Some(r) = cdf
        .find("raw_data_retention")
        .filter(|r| cdf.elements(r) == n)
    {
        let t = read(cdf, data, limits, r, held)?;
        if t.iter().any(|x| x.is_finite()) {
            return Ok(Times::Each(t));
        }
    }
    let delay = scalar(cdf, data, limits, "actual_delay_time")?.unwrap_or(0.0);
    match scalar(cdf, data, limits, "actual_sampling_interval")?.filter(|p| *p > 0.0) {
        Some(p) => Ok(Times::Even(delay, p)),
        None if held < 2 => Ok(Times::Even(delay, 0.0)),
        None => Err(Error::new("err.file.cdfNoTimes")),
    }
}

/// The variable of the points: `ordinate_values`, or `raw_data` with a sampling interval (drafts of the standard, HP ChemStation).
pub(super) fn values(cdf: &Cdf) -> Option<&Var> {
    cdf.find("ordinate_values").or_else(|| {
        cdf.find("raw_data")
            .filter(|_| cdf.find("actual_sampling_interval").is_some())
    })
}

/// A file whose trace has no time base does not open; whether its points run past the end of the file (a copy cut short).
pub(super) fn check(cdf: &Cdf, data: &mut dyn ReadAt, limits: &Limits) -> Result<bool> {
    let Some(v) = values(cdf) else {
        return Ok(false);
    };
    let n = cdf.elements(v);
    let held = cdf.held(v);
    if held == 0 && n > 0 {
        return Err(broken("the file ends before its first point"));
    }
    limits.ok_entries(held)?;
    let base = times(cdf, data, limits, n, held)?;
    // the points may be whole and their times, written after them, cut
    Ok(held < n || matches!(base, Times::Each(t) if (t.len() as u64) < held))
}

fn id(cdf: &Cdf, data: &mut dyn ReadAt, limits: &Limits) -> String {
    text(cdf, data, limits, "detector_name").unwrap_or_else(|| "Detector".into())
}

fn units(cdf: &Cdf, data: &mut dyn ReadAt, limits: &Limits) -> String {
    let da_var = values(cdf)
        .and_then(|v| v.text("units"))
        .map(str::to_string);
    da_var
        .filter(|u| !u.is_empty())
        .or_else(|| text(cdf, data, limits, "detector_unit"))
        .or_else(|| text(cdf, data, limits, "detector_units"))
        .unwrap_or_default()
}

/// The one chromatogram of the file.
pub(super) fn entries(cdf: &Cdf, data: &mut dyn ReadAt, limits: &Limits) -> Vec<ChromatogramEntry> {
    vec![ChromatogramEntry {
        id: id(cdf, data, limits),
        tipo: ChromKind::Analog,
        unita: units(cdf, data, limits),
        terms: Default::default(),
    }]
}

/// The trace `name`: times in minutes, the ordinates scaled by `scale_factor`/`add_offset` when the variable has them. A point whose time or
/// value is a fill is no point.
pub(super) fn trace(
    cdf: &Cdf,
    data: &mut dyn ReadAt,
    limits: &Limits,
    name: &str,
) -> Result<Chromatogram> {
    let id = id(cdf, data, limits);
    let v = values(cdf)
        .filter(|_| name == id)
        .ok_or_else(|| Error::new("err.channel.unknown").with("id", name))?;
    let n = cdf.elements(v);
    let held = cdf.held(v);
    let mut y = read(cdf, data, limits, v, held)?;
    // the draft names the scaling of `raw_data` after the axis
    let (factor, offset) = (
        v.number("ordinate_scale_factor").unwrap_or(1.0),
        v.number("ordinate_offset").unwrap_or(0.0),
    );
    if factor != 1.0 || offset != 0.0 {
        y.iter_mut().for_each(|y| *y = *y * factor + offset);
    }
    let base = times(cdf, data, limits, n, held)?;
    // `retention_unit` names the unit of every retention value of the file ("Minutes", "time in minutes"); the standard says seconds when it is missing
    let minutes = ["retention_unit", "retention_units"]
        .iter()
        .find_map(|a| cdf.text(a))
        .is_some_and(|u| u.to_ascii_lowercase().contains("min"));
    let per_minute = if minutes { 1.0 } else { 60.0 };
    let (time, intensity): (Vec<f64>, Vec<f64>) = y
        .into_iter()
        .enumerate()
        .filter_map(|(i, y)| {
            let t = match &base {
                Times::Each(t) => t.get(i).copied().unwrap_or(f64::NAN),
                Times::Even(d, p) => d + i as f64 * p,
            };
            (t.is_finite() && !y.is_nan()).then_some((t / per_minute, y))
        })
        .unzip();
    Ok(Chromatogram {
        index: 0,
        id,
        kind: ChromKind::Analog,
        q1: None,
        q3: None,
        unit: units(cdf, data, limits),
        time,
        intensity,
    })
}
