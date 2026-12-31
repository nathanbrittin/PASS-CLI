//! `raw ms2 op=where` (`raw where`, `docs/agenti/raw-ms2.md`): where is this m/z in a sample? One pass over the MS1 peaks (`ms1_trace`, the reader
//! of `raw ms2 xic`) gives the MS1 trace; its apex, the scans above the noise and the MS2 scans whose precursor lies within the tolerance are the row.
//! A trace whose top does not pass the noise is `found: false`, never hidden. Nothing is read twice: the MS1 intensities come from that one trace, the
//! precursors from the scan table of the MS2 section.

use crate::error::Result;
use crate::idxread::ReadAt;
use crate::json::{round, Out};
use crate::rawms2::{high_resolution, Ask, Tol, TolUsed, TOL_DA};
use crate::rawscan::ScanOut;
use crate::routes::Routes;

/// The default tolerance at high resolution (ppm), when the question names none (the unit-resolution default is `TOL_DA`).
pub const WHERE_PPM: f64 = 5.0;
/// A scan counts as signal above this multiple of the noise (the median of the non-zero points at or under half of the top).
pub const NOISE_FACTOR: f64 = 3.0;

/// The tolerance of the question, else 5 ppm for a high-resolution analyzer, else 0.5 Da.
fn tolerance(ask: &Ask, analyzer: Option<String>) -> TolUsed {
    let hr = high_resolution(analyzer.as_deref());
    let (tol, source) = match (ask.tol, hr) {
        (Some(t), _) => (t, "user"),
        (None, true) => (Tol::Ppm(WHERE_PPM), "analyzer"),
        (None, false) => (Tol::Da(TOL_DA), "unit"),
    };
    TolUsed {
        tol,
        source,
        analyzer,
    }
}

/// What the MS2 scans say about the mass: how many, the first, and the one nearest to the apex.
struct Ms2 {
    n: usize,
    first: Option<f64>,
    nearest: Option<(f64, f64)>,
}

impl<R: ReadAt> Routes<R> {
    /// The answer of `op=where` for this sample.
    pub(crate) fn ms2_where(&mut self, ask: &Ask) -> Result<ScanOut> {
        let mz = ask.mz.unwrap_or(f64::NAN);
        let ms1 = self.idx.section_of(1, self.pol);
        let analyzer = match ms1 {
            Some(si) => {
                let (ar, scans) = self.idx.arrays_scans(si)?;
                ar.scan_ids
                    .iter()
                    .filter_map(|&k| scans.get(k as usize)?.an.clone())
                    .find(|a| !a.is_empty() && a != "?")
            }
            None => None,
        };
        let tol = tolerance(ask, analyzer);
        let half = tol.tol.at(mz);
        // one pass over the peaks of the MS1 section (the reader `raw ms2 xic` uses for the MS1 trace of a precursor)
        let (rt, y) = self
            .ms1_trace(mz, half, (f64::NEG_INFINITY, f64::INFINITY))?
            .unwrap_or_default();
        let n = rt.len();
        // the floor: the median of the non-zero points at or under half of the top (the top itself when a trace has none: a flat line is no peak)
        let max = y.iter().copied().fold(0.0, f64::max);
        let mut base: Vec<f64> = y
            .iter()
            .copied()
            .filter(|v| *v > 0.0 && *v <= max / 2.0)
            .collect();
        let noise = crate::signal::median_opt(&mut base).unwrap_or(max);
        let threshold = noise * NOISE_FACTOR;
        let top = y
            .iter()
            .enumerate()
            .fold(None::<(usize, f64)>, |b, (i, &v)| match b {
                Some((_, bv)) if bv >= v => b,
                _ if v > 0.0 => Some((i, v)),
                _ => b,
            });
        let found = top.is_some_and(|(_, v)| v > threshold);
        let above = y.iter().filter(|&&v| v > threshold).count();
        let apex = top.map(|(i, v)| (rt[i], v));
        let ms2 = self.ms2_near(mz, half, apex.map(|a| a.0))?;
        let t = Trace {
            n,
            noise,
            threshold,
            found,
            above,
            apex,
        };
        Ok(answer(mz, &tol, &t, &ms2))
    }

    /// The MS2 scans whose precursor is within `half` of `mz`, or whose DIA window holds it: their number, first RT and the one nearest to `apex` (RT, precursor; the first without an apex).
    fn ms2_near(&mut self, mz: f64, half: f64, apex: Option<f64>) -> Result<Ms2> {
        let mut o = Ms2 {
            n: 0,
            first: None,
            nearest: None,
        };
        let Some(si) = self.idx.section_of(2, self.pol) else {
            return Ok(o);
        };
        let (ar, scans) = self.idx.arrays_scans(si)?;
        for (j, &t) in ar.rt.iter().enumerate() {
            let Some(s) = scans.get(ar.scan_ids[j] as usize) else {
                continue;
            };
            let p = s.ion(f64::NAN);
            let fragmented = match s.wide_window() {
                Some((a, b)) => mz >= a && mz <= b,
                None => (p - mz).abs() <= half,
            };
            if !p.is_finite() || !fragmented {
                continue;
            }
            o.n += 1;
            o.first = Some(o.first.map_or(t, |f: f64| f.min(t)));
            // the scan nearest the apex of the trace; the first one when the trace has no apex (a file of product-ion scans alone)
            let nearer = match (apex, o.nearest) {
                (_, None) => true,
                (Some(a), Some((nt, _))) => (t - a).abs() < (nt - a).abs(),
                (None, _) => false,
            };
            if nearer {
                o.nearest = Some((t, p));
            }
        }
        Ok(o)
    }
}

/// What the MS1 trace of the mass says: its scans, the noise and threshold, whether the top passes, the scans above and the apex (RT, intensity).
struct Trace {
    n: usize,
    noise: f64,
    threshold: f64,
    found: bool,
    above: usize,
    apex: Option<(f64, f64)>,
}

/// The members, summary and row of the answer.
fn answer(mz: f64, tol: &TolUsed, t: &Trace, ms2: &Ms2) -> ScanOut {
    let (n, noise, threshold, found, above, apex) =
        (t.n, t.noise, t.threshold, t.found, t.above, t.apex);
    let mut m = Out::default();
    m.raw("\"op\":\"where\",\"mz\":")
        .num(mz)
        .raw(",\"ms_level\":1,\"n_level_scans\":")
        .int(n as i64)
        .raw(",\"tolerance\":");
    tol.json(&mut m);
    m.raw(",\"noise\":{\"rule\":\"median of the non-zero points at or under half of the top\",\"value\":")
        .num(round(noise, 3))
        .raw(",\"factor\":")
        .num(NOISE_FACTOR)
        .raw(",\"threshold\":")
        .num(round(threshold, 3))
        .raw("}");
    let verdict = match (n, found) {
        (0, _) => "no_ms1",
        (_, true) => "found",
        _ => "not_found",
    };
    let mut s = Out::default();
    s.raw("{\"verdict\":")
        .str(verdict)
        .raw(",\"found\":")
        .raw(if found { "true" } else { "false" })
        .raw("}");
    let mut r = Out::default();
    r.raw("{\"found\":")
        .raw(if found { "true" } else { "false" })
        .raw(",\"apex_rt\":")
        .opt(apex.map(|a| round(a.0, 4)))
        .raw(",\"apex_intensity\":")
        .opt(apex.map(|a| crate::smallint::rounded_one(a.1)))
        .raw(",\"n_scans_above\":")
        .int(above as i64)
        .raw(",\"n_ms1_scans\":")
        .int(n as i64);
    r.raw(",\"ms2_count\":")
        .int(ms2.n as i64)
        .raw(",\"ms2_first_rt\":")
        .opt(ms2.first.map(|t| round(t, 4)))
        .raw(",\"ms2_nearest_rt\":")
        .opt(ms2.nearest.map(|t| round(t.0, 4)))
        .raw(",\"ms2_nearest_precursor\":")
        .opt(ms2.nearest.map(|t| round(t.1, 4)))
        .raw("}");
    ScanOut {
        members: m.0,
        summary: s.0,
        n_bins: 1,
        rows: vec![r.0],
    }
}
