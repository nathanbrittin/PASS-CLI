//! `raw xic` (`/api/rawxic`, `docs/agenti/raw-access.md`): at this mass and time, is there a peak? Per m/z the trace of the window goes through the
//! `quant targets` integrator (`tallest`: the same area, height, S/N, shape), then through the ion counts of the file (`ionstat::quantum`, Currie
//! levels, the one-ion floor) to a verdict `peak`, `trace`, `nothing` or `no_data` that carries its rule. The verdict never changes a number.
//! The CLI, the app (`Routes::raw_xic_route`) and the site (the lazy `.wasm` `raw`) answer through here, so the bytes are one.

use crate::error::{Error, Result};
use crate::idxread::ReadAt;
use crate::ionfill::Fills;
use crate::ionscale::{self, Facts, ScanKind};
use crate::json::round;
use crate::mzcal::Spec;
use crate::polturn::{sign, taller};
use crate::rawxic_json::{ions_row_json, members_json, row_json};
use crate::routes::{Query, Routes};
use crate::scanturn::Turn;
use crate::smallint::rounded;

use crate::rawxic_judge::{judge_filled, step_seconds};

#[path = "rawxic_tallest.rs"]
mod tallest_peak;
pub use tallest_peak::{hit_of, peaks_of, tallest, tallest_of};

#[path = "rawxic_query.rs"]
pub(crate) mod query;

#[path = "rawxic_window.rs"]
mod window;

/// `raw xic` with no index (native: one reader per thread).
#[cfg(not(target_arch = "wasm32"))]
#[path = "rawxic_reader.rs"]
pub mod reader;
pub use crate::rawxic_judge::{judge, z_of, Counts, Judged};

/// Defaults of the verdict thresholds (`--set`): the S/N on the one-ion floor, the run of scans with an ion, the one-sided error of the Currie
/// levels, the shortest side window (min) and the gap between the window and a side (min).
pub const MIN_SN: f64 = 3.0;
pub const MIN_POINTS: usize = 3;
pub const ALPHA: f64 = 0.05;
pub const SIDE_MIN: f64 = 0.3;
pub const GAP_MIN: f64 = 0.05;
/// Savitzky-Golay half window (0 = automatic) and valley depth (%) of the integrator: the defaults of `quant targets`.
pub const SMOOTH_HALF: usize = 0;
pub const VALLEY_PCT: f64 = 10.0;
/// Most masses one question may hold: a longer list is refused (`err.raw.xic.many`), never cut, so a row is never missing without a word.
pub const MAX_MASSES: usize = 1000;
/// Scans probed for the ion quantum of the level.
pub const PROBE: usize = 64;
/// The estimator behind `sn` (`peakq_lrauto`), named next to the number.
pub const SN_ESTIMATOR: &str = "smoothed height over MAD of first differences (RMS fallback)";
/// Seconds per minute: the integrator works in counts x min, the answers in counts x s.
pub(crate) const SECONDS: f64 = 60.0;

/// The tallest peak of one target in one file (raw trace, rounded like `trace xic`).
#[derive(Debug, Clone, PartialEq)]
pub struct Hit {
    pub area: f64,
    pub height: f64,
    pub sn: f64,
    pub rt: f64,
    pub points: usize,
    pub shape: f64,
    pub start_rt: f64,
    pub end_rt: f64,
    /// The width numbers of the shape gates (`quant.targets` `min_half`, `max_fwhm`, `max_asym`): scans in an unbroken run at or over half the
    /// height, full width at half maximum in seconds, right half over left half at 10 % of the height (1 = symmetric, `None` = the trace does
    /// not come down inside the limits).
    pub half_pts: usize,
    pub fwhm_s: f64,
    pub asym: Option<f64>,
}

/// The thresholds of the verdict and the error of the Currie levels.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Thresholds {
    pub min_sn: f64,
    pub min_points: usize,
    pub alpha: f64,
    pub side_min: f64,
    pub gap_min: f64,
    /// The optional shape gates (all off by default): a peak that misses one is a `trace`, flagged `bad_shape`.
    pub gates: crate::shape_gates::ShapeGates,
}

impl Default for Thresholds {
    fn default() -> Self {
        Thresholds {
            min_sn: MIN_SN,
            min_points: MIN_POINTS,
            alpha: ALPHA,
            side_min: SIDE_MIN,
            gap_min: GAP_MIN,
            gates: Default::default(),
        }
    }
}

pub(crate) fn bad(name: &str, v: &str) -> Error {
    Error::new("err.raw.xic.param")
        .with("name", name.to_string())
        .with("value", v.to_string())
}

/// `ions=1[&scan_type=..][&fill_ms=..&dwell_ms=..&scan_s=..&step_da=..&mass_lo=..&mass_hi=..]`: the opt-in ion scale; `0` or no `ions` is off, any
/// other value, an unknown scan type or a time that is not positive is refused.
pub(crate) fn ions_of(
    q: &Query,
    num: impl Fn(&str) -> Result<Option<f64>>,
) -> Result<Option<(Option<ScanKind>, Facts)>> {
    match q.some("ions") {
        None | Some("0") => Ok(None),
        Some("1") => {
            let kind = match q.some("scan_type") {
                None => None,
                Some(v) => Some(ScanKind::parse(v).ok_or_else(|| bad("scan_type", v))?),
            };
            let fact = |k: &str| -> Result<Option<f64>> {
                match num(k)? {
                    Some(x) if x > 0.0 => Ok(Some(x)),
                    None => Ok(None),
                    Some(x) => Err(bad(k, &x.to_string())),
                }
            };
            let f = Facts {
                fill_ms: fact("fill_ms")?,
                dwell_ms: fact("dwell_ms")?,
                scan_s: fact("scan_s")?,
                step_da: fact("step_da")?,
                mass_lo: fact("mass_lo")?,
                mass_hi: fact("mass_hi")?,
            };
            Ok(Some((kind, f)))
        }
        Some(v) => Err(bad("ions", v)),
    }
}

/// The question of `raw xic` as the route reads it.
#[derive(Clone, Debug, PartialEq)]
pub struct Ask {
    pub mz: Vec<f64>,
    pub da: f64,
    /// No `da` in the question: how far the digits of each mass leave it open (429.2: 0.05), one per mass. Empty when `da` is given.
    pub open: Vec<f64>,
    /// The high-resolution analyzer that chose the window of a question with no `da` (`for_analyzer`).
    pub analyzer: Option<String>,
    pub rt: (f64, f64),
    pub level: u8,
    pub offset: Option<Spec>,
    pub t: Thresholds,
    /// `ions=1`: the opt-in ion scale (`ionscale`): the scan type (`scan_type=ems|epi|q1|sim|other`, else read from the scans) and the method facts.
    pub ions: Option<(Option<ScanKind>, Facts)>,
}

impl Ask {
    /// `mz=LIST&rt=A,B[&da=D][&ms_level=N][&mz_offset=TEXT][&min_sn=..&min_points=..&alpha=..&side_min=..&gap_min=..]`; a value out of its range is refused.
    pub fn of(q: &Query) -> Result<Ask> {
        let num = |k: &str| -> Result<Option<f64>> {
            match q.some(k) {
                None => Ok(None),
                Some(v) => v
                    .trim()
                    .parse::<f64>()
                    .ok()
                    .filter(|x| x.is_finite())
                    .map(Some)
                    .ok_or_else(|| bad(k, v)),
            }
        };
        let list = |k: &str| -> Result<Vec<f64>> {
            let v = q.some(k).ok_or_else(|| bad(k, ""))?;
            v.split(',')
                .map(|t| {
                    t.trim()
                        .parse::<f64>()
                        .ok()
                        .filter(|x| x.is_finite() && *x > 0.0)
                        .ok_or_else(|| bad(k, v))
                })
                .collect()
        };
        let mz = list("mz")?;
        if mz.len() > MAX_MASSES {
            return Err(Error::new("err.raw.xic.many")
                .with("count", mz.len())
                .with("max", MAX_MASSES));
        }
        let rt = q.some("rt").ok_or_else(|| bad("rt", ""))?;
        let w: Vec<f64> = rt
            .split(',')
            .filter_map(|t| t.trim().parse::<f64>().ok().filter(|x| x.is_finite()))
            .collect();
        let rt = match w[..] {
            [a, b] if a < b && rt.split(',').count() == 2 => (a, b),
            _ => return Err(bad("rt", rt)),
        };
        let d = Thresholds::default();
        let range = |k: &str, v: Option<f64>, d: f64, lo: f64, hi: f64| match v {
            None => Ok(d),
            Some(x) if x >= lo && x <= hi => Ok(x),
            Some(x) => Err(bad(k, &x.to_string())),
        };
        let count = |k: &str, v: Option<f64>, d: usize, hi: f64| match v {
            None => Ok(d),
            Some(x) if x >= 1.0 && x <= hi && x.fract() == 0.0 => Ok(x as usize),
            Some(x) => Err(bad(k, &x.to_string())),
        };
        let ions = ions_of(q, num)?;
        let mut gates = crate::shape_gates::ShapeGates::default();
        for k in ["min_half", "max_fwhm", "max_asym"] {
            if let Some(v) = q.some(k).filter(|v| gates.set(k, v) != Some(true)) {
                return Err(bad(k, v));
            }
        }
        Ok(Ask {
            mz,
            open: window::open_of(q),
            analyzer: None,
            da: range("da", num("da")?, 0.5, 1e-4, 5.0)?,
            rt,
            level: count("ms_level", num("ms_level")?, 1, 10.0)? as u8,
            offset: q.some("mz_offset").map(Spec::parse).transpose()?,
            t: Thresholds {
                min_sn: range("min_sn", num("min_sn")?, d.min_sn, 0.0, 1e6)?,
                min_points: count("min_points", num("min_points")?, d.min_points, 1e6)?,
                alpha: range("alpha", num("alpha")?, d.alpha, 1e-6, 0.5)?,
                side_min: range("side_min", num("side_min")?, d.side_min, 0.0, 1e4)?,
                gap_min: range("gap_min", num("gap_min")?, d.gap_min, 0.0, 1e4)?,
                gates,
            },
            ions,
        })
    }
}

/// The verdict of a level the file has no scan of.
fn no_level(level: u8) -> Judged {
    Judged {
        verdict: "no_data",
        rule: format!("no scan of MS level {level} in the file"),
        hit: None,
        counts: None,
        flags: Vec::new(),
    }
}

/// The rows of `ask` asked in two parts, the masses of each part being those of its key in `of` (one per mass): a row says its key under `name`. The members
/// are those of the first part that has a mass, or of the first one with no mass at all.
fn by_part<K: Copy + PartialEq>(
    ask: &Ask,
    of: &[K],
    keys: [K; 2],
    (name, word): (&str, fn(K) -> &'static str),
    mut run: impl FnMut(&Ask, K) -> Result<XicOut>,
) -> Result<XicOut> {
    let mut rows = vec![String::new(); of.len()];
    let mut members = None;
    for key in keys {
        let mine: Vec<usize> = (0..of.len()).filter(|&i| of[i] == key).collect();
        if mine.is_empty() && !(of.is_empty() && key == keys[0]) {
            continue;
        }
        let out = run(&ask.part(&mine), key)?;
        for (i, mut row) in mine.into_iter().zip(out.rows) {
            row.pop();
            rows[i] = format!("{row},\"{name}\":\"{}\"}}", word(key));
        }
        members.get_or_insert(out.members);
    }
    Ok(XicOut {
        members: members.unwrap_or_default(),
        rows,
    })
}

/// What one sample answered: the members that are not rows (no braces) and the rows, each a JSON object.
pub struct XicOut {
    pub members: String,
    pub rows: Vec<String>,
}

impl<R: ReadAt> Routes<R> {
    /// `/api/rawxic?mz=LIST&rt=A,B[&da=..][&ms_level=..][&mz_offset=..][&min_sn=..]...`: the members of `raw-xic/1` for this sample and its rows.
    pub fn raw_xic_route(&mut self, q: &Query) -> Result<Option<String>> {
        let out = self.raw_xic(&Ask::of(q)?)?;
        Ok(Some(format!(
            "{{{},\"rows\":[{}]}}",
            out.members,
            out.rows.join(",")
        )))
    }

    /// The rows of `ask` on this sample (its polarity `pol`), one per mass in the order given, and the members that say how they were made.
    pub fn raw_xic(&mut self, ask: &Ask) -> Result<XicOut> {
        let ask = &ask.for_analyzer(self.level_analyzer(ask.level)?);
        let keep = self.mz_off;
        let r = match self.mixes_polarities(ask.level) {
            Ok(true) => self.raw_xic_by_polarity(ask),
            Ok(false) => self.raw_xic_typed(ask),
            Err(e) => Err(e),
        };
        self.mz_off = keep;
        r
    }

    fn raw_xic_typed(&mut self, ask: &Ask) -> Result<XicOut> {
        match self.turns(ask.level)? {
            Some(_) => self.raw_xic_by_type(ask),
            None => self.raw_xic_at(ask),
        }
    }

    /// A run with polarity switching and no polarity in the question: each mass in the polarity where it is taller in the window (`polarity` of its row),
    /// as when the question names it.
    fn raw_xic_by_polarity(&mut self, ask: &Ask) -> Result<XicOut> {
        let mut tops = |p| {
            self.in_polarity(p, |r| {
                r.shift(ask)?;
                (ask.mz.iter().enumerate())
                    .map(|(i, &m)| r.top_in(m, ask.half(i), ask.level, ask.rt))
                    .collect::<Result<Vec<f64>>>()
            })
        };
        let of: Vec<i8> = (tops(1)?.iter().zip(tops(-1)?))
            .map(|(p, n)| taller(*p, n))
            .collect();
        by_part(ask, &of, [1, -1], ("polarity", sign), |part, pol| {
            self.in_polarity(pol, |r| r.raw_xic_typed(part))
        })
    }

    /// `raw_xic_at` in a run that takes turns: each mass in the scans of the type that answers for it (`scan_type` of its row), as in a run of that type
    /// alone. The members are those of the full scans when a mass reads them.
    fn raw_xic_by_type(&mut self, ask: &Ask) -> Result<XicOut> {
        self.shift(ask)?;
        let of: Vec<Turn> = (ask.mz.iter().enumerate())
            .map(|(i, &m)| self.type_at(m, ask.half(i), ask.level))
            .collect::<Result<_>>()?;
        let kinds = [Turn::Full, Turn::Sim];
        by_part(ask, &of, kinds, ("scan_type", Turn::name), |part, keep| {
            self.in_type(ask.level, keep, |r| r.raw_xic_at(part))
        })
    }

    /// The scan type of the scans of `level` in this sample (`ScanKind::of`).
    pub(crate) fn scan_kind(&mut self, level: u8) -> ScanKind {
        let Some(si) = self.idx.trace_section(level, self.pol) else {
            return ScanKind::Other;
        };
        let Ok(ids) = self.idx.arrays(si).map(|a| a.scan_ids.clone()) else {
            return ScanKind::Other;
        };
        let scans = &self.idx.scans;
        ScanKind::of(
            ids.iter()
                .filter_map(|&k| scans.get(k as usize))
                .map(|s| (s.scan_type(), s.filter.as_str())),
        )
    }

    /// The factor of `ions=1` with the scan type used and whether the caller named it; `None` without the opt-in.
    fn ion_scale(
        &mut self,
        ask: &Ask,
        q: Option<f64>,
    ) -> Result<Option<(Option<ionscale::Factor>, ScanKind, bool)>> {
        let Some(ions) = ask.ions.as_ref() else {
            return Ok(None);
        };
        self.ion_scale_of(ions, ask.level, q).map(Some)
    }

    /// The factor of the opt-in `ions` of a question at `level` (`q`: the accepted ion quantum), the scan type used and whether it was named. Trap scans filled for
    /// different times have the factor of one of them (`Factor::fill_ref_ms`): the caller weighs each scan (`fill_weights`) or gives no ions.
    pub(crate) fn ion_scale_of(
        &mut self,
        ions: &(Option<ScanKind>, Facts),
        level: u8,
        q: Option<f64>,
    ) -> Result<(Option<ionscale::Factor>, ScanKind, bool)> {
        let (named, facts) = ions;
        let kind = named.unwrap_or_else(|| self.scan_kind(level));
        let fills = if kind.trap() {
            self.fills(level)?
        } else {
            Fills::One
        };
        let f = match fills {
            Fills::One => ionscale::factor(kind, facts, q),
            Fills::PerScan(t) => self
                .quantum_at(level, t, PROBE)?
                .map(|q| ionscale::Factor::per_scan(kind, q.q, t)),
            Fills::Partial => None,
        };
        Ok((f, kind, named.is_some()))
    }

    /// The factor of `ions` for the scans of `level` as `trace xic --ions` works it out (the accepted ion quantum of the level probe behind it), the scan
    /// type used and whether it was named. Shared by `/api/xicions` and `peak table --ions`, so both give one factor.
    pub fn level_ion_scale(
        &mut self,
        ions: &(Option<ScanKind>, Facts),
        level: u8,
    ) -> Result<(Option<ionscale::Factor>, ScanKind, bool)> {
        let probe = self.probe(level, PROBE)?;
        let quant = crate::rawinfo::quantum_of(Some(&probe)).filter(|q| q.accepted);
        self.ion_scale_of(ions, level, quant.map(|q| q.q))
    }

    /// Whether the sample has scans at `level` (a file of SIM / MRM chromatograms alone has none).
    pub fn has_scans_at(&self, level: u8) -> bool {
        self.idx.section_of(level, self.pol).is_some()
    }

    /// The m/z offset the question asks for, set on this sample.
    fn shift(&mut self, ask: &Ask) -> Result<Option<crate::mzcal::Offset>> {
        let off = ask
            .offset
            .as_ref()
            .map(|s| s.resolve(&mut self.idx, self.pol))
            .transpose()?;
        if let Some(o) = &off {
            self.mz_off = o.da;
        }
        Ok(off)
    }

    fn raw_xic_at(&mut self, ask: &Ask) -> Result<XicOut> {
        let off = self.shift(ask)?;
        let applied = off.as_ref().is_some_and(|o| o.da != 0.0);
        let probe = self.probe(ask.level, PROBE)?;
        let quant = crate::rawinfo::quantum_of(Some(&probe));
        let q = quant.filter(|q| q.accepted).map(|q| q.q);
        let scale = self.ion_scale(ask, q)?;
        // trap scans filled for different times count with a quantum and a weight of their own
        let counting = self.counting(&probe, PROBE)?;
        let q = counting.q;
        let factor = scale.as_ref().and_then(|s| s.0.as_ref());
        let seconds = factor.map(|f| f.seconds);
        let weights = self.weights_of(ask.level, factor)?;
        let n = self.xic_len(ask.level);
        let g = &ask.t.gates;
        let mut rows: Vec<Option<String>> = vec![None; ask.mz.len()];
        let mut dt_s = 0.0;
        // the columns a sweep may hold within half the budget (`sweep_matrix` refuses more): the chunks change nothing in a column
        let per = (crate::budget::TARGET_BYTES / 2 / (8 * n.max(1))).max(1);
        for (k, chunk) in (0..ask.mz.len())
            .collect::<Vec<_>>()
            .chunks(per)
            .enumerate()
        {
            let centres: Vec<f64> = chunk.iter().map(|&i| ask.mz[i]).collect();
            self.forget_sweep();
            let m = if n == 0 {
                None
            } else {
                let halves: Vec<f64> = chunk.iter().map(|&i| ask.half(i)).collect();
                Some(self.sweep_matrix(&centres, &halves, ask.level, None)?)
            };
            let rt: Vec<f64> = m
                .as_ref()
                .map_or(Vec::new(), |m| m.rt.iter().map(|&x| round(x, 4)).collect());
            if k == 0 {
                dt_s = step_seconds(&rt);
            }
            for (c, &i) in chunk.iter().enumerate() {
                let y = m.as_ref().map_or(Vec::new(), |m| rounded(&m.y[c]));
                let j = if rt.is_empty() {
                    no_level(ask.level)
                } else {
                    judge_filled(&rt, &y, ask.rt, counting.by(), &ask.t)
                };
                let mut row = row_json(ask.mz[i], ask.half(i), ask.rt, &j, (dt_s, q), applied, g);
                if let (Some(sec), false) = (seconds, rt.is_empty()) {
                    // the same judge on the ion scale of the method: only the ions_* keys are added, nothing above changes
                    row.pop();
                    let by = (Some(1.0 / sec), weights.as_deref());
                    row += &ions_row_json(&judge_filled(&rt, &y, ask.rt, by, &ask.t), sec);
                }
                rows[i] = Some(row);
            }
            drop(m);
            self.forget_sweep();
        }
        Ok(XicOut {
            members: members_json(
                ask,
                n,
                dt_s,
                &counting.json,
                off.as_ref(),
                scale.as_ref().map(|s| (s.0.as_ref(), s.1, s.2)),
                &self.idx.trace_adds(ask.level, self.pol),
            ),
            rows: rows.into_iter().flatten().collect(),
        })
    }
}

#[cfg(test)]
#[path = "rawxic_tests.rs"]
mod tests;

#[cfg(test)]
#[path = "rawxic_ions_tests.rs"]
mod ions_tests;
