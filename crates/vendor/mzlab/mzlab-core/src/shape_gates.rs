//! The optional peak-shape gates (`min_half`, `max_fwhm`, `max_asym`) in one place: `quant.targets`, `raw xic`, `peak auto-lr`, `peak table --auto`,
//! `chrom.transitions` and the Dig judge a peak through here, so a limit means the same on every surface. All three off (0) is the default and
//! judges nothing; a gate that is off is still listed with its measured value, so the number that would separate the peaks can be read.

use crate::peakq_lrauto::LrAuto;
use crate::rawxic::Hit;

/// The three limits, each `0` = off.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct ShapeGates {
    /// Fewest scans in an unbroken run at or over half the height.
    pub min_half: usize,
    /// Widest full width at half maximum, seconds.
    pub max_fwhm: f64,
    /// Largest asymmetry at 10 % of the height (the larger of right/left and left/right; 1 = symmetric).
    pub max_asym: f64,
}

/// One check: what was measured, the limit, and whether the peak passed. `min` limits are `value >= limit`, the others `value <= limit`.
/// `limit` is `None` for a gate that is off (the value is listed, nothing is judged).
#[derive(Debug, Clone, PartialEq)]
pub struct Check {
    pub name: &'static str,
    /// `None`: the trace gave no number (an asymmetry on a peak that does not come down inside its limits); such a check passes.
    pub value: Option<f64>,
    pub limit: Option<f64>,
    pub min: bool,
    pub pass: bool,
}

impl ShapeGates {
    /// Whether any gate is on.
    pub fn on(&self) -> bool {
        self.min_half > 0 || self.max_fwhm > 0.0 || self.max_asym > 0.0
    }

    /// One `--set`/query value: `Some(true)` if `name` is a gate and `text` a valid limit (stored), `Some(false)` if the value is out of range,
    /// `None` if `name` is not a gate. A caller turns `Some(false)` into its own parameter error.
    pub fn set(&mut self, name: &str, text: &str) -> Option<bool> {
        let n = text.trim().parse::<f64>().ok().filter(|x| x.is_finite());
        Some(match name {
            "min_half" => n
                .filter(|x| *x >= 0.0 && x.fract() == 0.0)
                .map(|x| self.min_half = x as usize)
                .is_some(),
            "max_fwhm" => n.filter(|x| *x >= 0.0).map(|x| self.max_fwhm = x).is_some(),
            "max_asym" => n
                .filter(|x| *x == 0.0 || *x >= 1.0)
                .map(|x| self.max_asym = x)
                .is_some(),
            _ => return None,
        })
    }

    /// The three checks of `h`, in a fixed order, the shape ones judged only when set.
    pub fn checks(&self, h: &Hit) -> Vec<Check> {
        self.measured(h.half_pts, h.fwhm_s, h.asym)
    }

    /// The three checks of the peak between scans `lo` and `hi` of the raw trace `(rt, y)` (minutes), measured and rounded as `rawxic::hit_of`
    /// does: the Dig (`tp.dig_lr`), whose peaks come from `peak1d`, not from the `LrAuto` integrator.
    pub fn window_checks(&self, rt: &[f64], y: &[f64], lo: usize, hi: usize) -> Vec<Check> {
        let (half_pts, fwhm) = crate::peakq::half_width(rt, y, lo, hi);
        let asym = crate::peakq::quality(rt, y, lo, hi, 0.0).asymmetry;
        self.measured(
            half_pts,
            crate::json::round(fwhm * 60.0, 2),
            asym.map(|a| crate::json::round(a, 2)),
        )
    }

    fn measured(&self, half_pts: usize, fwhm_s: f64, asym: Option<f64>) -> Vec<Check> {
        // the larger of right/left and left/right, so a front and a tail of the same weight both count
        let asym = asym.map(|a| {
            let a = if a > 0.0 {
                a.max(1.0 / a).min(9999.0)
            } else {
                9999.0
            };
            (a * 100.0).round() / 100.0
        });
        let on = self.min_half > 0;
        let max = |name, v: Option<f64>, limit: f64| Check {
            name,
            value: v,
            limit: (limit > 0.0).then_some(limit),
            min: false,
            pass: limit <= 0.0 || v.is_none_or(|v| v <= limit),
        };
        vec![
            Check {
                name: "half_pts",
                value: Some(half_pts as f64),
                limit: on.then_some(self.min_half as f64),
                min: true,
                pass: !on || half_pts >= self.min_half,
            },
            max("fwhm_s", Some(fwhm_s), self.max_fwhm),
            max("asym", asym, self.max_asym),
        ]
    }

    /// The checks of every peak of `r` (found on the trace `rt`, `y`), in the order of `r.peaks`: `peak auto-lr` and `peak table --auto`.
    /// Empty lists while every gate is off: nothing is measured then.
    pub fn lr_checks(&self, rt: &[f64], y: &[f64], r: &LrAuto) -> Vec<Vec<Check>> {
        if !self.on() {
            return vec![Vec::new(); r.peaks.len()];
        }
        r.peaks
            .iter()
            .map(|pk| self.checks(&crate::rawxic::hit_of(rt, y, pk, r.noise)))
            .collect()
    }

    /// The checks of the peak between the scans `lo` and `hi` of a trace, for an integrator that gives edges and no `Hit` (`chrom.transitions`):
    /// measured as `raw xic` measures them (`peakq::half_width`, `peakq::asymmetry`; `rt` in minutes, the width in seconds).
    pub fn span_checks(&self, rt: &[f64], y: &[f64], lo: usize, hi: usize) -> Vec<Check> {
        let (half_pts, fwhm) = crate::peakq::half_width(rt, y, lo, hi);
        let asym = crate::peakq::asymmetry(rt, y, lo, hi);
        let round = crate::json::round;
        self.checks(&Hit {
            area: 0.0,
            height: 0.0,
            sn: 0.0,
            rt: 0.0,
            points: hi.saturating_sub(lo) + 1,
            shape: 0.0,
            start_rt: 0.0,
            end_rt: 0.0,
            half_pts,
            fwhm_s: round(fwhm * 60.0, 2),
            asym: asym.map(|a| round(a, 2)),
        })
    }

    /// The three limits as keys to append to a JSON object, `,"min_half":..,"max_fwhm":..,"max_asym":..` (empty while every gate is off, so the
    /// bytes of the defaults stay).
    pub fn params_json(&self) -> String {
        if !self.on() {
            return String::new();
        }
        let mut o = crate::json::Out::default();
        o.raw(",\"min_half\":")
            .int(self.min_half as i64)
            .raw(",\"max_fwhm\":")
            .num(self.max_fwhm)
            .raw(",\"max_asym\":")
            .num(self.max_asym);
        o.0
    }

    /// The checks that failed.
    pub fn failed(&self, h: &Hit) -> Vec<Check> {
        self.checks(h).into_iter().filter(|c| !c.pass).collect()
    }
}

impl Check {
    /// `half_pts 2 < 3`: the failed check as one phrase with its number and limit.
    pub fn phrase(&self) -> String {
        let v = self.value.map_or("none".to_string(), |v| v.to_string());
        let l = self.limit.map_or("off".to_string(), |l| l.to_string());
        format!(
            "{} {} {} {}",
            self.name,
            v,
            if self.min { "<" } else { ">" },
            l
        )
    }
}

/// The checks as a JSON array in the shape of `quant-targets-log/1` `checks[]`: `name`, `value`, `limit` (null while off), `op`, `pass`.
pub fn checks_json(cs: &[Check]) -> String {
    let mut o = crate::json::Out::default();
    o.raw("[");
    for (i, c) in cs.iter().enumerate() {
        o.raw(if i > 0 { ",{\"name\":" } else { "{\"name\":" })
            .str(c.name)
            .raw(",\"value\":")
            .opt(c.value)
            .raw(",\"limit\":")
            .opt(c.limit)
            .raw(",\"op\":")
            .str(if c.min { ">=" } else { "<=" })
            .raw(",\"pass\":")
            .raw(if c.pass { "true}" } else { "false}" });
    }
    o.raw("]");
    o.0
}

#[cfg(test)]
#[path = "shape_gates_lr_tests.rs"]
mod lr_tests;
