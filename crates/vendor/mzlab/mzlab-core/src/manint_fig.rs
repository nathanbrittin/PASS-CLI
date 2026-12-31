//! Optional figure columns of `manint::table_text` (`columns` of the windows document): `state` (the value-state word of the window), `sn` (S/N against the noise zone the user picked), `fig`
//! (width at half height, plates, USP tailing) and `quality` (Gaussian similarity, asymmetry at 10 %, noise score). Port of `chromPeak` / `noiseSD` of
//! the page's former dialog, so the numbers of the one table equal it; the figures are measured on the window's own baseline.

use super::*;
use crate::peakq;
use crate::peakq_lr::noise_sd;
use crate::peaks::noise_level;

/// The column groups asked for.
#[derive(Clone, Copy, Default)]
pub(super) struct Cols {
    pub sn: bool,
    pub fig: bool,
    pub quality: bool,
    pub state: bool,
    pub engine: bool,
    /// What the noise region holds (`manint_noise`): scans, SD, flags.
    pub noise: bool,
    /// The automatic integration next to the manual one (`manint_vsauto`), with the numbers it runs with.
    pub auto: bool,
    /// The ion ratio of each qualifier against the quantifier of its precursor, judged against the standards (`manint_ionratio`).
    pub ion: bool,
    pub lr: crate::peakq_lrauto::LrAutoParams,
    /// The cells of the group, given by the caller: none with the ion scale (`manual_table_ions`), so the lazy `.wasm` `raw` does not carry the automatic integration.
    pub auto_fn: Option<AutoFn>,
}

/// The function that writes the cells of the `auto` group of one row.
pub(super) type AutoFn = fn(&Trace, &Row, crate::peakq_lrauto::LrAutoParams) -> String;
/// The `auto` cells of `table_text` (the app, the CLI and the `rotte` module).
pub(super) const AUTO_CELLS: AutoFn = vsauto::cells;

/// The header cells of each group, in the order the groups are written.
pub const SN_HEAD: &str = ",sn_zone";
pub const FIG_HEAD: &str = ",w_half_min,plates,tailing";
pub const QUALITY_HEAD: &str = ",gaussian,asymmetry,noise_score";
/// The value-state word of the window (`value_word::origin_state` of its `origin`).
pub const STATE_HEAD: &str = ",state,flag";
/// `area_pos` = the `area` of `peak auto-lr` (the part above the window's line); `sn_engine` = its `sn` (the engine's noise), as the `--auto` window carries it.
pub const ENGINE_HEAD: &str = ",area_pos,sn_engine";
/// The `flag` of a window whose signed area is negative: it was found or placed but holds less above its line than under it.
pub const NEGATIVE_AREA: &str = "negative_area";
/// The flag of an engine window (`peak table --auto`) that missed a shape gate: its state is `forced`.
pub const BAD_SHAPE: &str = "bad_shape";
/// The flag of a window of another sample that kept its edges and cuts the peak, which comes earlier or later there (`manint_follow::cut_of`).
pub const CUT_EDGE: &str = "cut_edge";
/// Which quantity each name of the table is, as `--json` prints it (`definitions`).
pub const DEFINITIONS_JSON: &str = "{\"area\":\"counts x s above minus under the window baseline (signed; area_signed of peak auto-lr)\",\"area_pos\":\"counts x s above the window baseline, the part under it left out (area of peak auto-lr)\",\"snr\":\"peak1d S/N around the window (the noise of its own search; not the sn of peak auto-lr); a trace with a unit, as a UV one: height above the line between the edges over the noise of peak auto-lr, so a drift is in neither\",\"sn_engine\":\"height over the noise of the whole trace, the engine's S/N (sn of peak auto-lr); empty for a window you drew\",\"flag\":\"negative_area = the signed area is below 0, state forced; cut_edge = the window of another sample kept its edges and cuts the peak: moved by shift_min it would hold more area (cut_pct)\"}";

/// The windows alone (an array), or `{"windows": [...], "columns": ["sn", "fig", "quality", "state", "engine", "noise", "auto"], "auto_params": {...}}` to add the optional columns.
/// `auto`: the cells of the `auto` group this table can write; asking for the group without them is `err.manint.autoIons` (the ion scale leaves it out).
pub(super) fn split(doc: &Value, auto: Option<AutoFn>) -> Result<(&Value, Cols)> {
    match doc {
        Value::Obj(_) => {
            let mut c = Cols::of(doc.get("columns"))?;
            c.lr = vsauto::params_of(doc)?;
            c.auto_fn = auto;
            if c.auto && auto.is_none() {
                return Err(Error::new("err.manint.autoIons"));
            }
            Ok((doc.get("windows").unwrap_or(&Value::Null), c))
        }
        _ => Ok((doc, Cols::default())),
    }
}

impl Cols {
    /// The groups named in `columns` (a JSON array of `sn`, `fig`, `quality`, `state`); an unknown name is an error, never ignored.
    pub(super) fn of(v: Option<&Value>) -> Result<Cols> {
        let mut c = Cols::default();
        for n in v.map_or(&[][..], Value::arr) {
            match n.str() {
                Some("sn") => c.sn = true,
                Some("fig") => c.fig = true,
                Some("quality") => c.quality = true,
                Some("state") => c.state = true,
                Some("engine") => c.engine = true,
                Some("noise") => c.noise = true,
                Some("auto") => c.auto = true,
                Some("ionratio") => c.ion = true,
                other => {
                    return Err(Error::new("err.manint.columns").with("column", other.unwrap_or("")))
                }
            }
        }
        Ok(c)
    }
    /// How many cells the groups add to a row.
    pub(super) fn count(&self) -> usize {
        3 * usize::from(self.quality)
            + 3 * usize::from(self.fig)
            + usize::from(self.sn)
            + 2 * usize::from(self.state)
            + 2 * usize::from(self.engine)
            + 3 * usize::from(self.noise)
            + 5 * usize::from(self.auto)
            + 5 * usize::from(self.ion)
    }
    pub(super) fn any(&self) -> bool {
        self.count() > 0
    }
    /// The header cells to append (with the leading commas).
    pub(super) fn head(&self) -> String {
        let mut s = String::new();
        if self.sn {
            s += SN_HEAD;
        }
        if self.fig {
            s += FIG_HEAD;
        }
        if self.quality {
            s += QUALITY_HEAD;
        }
        if self.state {
            s += STATE_HEAD;
        }
        if self.engine {
            s += ENGINE_HEAD;
        }
        if self.noise {
            s += noise::NOISE_HEAD;
        }
        if self.auto {
            s += vsauto::AUTO_HEAD;
        }
        if self.ion {
            s += super::ionratio::IONRATIO_HEAD;
        }
        s
    }
    /// The cells of one row (with the leading commas): empty where the figure cannot be measured.
    pub(super) fn cells(&self, t: &Trace, r: &Row) -> String {
        let mut s = String::new();
        let num = |v: Option<f64>, d: usize| {
            v.filter(|x| x.is_finite())
                .map_or(String::new(), |x| format!("{x:.d$}"))
        };
        if self.sn {
            let sn = r.zone.and_then(|z| zone_sn(t, r, z)).filter(|&v| v > 0.0);
            s += &format!(",{}", num(sn, 1));
        }
        if self.fig {
            let f = chrom_peak(&t.t, &t.y, r.a, r.b, r.bl);
            s += &format!(
                ",{},{},{}",
                num(f.and_then(|f| f.w50), 3),
                num(f.and_then(|f| f.plates).map(f64::round), 0),
                num(f.and_then(|f| f.tailing), 2)
            );
        }
        if self.quality {
            let (lo, hi) = (near_idx(&t.t, r.a), near_idx(&t.t, r.b));
            let n = t.t.len().min(t.y.len());
            let q = (lo < hi && hi < n)
                .then(|| peakq::quality(&t.t[..n], &t.y[..n], lo, hi, noise_level(&t.y[..n])));
            s += &format!(
                ",{},{},{}",
                num(q.as_ref().map(|q| q.gaussian), 3),
                num(q.as_ref().and_then(|q| q.asymmetry), 2),
                num(q.as_ref().map(|q| q.noise_score), 2)
            );
        }
        if self.state {
            // an area under its line is no detected peak: forced with the flag, never a silent `detected`
            // and so is an engine peak that missed a shape gate of `--auto` (`bad_shape`)
            let (neg, gate) = (r.area < 0.0, r.eng.1);
            let w = crate::value_word::origin_state(r.origin);
            let w = if (neg || gate) && w == crate::value_word::DETECTED {
                crate::value_word::FORCED
            } else {
                w
            };
            let flags: Vec<&str> = [
                (neg, NEGATIVE_AREA),
                (gate, BAD_SHAPE),
                (r.cut.is_some(), CUT_EDGE),
            ]
            .iter()
            .filter_map(|&(on, f)| on.then_some(f))
            .collect();
            s += &format!(",{w},{}", flags.join(";"));
        }
        if self.engine {
            s += &format!(
                ",{},{}",
                sci(r.area + r.below.unwrap_or(0.0), 5),
                num(r.eng.0, 2)
            );
        }
        if self.noise {
            s += &noise::cells(&t.t, &t.y, r.zone);
        }
        if let (true, Some(f)) = (self.auto, self.auto_fn) {
            s += &f(t, r, self.lr);
        }
        if self.ion {
            s += &r.ion.cells();
        }
        s
    }
}

/// The S/N of a row against the noise stretch `z`: its height over the SD of the stretch. The height of a window measured from zero holds the
/// background too, which is no signal: it counts from the mean level of the stretch. `None` where the SD is undefined or 0.
fn zone_sn(t: &Trace, r: &Row, z: [f64; 2]) -> Option<f64> {
    let sd = noise_sd(&t.t, &t.y, z[0], z[1]).filter(|&v| v > 0.0)?;
    let level = if r.base == Baseline::Zero.name() {
        let (lo, hi) = (z[0].min(z[1]), z[0].max(z[1]));
        let inside = (t.t.iter().zip(&t.y)).filter(|(x, _)| **x >= lo && **x <= hi);
        let (n, sum) = inside.fold((0.0, 0.0), |(n, s), (_, y)| (n + 1.0, s + y));
        sum / f64::max(n, 1.0)
    } else {
        0.0
    };
    Some((r.height - level) / sd)
}

/// What an `--auto` window says of the engine: its `sn`, and whether a shape gate forced it (`"state": "forced"` on an `auto`/`unmatched` window).
pub(super) fn engine_of(w: &Value) -> (Option<f64>, bool) {
    let forced = w.get("state").and_then(Value::str) == Some(crate::value_word::FORCED);
    (
        w.get("sn").and_then(Value::f64).filter(|v| v.is_finite()),
        forced,
    )
}

/// What the figure columns need of a window: its baseline as `[t0, y0, t1, y1]` (`None`: `edges`) and the noise stretch it names.
pub(super) fn inputs(
    base: Baseline,
    w: &Value,
    file: usize,
) -> (Option<[f64; 4]>, Option<[f64; 2]>) {
    let bl = match base {
        Baseline::Zero => Some([0.0, 0.0, 1.0, 0.0]),
        Baseline::Line { t0, y0, t1, y1 } => Some([t0, y0, t1, y1]),
        Baseline::Edges => None,
    };
    let zone = match nums(w.get("noise"))[..] {
        [a, b] if a.is_finite() && b.is_finite() => Some([a, b]),
        _ => None,
    };
    // `"noise_scope": "file"`: the region belongs to the window's own sample, a sample that follows the window never measures it
    let own = w.get("file").and_then(Value::f64).map(|f| f as usize);
    let zone = zone
        .filter(|_| w.get("noise_scope").and_then(Value::str) != Some("file") || own == Some(file));
    (bl, zone)
}

/// The figures of one peak.
#[derive(Clone, Copy)]
pub(super) struct Fig {
    pub w50: Option<f64>,
    pub plates: Option<f64>,
    pub tailing: Option<f64>,
}

/// Where the corrected signal `c` (index from `i0`) crosses `level` going away from the apex `ap`: `dir` -1 (front) or +1 (back); `None` if never inside [i0, i1].
fn cross(
    t: &[f64],
    c: &[f64],
    i0: usize,
    ap: usize,
    i1: usize,
    level: f64,
    dir: isize,
) -> Option<f64> {
    let mut j = ap as isize;
    while if dir < 0 {
        j > i0 as isize
    } else {
        j < i1 as isize
    } {
        let k = j + dir;
        let (cj, ck) = (c[j as usize - i0], c[k as usize - i0]);
        if ck <= level {
            let d = cj - ck;
            let f = (cj - level) / if d == 0.0 { 1.0 } else { d };
            return Some(t[j as usize] + (t[k as usize] - t[j as usize]) * f);
        }
        j += dir;
    }
    None
}

/// Width at half height (min), plates N = 5.54 (tR / w) squared and USP tailing at 5 % of the height of the peak between the edges `a` and `b`, over the
/// baseline `bl` = `[t0, y0, t1, y1]` (`None`: the line between the 3-point means of the edges). `None` for a peak of under 3 points or no height.
pub(super) fn chrom_peak(
    t: &[f64],
    y: &[f64],
    a: f64,
    b: f64,
    bl: Option<[f64; 4]>,
) -> Option<Fig> {
    let n = t.len().min(y.len());
    if n < 2 {
        return None;
    }
    let (i0, i1) = (near_idx(&t[..n], a.min(b)), near_idx(&t[..n], a.max(b)));
    if i1 < i0 + 2 {
        return None;
    }
    let on = |p: [f64; 4], x: f64| {
        p[1] + (p[3] - p[1]) * (x - p[0]) / if p[2] == p[0] { 1.0 } else { p[2] - p[0] }
    };
    let (ya, yb) = match bl {
        Some(p) => (on(p, t[i0]), on(p, t[i1])),
        None => (edge3(&y[..n], i0), edge3(&y[..n], i1)),
    };
    let span = if t[i1] == t[i0] { 1.0 } else { t[i1] - t[i0] };
    let z = crate::baseline::floor(&y[..n]);
    let c: Vec<f64> = (i0..=i1)
        // held at the floor of the trace as the area is (`Baseline::at`)
        .map(|j| y[j] - (ya + (yb - ya) * (t[j] - t[i0]) / span).max(z))
        .collect();
    let ap = (i0..=i1).fold(i0, |m, j| if c[j - i0] > c[m - i0] { j } else { m });
    let h = c[ap - i0];
    if h.is_nan() || h <= 0.0 {
        return None;
    }
    let at = |f: f64| {
        (
            cross(t, &c, i0, ap, i1, h * f, -1),
            cross(t, &c, i0, ap, i1, h * f, 1),
        )
    };
    let ((l50, r50), (l05, r05), tr) = (at(0.5), at(0.05), t[ap]);
    let w50 = l50.zip(r50).map(|(l, r)| r - l);
    Some(Fig {
        w50,
        plates: w50.filter(|&w| w != 0.0).map(|w| 5.54 * (tr / w).powi(2)),
        tailing: l05
            .zip(r05)
            .filter(|&(l, _)| tr > l)
            .map(|(l, r)| (r - l) / (2.0 * (tr - l))),
    })
}

#[path = "manint_noise.rs"]
pub mod noise;
#[path = "manint_vsauto.rs"]
mod vsauto;
pub use vsauto::{auto_summary, AUTO_HEAD};

#[cfg(test)]
#[path = "manint_fig_tests.rs"]
mod tests;
