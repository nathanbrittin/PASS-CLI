//! `/api/specsum` (`spectrum get --sum`): what a summed spectrum is made of, so that a reader can judge whether it is credible: the scans added, their
//! total counts (cps summed over scans) per scan type, the ions (counts x fill time: the time `--fill-ms` states for every scan, else the one the file states
//! for each scan (index version 4, `Scan::fill_ms`), only when every scan has one) and the ion quantum of the level
//! (`ionstat::quantum`, the one of `raw info`). Read from the index only (the arrays of the section), so the site (the lazy `raw` `.wasm`), the app and
//! the CLI answer the same bytes. Nothing is subtracted: the answer says so (`background.applied`). The scans are chosen here from the section's arrays
//! (window, level, precursor within 0.6 Da), not by `select_scans`: its filters (`msn:` tree, channels) would add ~65 KB to the lazy `.wasm`. A channel comes as
//! `scans=` ranges of the scan table, which the engine resolves (`/api/channel_scans`): the lazy `.wasm` carries a range parser, not the channel code.

use crate::error::{Error, Result};
use crate::idxread::ReadAt;
use crate::idxread::Scan;
use crate::ionfill::Counting;
use crate::json::{round, Out};
use crate::routes::{Query, Routes};

/// The key of the note that says why `ions` is null.
pub const NO_FILL: &str = "note.spec.sum.noFill";
/// `NO_FILL` for an index of version 3, which has no fill-time column: the note asks for the index to be built again.
pub const NO_FILL_OLD: &str = "note.spec.sum.noFillOld";
/// Why `ions` is null for the EMS and EPI scans of a SCIEX QTRAP: their intensities are counts over the time of a mass step, not over the fill time.
pub const STEP_COUNTS: &str = "note.spec.sum.stepCounts";
/// The key of the note that says why `ions_by_quantum` is null.
pub const NO_QUANTUM: &str = "note.spec.sum.noQuantum";

/// The `background` member of a sum that subtracts nothing.
pub(crate) const NO_BACKGROUND: &str = "{\"applied\":\"none\",\"method\":null}";

/// `fill_ms` of a request: a positive number or nothing; anything else is `err.spec.fill`.
pub(crate) fn fill_of(q: &Query) -> Result<Option<f64>> {
    match q.num("fill_ms")? {
        Some(t) if t > 0.0 && t.is_finite() => Ok(Some(t)),
        Some(_) => Err(Error::new("err.spec.fill")),
        None => Ok(None),
    }
}

/// What a set of scans adds up to: scans, counts (cps), the ions of the scans that state a fill time and how many do.
#[derive(Default, Clone, Copy)]
struct Sum {
    n: usize,
    cps: f64,
    ions: f64,
    timed: usize,
    /// Some scan has intensities that do not follow its fill time (`STEP_COUNTS`).
    stepped: bool,
}

impl Sum {
    fn add(&mut self, cps: f64, fill_ms: Option<f64>) {
        self.n += 1;
        self.cps += cps;
        if let Some(t) = fill_ms {
            self.ions += cps * t / 1000.0;
            self.timed += 1;
        }
    }

    /// The ions when every scan states its fill time (`user` states one for all), else none: a part of the scans would understate them. None for
    /// trap scans, whose counts follow no fill time.
    fn ions(&self, user: Option<f64>) -> Option<f64> {
        match user {
            _ if self.stepped => None,
            Some(t) => Some(self.cps * t / 1000.0),
            None => (self.n > 0 && self.timed == self.n).then_some(self.ions),
        }
    }
}

/// Per scan type: its key and its sum.
type Types = Vec<(String, Sum)>;

/// The scans of a window as `tally` finds them: all together, per scan type, and the fill times the file states (count, smallest, largest, total in ms).
#[derive(Default)]
pub(crate) struct Tally {
    all: Sum,
    types: Types,
    fills: (f64, f64, f64),
    /// The counts of all the scans, each times its weight (`Counting`).
    weighed: f64,
}

impl<R: ReadAt> Routes<R> {
    /// `/api/specsum?rt0=A&rt1=B[&level=N][&precursor=P][&fill_ms=T][&scans=RANGES]`: the evidence of the summed spectrum of the window, only of the
    /// scans `scans` names when given (a channel, `/api/channel_scans`); `None` when the request has no window.
    pub fn spec_sum_route(&mut self, q: &Query) -> Result<Option<String>> {
        let (Some(rt0), Some(rt1)) = (q.num("rt0")?, q.num("rt1")?) else {
            return Ok(None);
        };
        let level = q.level();
        let fill = fill_of(q)?;
        let precursor = q.num("precursor")?;
        let mask = scan_mask(q.some("scans"), self.idx.scans.len())?;
        let win = (rt0.min(rt1), rt0.max(rt1));
        let sum = |r: &mut Self| {
            r.sum_evidence(
                level,
                win,
                (precursor, mask.as_deref()),
                fill,
                NO_BACKGROUND,
            )
        };
        // the scans of the mean spectrum of the window, unless the request names its own
        let keep = self.type_in(level, win)?;
        Ok(Some(match &mask {
            Some(_) => sum(self)?,
            None => self.in_type(level, keep, sum)?,
        }))
    }

    /// The evidence of the sum of a window (of the scans of `mask` when given), with the `background` member the caller states (`NO_BACKGROUND` or what
    /// `specpeak` subtracted).
    pub(crate) fn sum_evidence(
        &mut self,
        level: u8,
        (lo, hi): (f64, f64),
        (precursor, mask): (Option<f64>, Option<&[bool]>),
        fill: Option<f64>,
        background: &str,
    ) -> Result<String> {
        // the precursor window of the nominal-mass spectrum (`/api/spectrum` widens it in ppm only for a high-resolution centroid file, which `--sum` never sends)
        let prec = (precursor, 0.6);
        let probe = self.probe(level, crate::rawxic::PROBE)?;
        let counting = self.counting(&probe, crate::rawxic::PROBE)?;
        let t = self.tally(level, (lo, hi), prec, (mask, &counting))?;
        // an index of version 3 has no fill-time column: the note asks for it to be built again
        let old = self.idx.version < 4;
        Ok(answer(level, (fill, old), &t, &counting, background))
    }

    /// The scans of a window of one level (inside it, in `mask` when given and, for a product-ion level, near the precursor): how many, their counts, and the
    /// same per scan type (in order of first appearance). Read from the arrays of the section and the scan table, borrowed.
    pub(crate) fn tally(
        &mut self,
        level: u8,
        (lo, hi): (f64, f64),
        (precursor, tol): (Option<f64>, f64),
        (mask, counting): (Option<&[bool]>, &Counting),
    ) -> Result<Tally> {
        let mut t = Tally {
            fills: (f64::INFINITY, 0.0, 0.0),
            ..Tally::default()
        };
        let si = match mask {
            Some(_) => self.idx.section_of(level, self.pol),
            None => self.idx.trace_section(level, self.pol),
        };
        let Some(si) = si else {
            return Ok(t);
        };
        let want = if level > 1 { precursor } else { None };
        let (ar, scans) = self.idx.arrays_scans(si)?;
        for j in 0..ar.rt.len() {
            let id = ar.scan_ids[j] as usize;
            let s = &scans[id];
            if ar.rt[j] < lo
                || mask.is_some_and(|m| !m.get(id).copied().unwrap_or(false))
                || ar.rt[j] > hi
                || want.is_some_and(|p| (s.prec(-1.0) - p).abs() > tol)
            {
                continue;
            }
            let (key, c, f) = (scan_type(s), ar.sumint[j], s.fill_ms());
            let stepped = matches!(s.scan_type(), Some("EMS" | "EPI"));
            t.all.add(c, f);
            t.weighed += c * counting.weight(j);
            t.all.stepped |= stepped;
            if let Some(f) = f {
                t.fills = (t.fills.0.min(f), t.fills.1.max(f), t.fills.2 + f);
            }
            match t.types.iter_mut().find(|k| k.0 == key) {
                Some(k) => {
                    k.1.add(c, f);
                    k.1.stepped |= stepped;
                }
                None => {
                    let mut m = Sum {
                        stepped,
                        ..Sum::default()
                    };
                    m.add(c, f);
                    t.types.push((key, m));
                }
            }
        }
        Ok(t)
    }
}

/// `scans=A-B,C,...` (indices of the scan table, as `/api/channel_scans` writes them) as a mask over the `n` scans; `err.request.badNumber` for a range that
/// is not one or lies outside the table.
pub(crate) fn scan_mask(v: Option<&str>, n: usize) -> Result<Option<Vec<bool>>> {
    let Some(v) = v else { return Ok(None) };
    let bad = || Error::new("err.request.badNumber").with("name", "scans");
    let mut m = vec![false; n];
    for part in v.split(',') {
        let (a, b) = part.split_once('-').unwrap_or((part, part));
        let (a, b): (usize, usize) = (a.parse().map_err(|_| bad())?, b.parse().map_err(|_| bad())?);
        if a > b || b >= n {
            return Err(bad());
        }
        m[a..=b].iter_mut().for_each(|x| *x = true);
    }
    Ok(Some(m))
}

/// The type of a scan for the split of a sum, as `Scan::key` names it for the survey and the product-ion scans (the filter without its range, or analyzer and
/// polarity, level and activation) but without that function's Unicode tables and MSn path, which weigh ~10 KB in the lazy `.wasm`: an MS3 scan is named by its
/// level and last activation only. `specsum_tests` pins the two names equal for the survey and product-ion scans of the instrument families.
pub(crate) fn scan_type(s: &Scan) -> String {
    // ASCII only (the spaces of a filter are ASCII): no Unicode tables in the lazy `.wasm`
    let f = s.filter.trim_end_matches(' ');
    if s.level <= 1 {
        let t = match f
            .strip_suffix(']')
            .and_then(|t| t.rfind('[').map(|p| &t[..p]))
        {
            Some(t) => t.trim_end_matches(' '),
            None => f,
        };
        return if t.is_empty() { "ms1".into() } else { t.into() };
    }
    let mut o = String::new();
    let mut w = f.split(' ').filter(|x| !x.is_empty());
    if let (Some(a), Some(b @ ("+" | "-"))) = (w.next(), w.next()) {
        o.push_str(a);
        o.push(' ');
        o.push_str(b);
        o.push(' ');
    }
    o.push_str("ms");
    o.push_str(&s.level.to_string());
    let act = s
        .act
        .as_deref()
        .filter(|a| !a.is_empty())
        .or_else(|| s.path.as_ref().and_then(|p| p.last()).map(|l| l.1.as_str()))
        .unwrap_or("");
    if !act.is_empty() {
        o.push_str(" @");
        o.extend(act.chars().map(|c| c.to_ascii_lowercase()));
    }
    o
}

/// The answer text (see the module header for the keys). `fill`: the time the user states (ms) and whether the index is of version 3.
fn answer(
    level: u8,
    (fill, old): (Option<f64>, bool),
    t: &Tally,
    counting: &Counting,
    background: &str,
) -> String {
    let opt = |o: &mut Out, v: Option<f64>| match v {
        Some(v) => {
            o.num(crate::smallint::rounded_one(v));
        }
        None => {
            o.raw("null");
        }
    };
    let mut o = Out::default();
    o.raw("{\"mode\":\"sum\",\"ms_level\":")
        .int(i64::from(level));
    o.raw(",\"n_scans\":").int(t.all.n as i64);
    o.raw(",\"counts_cps\":")
        .num(crate::smallint::rounded_one(t.all.cps));
    o.raw(",\"fill_time\":{\"ms\":");
    let ions = t.all.ions(fill);
    match fill {
        Some(f) => {
            o.num(f).raw(",\"source\":\"user\",\"note\":");
            match t.all.stepped {
                true => o.str(STEP_COUNTS),
                false => o.raw("null"),
            }
        }
        // the file's times: the mean, the range and how many scans state one; the note says why when some or all lack it
        None if t.all.timed > 0 => {
            let (lo, hi, sum) = t.fills;
            o.num(round(sum / t.all.timed as f64, 3))
                .raw(",\"source\":\"file\",\"min_ms\":")
                .num(round(lo, 3))
                .raw(",\"max_ms\":")
                .num(round(hi, 3))
                .raw(",\"n_timed\":")
                .int(t.all.timed as i64)
                .raw(",\"note\":");
            match ions {
                Some(_) => o.raw("null"),
                None if t.all.stepped => o.str(STEP_COUNTS),
                None => o.str(NO_FILL),
            }
        }
        None => o
            .raw("null,\"source\":\"none\",\"note\":")
            .str(match (t.all.stepped, old) {
                (true, _) => STEP_COUNTS,
                (_, true) => NO_FILL_OLD,
                _ => NO_FILL,
            }),
    };
    o.raw("},\"ions\":");
    opt(&mut o, ions);
    o.raw(",\"by_scan_type\":[");
    for (i, (k, m)) in t.types.iter().enumerate() {
        o.raw(if i > 0 { "," } else { "" }).raw("{\"scan_type\":");
        o.str(k).raw(",\"n_scans\":").int(m.n as i64);
        o.raw(",\"counts_cps\":")
            .num(crate::smallint::rounded_one(m.cps))
            .raw(",\"ions\":");
        opt(&mut o, m.ions(fill));
        o.raw("}");
    }
    o.raw("],\"ion_quantum\":").raw(&counting.json);
    o.raw(",\"ions_by_quantum\":");
    opt(&mut o, counting.q.map(|q| t.weighed / q));
    o.raw(",\"ions_by_quantum_note\":");
    match counting.q {
        Some(_) => o.raw("null"),
        None => o.str(NO_QUANTUM),
    };
    o.raw(",\"background\":").raw(background).raw("}");
    o.0
}
