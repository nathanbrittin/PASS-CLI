//! The internal RT reference of a trace (`rtref=MZ@RT[:SPAN]` on `/api/xic`, `/api/rtref`, `trace xic --rt-ref`): the tallest peak of a known ion
//! near where it is expected gives the shift of the file, and the RT axis of the trace is written in the reference frame (rt - shift). A weak,
//! clipped or ambiguous reference moves nothing (shift 0) and its evidence says why. Opt-in: without `rtref` no byte of any answer changes.

use crate::error::{Error, Result};
use crate::idxread::ReadAt;
use crate::json::{round, Out};
use crate::peakq_lrauto::{lr_auto_integrate, LrAutoParams};
use crate::routes::{Query, Routes};

/// Default and limits of the half-width of the search window around the expected RT, minutes (the `rt_span` of `quant.targets`).
pub const SPAN: f64 = 0.6;
const SPAN_MIN: f64 = 0.05;
const SPAN_MAX: f64 = 5.0;
/// A reference under this S/N or with fewer points moves nothing (`weak`).
pub const MIN_SN: f64 = 3.0;
const MIN_POINTS: usize = 3;
/// A second peak of at least this fraction of the tallest (and over `MIN_SN`) makes the reference `ambiguous`.
const RIVAL: f64 = 0.5;

/// `MZ@RT[:SPAN]`: the m/z of the reference ion, the RT it is expected at and the half-width of the search, minutes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Spec {
    pub mz: f64,
    pub rt: f64,
    pub span: f64,
}

impl Spec {
    /// `err.rt.ref.spec` (not that form) or `err.rt.ref.span` (span outside 0.05 to 5 min).
    pub fn parse(s: &str) -> Result<Spec> {
        let bad = || Error::new("err.rt.ref.spec").with("text", s.to_string());
        let num = |t: &str| t.trim().parse::<f64>().ok().filter(|x| x.is_finite());
        // byte search: a `char` pattern would pull the str searcher into the wasm
        let at = s.bytes().position(|c| c == b'@').ok_or_else(bad)?;
        let rest = &s[at + 1..];
        let (t, sp) = match rest.bytes().position(|c| c == b':') {
            Some(i) => (&rest[..i], Some(&rest[i + 1..])),
            None => (rest, None),
        };
        let mz = num(&s[..at]).filter(|m| *m > 0.0).ok_or_else(bad)?;
        let rt = num(t).filter(|t| *t >= 0.0).ok_or_else(bad)?;
        let span = match sp {
            None => SPAN,
            Some(v) => num(v).ok_or_else(bad)?,
        };
        if !(SPAN_MIN..=SPAN_MAX).contains(&span) {
            return Err(Error::new("err.rt.ref.span").with("span", format!("{span}")));
        }
        Ok(Spec { mz, rt, span })
    }
}

/// What the reference said in one file.
#[derive(Debug, Clone, PartialEq)]
pub struct Shift {
    pub spec: Spec,
    pub search: (f64, f64),
    pub apex: Option<f64>,
    pub sn: Option<f64>,
    pub peaks: usize,
    /// The second tallest peak of the search: apex RT and height over the tallest.
    pub runner_up: Option<(f64, f64)>,
    /// `ok` (applied) or `edge`, `ambiguous`, `weak`, `not_found` (shift 0).
    pub status: &'static str,
    pub shift: f64,
}

impl Shift {
    /// `"rt_shift_min":S,"rt_ref":{...}`: the members a trace or `/api/rtref` carries.
    pub fn members(&self) -> String {
        let mut o = Out::default();
        o.raw("\"rt_shift_min\":").num(self.shift);
        o.raw(",\"rt_ref\":{\"ion_mz\":").num(self.spec.mz);
        o.raw(",\"expected_rt\":").num(self.spec.rt);
        o.raw(",\"span_min\":").num(self.spec.span);
        o.raw(",\"search\":[")
            .num(self.search.0)
            .raw(",")
            .num(self.search.1);
        o.raw("],\"apex_rt\":").opt(self.apex);
        o.raw(",\"sn\":").opt(self.sn);
        o.raw(",\"peaks_in_search\":").int(self.peaks as i64);
        o.raw(",\"runner_up\":");
        match self.runner_up {
            None => o.raw("null"),
            Some((rt, ratio)) => o
                .raw("{\"apex_rt\":")
                .num(rt)
                .raw(",\"height_ratio\":")
                .num(ratio)
                .raw("}"),
        };
        o.raw(",\"status\":").str(self.status).raw("}");
        o.0
    }

    /// The `warn.rt.ref.*` key of a reference that moved nothing.
    pub fn warning(&self) -> Option<&'static str> {
        match self.status {
            "not_found" => Some("warn.rt.ref.notFound"),
            "weak" => Some("warn.rt.ref.weak"),
            "edge" => Some("warn.rt.ref.edge"),
            "ambiguous" => Some("warn.rt.ref.ambiguous"),
            _ => None,
        }
    }

    /// The stderr line of one file.
    pub fn line(&self, name: &str) -> String {
        match self.apex {
            Some(a) => format!(
                "rt reference {name}: {:+} min (m/z {} expected at {} min, apex {a} min, {})",
                self.shift, self.spec.mz, self.spec.rt, self.status
            ),
            None => format!(
                "rt reference {name}: +0 min (m/z {} expected at {} min, not found)",
                self.spec.mz, self.spec.rt
            ),
        }
    }
}

/// The shift of a trace `rt`, `y` from its reference: the tallest peak with its apex in the search window, minus the expected RT.
pub fn measure(rt: &[f64], y: &[f64], spec: Spec) -> Shift {
    let search = (
        round((spec.rt - spec.span).max(0.0), 4),
        round(spec.rt + spec.span, 4),
    );
    let mut out = Shift {
        spec,
        search,
        apex: None,
        sn: None,
        peaks: 0,
        runner_up: None,
        status: "not_found",
        shift: 0.0,
    };
    let lp = LrAutoParams {
        snr: 0.0,
        min_pts: 2,
        ..LrAutoParams::default()
    };
    let r = lr_auto_integrate(rt, y, search.0, search.1, lp);
    let mut order: Vec<usize> = (0..r.peaks.len()).collect();
    crate::sortc::slice_by(&mut order, |a, b| {
        r.peaks[*b].height.total_cmp(&r.peaks[*a].height)
    });
    out.peaks = order.len();
    let Some(&top) = order.first() else {
        return out;
    };
    let p = &r.peaks[top];
    out.apex = Some(round(rt[p.apex], 4));
    out.sn = Some(round(p.sn, 2));
    let rival = order.get(1).map(|&i| &r.peaks[i]);
    out.runner_up = rival.map(|q| (round(rt[q.apex], 4), round(q.height / p.height, 3)));
    // the scans inside the search: an apex on the first or the last of them is a peak the window clips
    let first = rt.iter().position(|&t| t >= search.0);
    let last = rt.iter().rposition(|&t| t <= search.1);
    out.status = if p.sn < MIN_SN || p.hi + 1 - p.lo < MIN_POINTS {
        "weak"
    } else if rival.is_some_and(|q| q.height >= RIVAL * p.height && q.sn >= MIN_SN) {
        "ambiguous"
    } else if Some(p.apex) == first || Some(p.apex) == last {
        "edge"
    } else {
        out.shift = round(rt[p.apex] - spec.rt, 4);
        "ok"
    };
    out
}

/// `{"rt":[..],...}` with every RT in the reference frame (rt - shift, 4 decimals as `trace` writes them) and the evidence appended. The text of
/// the route and of the CLI goes through here, so both give the same bytes.
pub fn shift_trace(text: &str, s: &Shift) -> String {
    let head = text.strip_suffix('}').unwrap_or(text);
    let body = head
        .strip_prefix("{\"rt\":[")
        .and_then(|b| b.find(']').map(|e| (&b[..e], &b[e..])));
    let Some((list, rest)) = body else {
        return format!("{head},{}}}", s.members());
    };
    let mut o = Out::default();
    if s.shift == 0.0 {
        o.raw(list);
    } else {
        let v: Vec<f64> = list
            .split(',')
            .filter_map(|t| t.parse::<f64>().ok())
            .map(|t| t - s.shift)
            .collect();
        let mut w = Out::default();
        w.rounded(&v, 4);
        o.raw(
            w.0.strip_prefix('[')
                .and_then(|x| x.strip_suffix(']'))
                .unwrap_or(""),
        );
    }
    format!("{{\"rt\":[{}{rest},{}}}", o.0, s.members())
}

impl<R: ReadAt> Routes<R> {
    /// The shift of this file from the reference ion, read at `tol` Da and `level` with the m/z offset in force.
    pub fn rt_shift(&mut self, spec: Spec, tol: f64, level: u8) -> Result<Shift> {
        let (rt, y) = self.xic_raw(spec.mz, tol, level)?;
        Ok(measure(&rt, &y, spec))
    }

    /// `/api/xic?..&rtref=MZ@RT[:SPAN]` (one ion; not with `sweep`) and `/api/rtref?mz&rt[&span&tol&level&mzoff]` (the evidence alone).
    pub(crate) fn rtref_route(&mut self, path: &str, q: &Query) -> Result<Option<String>> {
        let spec = if path == "/api/rtref" {
            let mz = q.num("mz")?.unwrap_or(0.0);
            let rt = q.num("rt")?.unwrap_or(-1.0);
            Spec::parse(&format!("{mz}@{rt}:{}", q.num("span")?.unwrap_or(SPAN)))?
        } else {
            match q.some("rtref") {
                None => return self.xic_route(q),
                Some(_) if q.some("sweep").is_some() => {
                    return Err(Error::new("err.rt.ref.spec").with("text", "sweep"))
                }
                Some(t) => Spec::parse(t)?,
            }
        };
        let (tol, level) = (q.num("tol")?.unwrap_or(0.35), q.level());
        let before = self.mz_off;
        if let Some(t) = q.some("mzoff") {
            self.mz_off = crate::mzcal::Spec::parse(t)?
                .resolve(&mut self.idx, self.pol)?
                .da;
        }
        let shift = self.rt_shift(spec, tol, level);
        self.mz_off = before;
        let shift = shift?;
        if path == "/api/rtref" {
            return Ok(Some(format!("{{{}}}", shift.members())));
        }
        let rest = Query(q.0.iter().filter(|(k, _)| k != "rtref").cloned().collect());
        let text = match self.xic_route(&rest)? {
            Some(t) => t,
            None => match rest.num("mz")? {
                Some(mz) => self.xic(mz, tol, level)?,
                None => return Ok(None),
            },
        };
        Ok(Some(shift_trace(&text, &shift)))
    }
}
