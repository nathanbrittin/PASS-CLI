//! `raw ms2` (`/api/rawms2`, `docs/agenti/raw-ms2.md`): which precursors were fragmented, what is the mean product spectrum of one, and does a product
//! trace follow it? `op=list` groups the product-ion scans of the sample by precursor m/z, `op=spectrum` (`rawms2_spec.rs`) and `op=xic` (`rawms2/xic.rs`) read only the
//! scans of one group. The CLI, the app (`rawinfo::handle`) and the site (the lazy `.wasm` `raw`) answer through here, so the bytes are one.

mod xic;

use crate::channels::Famiglia;
use crate::error::{Error, Result};
use crate::idxread::{ReadAt, Scan};
use crate::json::{round, Out};
use crate::routes::{Query, Routes};

/// The product-ion level read: MS2.
pub const LEVEL: u8 = 2;
/// The precursor tolerance at unit resolution (Da) and at high resolution (ppm), when the question names none.
pub const TOL_DA: f64 = 0.5;
pub const TOL_PPM: f64 = 10.0;
/// Rows of a spectrum kept by default; 0 keeps every bin.
pub const TOP: usize = 20;
/// How far a scan's collision energy may be from `ce=` (eV) and still be read.
pub const CE_TOL: f64 = 0.5;

/// The words of an analyzer that make the default tolerance the high-resolution one.
const HR_WORDS: [&str; 7] = [
    "orbitrap",
    "ftms",
    "fourier",
    "tof",
    "time-of-flight",
    "cyclotron",
    "astral",
];

/// Whether an analyzer is of high resolution: a code of the index (`ASTMS` and `HRMS` hold none of the words) or a name with one of `HR_WORDS`.
pub(crate) fn high_resolution(analyzer: Option<&str>) -> bool {
    analyzer.is_some_and(|a| {
        let low = a.to_ascii_lowercase();
        matches!(a, "ASTMS" | crate::scantable::FROM_DATA)
            || HR_WORDS.iter().any(|w| low.contains(w))
    })
}

pub(crate) fn bad(name: &str, v: &str) -> Error {
    Error::new("err.raw.ms2.param")
        .with("name", name.to_string())
        .with("value", v.to_string())
}

/// The precursor tolerance: absolute or relative.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Tol {
    Da(f64),
    Ppm(f64),
}

impl Tol {
    /// The tolerance in Da at `mz`.
    pub fn at(self, mz: f64) -> f64 {
        match self {
            Tol::Da(d) => d,
            Tol::Ppm(p) => mz.abs() * p * 1e-6,
        }
    }
}

/// What `op=` asks.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Op {
    List,
    Spectrum,
    Xic,
    Find,
    /// Where an m/z is in the sample: its MS1 apex and the MS2 scans fragmenting it (`rawms2_where.rs`).
    Where,
    /// Purity of the precursor and isotope fit of ion formulas on the MS1 scan before its MS2 scans (`rawms2_checks.rs`).
    Checks,
}

/// The question of `raw ms2` as the route reads it; `xic` keeps the question of `raw xic` (products as `mz`, its window and thresholds).
#[derive(Clone, Debug, PartialEq)]
pub struct Ask {
    pub op: Op,
    pub rt: Option<(f64, f64)>,
    /// `None`: chosen from the analyzer of the scans (`tolerance.source`).
    pub tol: Option<Tol>,
    pub precursor: Option<f64>,
    /// The m/z of `op=where`, or the ion of `op=xic` whose MS1 trace the products are compared with (`ion=`; else the precursor).
    pub mz: Option<f64>,
    pub ce: Option<f64>,
    pub top: usize,
    pub bin: crate::rawscan::Bin,
    pub xic: Option<crate::rawxic::Ask>,
    /// `op=xic`: the points of the traces too.
    pub points: bool,
    /// `op=find`: the fragments and losses looked for.
    pub find: Option<crate::rawms2_find::Find>,
    /// `op=checks`: the ion formulas and their charge.
    pub checks: Option<crate::rawms2_checks::Checks>,
}

/// `a,b` as two finite numbers, `a < b`.
fn pair(k: &str, v: &str) -> Result<(f64, f64)> {
    let w: Vec<f64> = v
        .split(',')
        .filter_map(|t| t.trim().parse::<f64>().ok().filter(|x| x.is_finite()))
        .collect();
    match w[..] {
        [a, b] if a < b && v.split(',').count() == 2 => Ok((a, b)),
        _ => Err(bad(k, v)),
    }
}

impl Ask {
    /// `op=list|spectrum|xic|find[&rt=A,B][&tol=DA|&ppm=P][&precursor=P][&ce=E][&top=N][&bin=nominal|0.1][&product=LIST&da=D&min_sn=..][&ion=M][&points=1]`.
    pub fn of(q: &Query) -> Result<Ask> {
        let num = |k: &str, lo: f64, hi: f64| -> Result<Option<f64>> {
            match q.some(k) {
                None => Ok(None),
                Some(v) => v
                    .trim()
                    .parse::<f64>()
                    .ok()
                    .filter(|x| x.is_finite() && *x >= lo && *x <= hi)
                    .map(Some)
                    .ok_or_else(|| bad(k, v)),
            }
        };
        let op = match q.some("op") {
            Some("list") => Op::List,
            Some("spectrum") => Op::Spectrum,
            Some("xic") => Op::Xic,
            Some("find") => Op::Find,
            Some("where") => Op::Where,
            Some("checks") => Op::Checks,
            v => return Err(bad("op", v.unwrap_or(""))),
        };
        let tol = match (num("tol", 1e-6, 5.0)?, num("ppm", 1e-3, 1e4)?) {
            (Some(_), Some(p)) => return Err(bad("ppm", &p.to_string())),
            (Some(d), None) => Some(Tol::Da(d)),
            (None, Some(p)) => Some(Tol::Ppm(p)),
            (None, None) => None,
        };
        let precursor = num("precursor", 1e-6, 1e6)?;
        let mz = num(if op == Op::Xic { "ion" } else { "mz" }, 1e-6, 1e6)?;
        if op == Op::Where && mz.is_none() {
            return Err(bad("mz", ""));
        }
        if !matches!(op, Op::List | Op::Find | Op::Where) && precursor.is_none() {
            return Err(bad("precursor", ""));
        }
        let bin = match q.some("bin") {
            None | Some("nominal") => crate::rawscan::Bin::Nominal,
            Some("0.1") => crate::rawscan::Bin::Tenth,
            Some(v) => return Err(bad("bin", v)),
        };
        let top = match num("top", 0.0, 1e6)? {
            None => TOP,
            Some(x) if x.fract() == 0.0 => x as usize,
            Some(x) => return Err(bad("top", &x.to_string())),
        };
        let xic = if op == Op::Xic {
            // the products are the masses of `raw xic`: its window, `da` and thresholds, its keys in its errors
            let mut x = Query(q.0.clone());
            let p = q.some("product").ok_or_else(|| bad("product", ""))?;
            x.0.push(("mz".into(), p.to_string()));
            x.0.retain(|(k, _)| k != "ms_level" && k != "ions" && k != "mz_offset");
            Some(crate::rawxic::Ask::of(&x)?)
        } else {
            None
        };
        let find = (op == Op::Find)
            .then(|| crate::rawms2_find::Find::of(q))
            .transpose()?;
        let checks = (op == Op::Checks)
            .then(|| crate::rawms2_checks::Checks::of(q))
            .transpose()?;
        // the tolerance written in the text form of `find` stands when neither `tol` nor `ppm` is given
        let tol = tol.or(find.as_ref().and_then(|f| f.tol));
        Ok(Ask {
            op,
            rt: q.some("rt").map(|v| pair("rt", v)).transpose()?,
            tol,
            precursor,
            mz,
            ce: num("ce", 0.0, 1e4)?,
            top,
            bin,
            xic,
            points: q.some("points") == Some("1"),
            find,
            checks,
        })
    }
}

/// The collision energy of a product-ion scan: the last stage of its filter, else the file's value.
pub(crate) fn ce_of(s: &Scan) -> Option<f64> {
    s.path
        .as_ref()
        .and_then(|p| p.last())
        .map(|l| l.2)
        .filter(|c| c.is_finite())
        .or(s.collision_energy)
        .filter(|c| c.is_finite() && *c > 0.0)
}

/// The scans of one precursor: the median of their precursor m/z, its spread, and their positions in the section (rt order).
pub(crate) struct Group {
    pub mz: f64,
    pub lo: f64,
    pub hi: f64,
    pub pos: Vec<usize>,
}

/// The tolerance in force and where it came from (`user`, `analyzer` high resolution, `unit` default) with the analyzer read.
pub(crate) struct TolUsed {
    pub tol: Tol,
    pub source: &'static str,
    pub analyzer: Option<String>,
}

impl TolUsed {
    pub(crate) fn json(&self, o: &mut Out) {
        let (v, unit) = match self.tol {
            Tol::Da(d) => (d, "Da"),
            Tol::Ppm(p) => (p, "ppm"),
        };
        o.raw("{\"value\":").num(v).raw(",\"unit\":").str(unit);
        o.raw(",\"source\":").str(self.source).raw(",\"analyzer\":");
        match &self.analyzer {
            Some(a) => o.str(a),
            None => o.raw("null"),
        };
        o.raw("}");
    }
}

/// The end of the group that starts at `ps[a]` in the sorted precursors `ps[a..b]`, a run without a gap wider than the tolerance. A dense run chains ions
/// that are far apart (each within the tolerance of the next), so a run wider than twice the tolerance is cut at its widest gap until each part is not.
fn cut(ps: &[(f64, usize)], a: usize, mut b: usize, tol: Tol) -> usize {
    while ps[b - 1].0 - ps[a].0 > 2.0 * tol.at(ps[a].0) {
        let mut at = a + 1;
        for i in a + 1..b {
            if ps[i].0 - ps[i - 1].0 > ps[at].0 - ps[at - 1].0 {
                at = i;
            }
        }
        b = at;
    }
    b
}

/// The product-ion scans of the sample grouped by precursor: sorted by m/z, a new group where the next precursor is more than the tolerance away (`cut`: or
/// where a chain of close precursors is widest).
pub(crate) struct Groups {
    pub si: Option<usize>,
    pub n_level: usize,
    pub n_no_precursor: usize,
    pub tol: TolUsed,
    pub v: Vec<Group>,
}

impl<R: ReadAt> Routes<R> {
    /// `/api/rawms2?op=...`: the members of `raw-ms2/1` for this sample, its `summary` and its rows.
    pub fn raw_ms2_route(&mut self, q: &Query) -> Result<Option<String>> {
        let o = self.raw_ms2(&Ask::of(q)?)?;
        Ok(Some(format!(
            "{{{},\"summary\":{},\"rows\":[{}]}}",
            o.members,
            o.summary,
            o.rows.join(",")
        )))
    }

    /// The answer of `ask` on this sample (its polarity `pol`).
    pub fn raw_ms2(&mut self, ask: &Ask) -> Result<crate::rawscan::ScanOut> {
        match ask.op {
            Op::List => self.ms2_list(ask),
            Op::Spectrum => self.ms2_spectrum(ask),
            Op::Xic => self.ms2_xic(ask),
            Op::Find => self.ms2_find(ask),
            Op::Where => self.ms2_where(ask),
            // `op=checks` is answered by `raw_checks_route` (`/api/rawchecks`, the lazy `raw` module): this route does not carry it
            Op::Checks => Err(bad("op", "checks")),
        }
    }

    /// The groups of the sample's MS2 scans inside `rt` (every scan with `None`).
    pub(crate) fn ms2_groups(&mut self, ask: &Ask, rt: Option<(f64, f64)>) -> Result<Groups> {
        let si = self.idx.section_of(LEVEL, self.pol);
        let mut g = Groups {
            si,
            n_level: 0,
            n_no_precursor: 0,
            tol: TolUsed {
                tol: Tol::Da(TOL_DA),
                source: "unit",
                analyzer: None,
            },
            v: Vec::new(),
        };
        let Some(si) = si else {
            g.tol = tol_used(ask, None);
            return Ok(g);
        };
        let (ar, scans) = self.idx.arrays_scans(si)?;
        g.n_level = ar.rt.len();
        let an = ar
            .scan_ids
            .iter()
            .filter_map(|&k| scans.get(k as usize)?.an.clone())
            .find(|a| !a.is_empty() && a != "?");
        g.tol = tol_used(ask, an);
        let mut ps: Vec<(f64, usize)> = Vec::new();
        for (j, &t) in ar.rt.iter().enumerate() {
            let p = scans
                .get(ar.scan_ids[j] as usize)
                .map_or(f64::NAN, |s| s.ion(f64::NAN));
            if !p.is_finite() {
                g.n_no_precursor += 1;
            } else if rt.is_none_or(|(a, b)| t >= a && t <= b) {
                ps.push((p, j));
            }
        }
        crate::sortc::slice_by(&mut ps, |x, y| x.0.total_cmp(&y.0).then(x.1.cmp(&y.1)));
        let tol = g.tol.tol;
        let mut start = 0;
        for i in 1..=ps.len() {
            if i < ps.len() && ps[i].0 - ps[i - 1].0 <= tol.at(ps[i - 1].0) {
                continue;
            }
            while start < i {
                let end = cut(&ps, start, i, tol);
                let part = &ps[start..end];
                let mut mz: Vec<f64> = part.iter().map(|x| x.0).collect();
                let mut pos: Vec<usize> = part.iter().map(|x| x.1).collect();
                crate::sortc::slice_ord(&mut pos);
                g.v.push(Group {
                    mz: crate::signal::median_opt(&mut mz).unwrap_or(f64::NAN),
                    lo: part[0].0,
                    hi: part[part.len() - 1].0,
                    pos,
                });
                start = end;
            }
        }
        Ok(g)
    }

    /// The channel (`channels/1` id) of each product-ion scan, by scan id: the scan channels of level 2 and up.
    pub(crate) fn ms2_channels(
        &mut self,
    ) -> (Vec<Option<u32>>, std::sync::Arc<crate::channels::Channels>) {
        let c = self.canali();
        let mut of = vec![None; self.idx.scans.len()];
        for (i, ch) in c.v.iter().enumerate() {
            if ch.livello >= 2 && matches!(ch.famiglia, Famiglia::Ms | Famiglia::Dd) {
                for k in c.scansioni(i) {
                    if let Some(x) = of.get_mut(k as usize) {
                        *x = Some(i as u32);
                    }
                }
            }
        }
        (of, c)
    }

    fn ms2_list(&mut self, ask: &Ask) -> Result<crate::rawscan::ScanOut> {
        let g = self.ms2_groups(ask, ask.rt)?;
        let (chan, c) = self.ms2_channels();
        let mut rows = Vec::with_capacity(g.v.len());
        if let Some(si) = g.si {
            let (ar, scans) = self.idx.arrays_scans(si)?;
            for grp in &g.v {
                rows.push(list_row(grp, ar, scans, &chan, &c));
            }
        }
        let n: usize = g.v.iter().map(|x| x.pos.len()).sum();
        let mut o = Out::default();
        o.raw("{\"n_precursors\":")
            .int(g.v.len() as i64)
            .raw(",\"n_scans\":")
            .int(n as i64)
            .raw("}");
        Ok(crate::rawscan::ScanOut {
            members: members_head(ask, &g),
            summary: o.0,
            n_bins: rows.len(),
            rows,
        })
    }
}

/// The tolerance of the question, else 10 ppm when the analyzer is a high-resolution one, else 0.5 Da.
pub(crate) fn tol_used(ask: &Ask, analyzer: Option<String>) -> TolUsed {
    let hr = high_resolution(analyzer.as_deref());
    let (tol, source) = match (ask.tol, hr) {
        (Some(t), _) => (t, "user"),
        (None, true) => (Tol::Ppm(TOL_PPM), "analyzer"),
        (None, false) => (Tol::Da(TOL_DA), "unit"),
    };
    TolUsed {
        tol,
        source,
        analyzer,
    }
}

/// The members every answer starts with: the operation, the level, its scans, those without a precursor and the tolerance.
pub(crate) fn members_head(ask: &Ask, g: &Groups) -> String {
    let mut o = Out::default();
    o.raw("\"op\":").str(match ask.op {
        Op::List => "list",
        Op::Spectrum => "spectrum",
        Op::Xic => "xic",
        Op::Find => "find",
        Op::Where => "where",
        Op::Checks => "checks",
    });
    o.raw(",\"ms_level\":")
        .int(i64::from(LEVEL))
        .raw(",\"n_level_scans\":")
        .int(g.n_level as i64);
    o.raw(",\"n_no_precursor\":")
        .int(g.n_no_precursor as i64)
        .raw(",\"tolerance\":");
    g.tol.json(&mut o);
    o.raw(",\"rt\":");
    match ask.rt {
        Some((a, b)) => o.floats(&[a, b]),
        None => o.raw("null"),
    };
    o.0
}

/// One row of `op=list`.
fn list_row(
    g: &Group,
    ar: &crate::idxread::ScanArrays,
    scans: &[Scan],
    chan: &[Option<u32>],
    c: &crate::channels::Channels,
) -> String {
    let (mut tic, mut ces, mut hits): (Vec<f64>, Vec<f64>, Vec<(u32, usize)>) = Default::default();
    let (mut t0, mut t1) = (f64::INFINITY, f64::NEG_INFINITY);
    for &j in &g.pos {
        let k = ar.scan_ids[j] as usize;
        tic.push(ar.sumint[j]);
        (t0, t1) = (t0.min(ar.rt[j]), t1.max(ar.rt[j]));
        if let Some(e) = scans.get(k).and_then(ce_of) {
            ces.push(e);
        }
        if let Some(ch) = chan.get(k).copied().flatten() {
            match hits.iter_mut().find(|h| h.0 == ch) {
                Some(h) => h.1 += 1,
                None => hits.push((ch, 1)),
            }
        }
    }
    // the channel holding most of the scans; equal counts: the first in the channel order
    let best = hits
        .iter()
        .max_by(|a, b| a.1.cmp(&b.1).then(b.0.cmp(&a.0)))
        .map(|h| &c.v[h.0 as usize]);
    let (ce_lo, ce_hi) = ces
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |a, &e| {
            (a.0.min(e), a.1.max(e))
        });
    let mut o = Out::default();
    o.raw("{\"precursor_mz\":")
        .num(round(g.mz, 4))
        .raw(",\"precursor_min\":")
        .num(round(g.lo, 4))
        .raw(",\"precursor_max\":")
        .num(round(g.hi, 4));
    o.raw(",\"channel\":");
    match best {
        Some(b) => o.str(&b.id),
        None => o.raw("null"),
    };
    o.raw(",\"n_channels\":").int(hits.len() as i64);
    o.raw(",\"code\":")
        .str(best.and_then(|b| b.sigla).unwrap_or("MS2"));
    o.raw(",\"dd\":")
        .raw(if best.is_some_and(|b| b.famiglia == Famiglia::Dd) {
            "true"
        } else {
            "false"
        });
    let any = !ces.is_empty();
    o.raw(",\"ce\":")
        .opt((any && ce_lo == ce_hi).then_some(round(ce_lo, 2)));
    o.raw(",\"ce_min\":")
        .opt(any.then_some(round(ce_lo, 2)))
        .raw(",\"ce_max\":")
        .opt(any.then_some(round(ce_hi, 2)));
    o.raw(",\"n_scans\":")
        .int(g.pos.len() as i64)
        .raw(",\"rt_min\":")
        .num(round(t0, 4))
        .raw(",\"rt_max\":")
        .num(round(t1, 4));
    o.raw(",\"tic_median\":")
        .opt(crate::signal::median_opt(&mut tic).map(crate::smallint::rounded_one))
        .raw("}");
    o.0
}

#[cfg(test)]
#[path = "rawms2_tests.rs"]
mod tests;
