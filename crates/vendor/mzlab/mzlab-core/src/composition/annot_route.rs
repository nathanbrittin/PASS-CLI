//! The request and the JSON answer of `ms2-annot/1` (`composition::annot`): one flat request object in, one document out, the same bytes for the page (`.wasm`),
//! the app and `mzlab-cli ms2 annotate` because all three call `run`. Errors are the engine's `Error` (a key and parameters), never a text.

use crate::composition::annot::{
    annotate, is_known_loss, mass_of_formula, minus, nearest_known, parse_limits, read_ion, Cand,
    Ion, Opts, Parity, Peak, Status,
};
use crate::elements::{fmt, Formula};
use crate::error::{Error, Result};
use crate::json::{parse, round, Out, Value};

pub const MAX_PEAKS: usize = 5000;

/// How the reference of the losses is chosen.
#[derive(Clone, Debug, PartialEq)]
pub enum Reference {
    Precursor,
    Index(usize),
    Mz(f64),
}

#[derive(Clone, Debug)]
pub struct Request {
    pub formula: String,
    pub adduct: String,
    pub peaks: Vec<(f64, f64)>,
    /// `tol` and unit; None = the `res` preset.
    pub tol: Option<(f64, bool)>,
    pub lr: bool,
    pub max: usize,
    pub elements: String,
    pub dbe: (f64, f64),
    pub parity: Parity,
    pub sn: f64,
    pub minrel: f64,
    pub reference: Reference,
    pub ref_formula: String,
    /// The JSON text of the caller's `tag`, returned as it came.
    pub tag: String,
}

impl Default for Request {
    fn default() -> Self {
        Request {
            formula: String::new(),
            adduct: String::new(),
            peaks: Vec::new(),
            tol: None,
            lr: false,
            max: 5,
            elements: String::new(),
            dbe: (-0.5, 100.0),
            parity: Parity::All,
            sn: 0.0,
            minrel: 0.0,
            reference: Reference::Precursor,
            ref_formula: String::new(),
            tag: "null".into(),
        }
    }
}

fn bad() -> Error {
    Error::new("err.ms2annot.query")
}

fn num(v: Option<&Value>) -> Result<Option<f64>> {
    match v {
        None => Ok(None),
        Some(x) if x.is_null() => Ok(None),
        Some(x) => x.f64().filter(|n| n.is_finite()).map(Some).ok_or_else(bad),
    }
}

fn text(v: Option<&Value>) -> Result<Option<String>> {
    match v {
        None => Ok(None),
        Some(x) if x.is_null() => Ok(None),
        Some(x) => x.str().map(|s| Some(s.to_string())).ok_or_else(bad),
    }
}

/// A whole, non-negative number as a count.
pub fn whole(n: f64) -> Option<usize> {
    (n >= 0.0 && n.fract() == 0.0 && n <= 1e9).then_some(n as usize)
}

impl Request {
    /// Reads the request object (`mzlab/web/rust-ms2annot.js` sends it as JSON).
    pub fn from_json(src: &str) -> Result<Request> {
        let v = parse(src.as_bytes()).map_err(|_| bad())?;
        let mut r = Request {
            formula: text(v.get("formula"))?.ok_or_else(bad)?,
            ..Request::default()
        };
        if let Some(a) = text(v.get("adduct"))? {
            r.adduct = a;
        }
        let Some(Value::Arr(list)) = v.get("peaks") else {
            return Err(bad());
        };
        for p in list {
            let (mz, y) = (p.at(0).and_then(Value::f64), p.at(1).and_then(Value::f64));
            match (mz, y) {
                (Some(a), Some(b)) if a.is_finite() && b.is_finite() && a > 0.0 => {
                    r.peaks.push((a, b))
                }
                _ => return Err(bad()),
            }
        }
        if let Some(t) = num(v.get("tol"))? {
            r.tol = Some((t, text(v.get("unit"))?.as_deref() != Some("mda")));
        }
        r.lr = text(v.get("res"))?.as_deref() == Some("lr");
        if let Some(n) = num(v.get("max"))? {
            r.max = whole(n).ok_or_else(bad)?;
        }
        r.elements = text(v.get("elements"))?.unwrap_or_default();
        if let Some(d) = v.get("dbe").filter(|d| !d.is_null()) {
            r.dbe = (
                d.at(0).and_then(Value::f64).ok_or_else(bad)?,
                d.at(1).and_then(Value::f64).ok_or_else(bad)?,
            );
        }
        r.parity = match text(v.get("ee"))?.as_deref() {
            None | Some("all") => Parity::All,
            Some("even") => Parity::Even,
            Some("odd") => Parity::Odd,
            _ => return Err(bad()),
        };
        r.sn = num(v.get("sn"))?.unwrap_or(0.0);
        r.minrel = num(v.get("minrel"))?.unwrap_or(0.0);
        r.reference = match v.get("ref") {
            None => Reference::Precursor,
            Some(x) if x.is_null() || x.str() == Some("precursor") => Reference::Precursor,
            Some(x) => match (num(x.get("index"))?, num(x.get("mz"))?) {
                (Some(i), _) => Reference::Index(whole(i).ok_or_else(bad)?),
                (None, Some(m)) => Reference::Mz(m),
                _ => return Err(bad()),
            },
        };
        r.ref_formula = text(v.get("ref_formula"))?.unwrap_or_default();
        if let Some(t) = v.get("tag") {
            let mut o = Out::default();
            crate::json::write_value(&mut o, t);
            r.tag = o.0;
        }
        Ok(r)
    }
}

/// FNV-1a of the canonical request, 16 hex digits: equal requests share it.
fn key(r: &Request, o: &Opts) -> String {
    let mut s = format!(
        "{}|{}|{}|{}|{:?}|{:?}|{}|{}|{}|{:?}|{}",
        r.formula,
        r.adduct,
        o.tol,
        o.ppm,
        o.dbe,
        o.parity,
        o.sn,
        o.minrel,
        o.max,
        r.reference,
        r.ref_formula
    );
    s.push_str(&r.elements);
    for (a, b) in &r.peaks {
        s.push_str(&format!("|{a},{b}"));
    }
    let h = s.bytes().fold(0xcbf29ce484222325u64, |h, b| {
        (h ^ u64::from(b)).wrapping_mul(0x100000001b3)
    });
    format!("{h:016x}")
}

fn status(s: Status) -> &'static str {
    match s {
        Status::Ok => "ok",
        Status::Noise => "noise",
        Status::Unassigned => "unassigned",
    }
}

/// The reference peak and its formula: the index of a peak (nearest within 0.5 Da for an m/z), the m/z, the ion formula.
fn reference(
    r: &Request,
    peaks: &[Peak],
    ion_mz: f64,
    ion: &Formula,
) -> Result<(Option<usize>, f64, Option<Formula>)> {
    let pick = |i: usize| -> Result<(Option<usize>, f64, Option<Formula>)> {
        let p = peaks.get(i).ok_or_else(|| Error::new("err.ms2annot.ref"))?;
        let f = if r.ref_formula.is_empty() {
            p.cands.first().map(|c| c.counts.clone())
        } else {
            let t = read_ion(&r.ref_formula, "[M]+").map(|x| x.counts);
            Some(
                t.or_else(|_| crate::elements::parse_formula(&r.ref_formula))
                    .map_err(|_| bad())?,
            )
        };
        Ok((Some(i), p.mz, f))
    };
    match r.reference {
        Reference::Precursor => Ok((None, ion_mz, Some(ion.clone()))),
        Reference::Index(i) => pick(i),
        Reference::Mz(m) => {
            let near = peaks
                .iter()
                .enumerate()
                .filter(|(_, p)| (p.mz - m).abs() <= 0.5)
                .min_by(|a, b| (a.1.mz - m).abs().total_cmp(&(b.1.mz - m).abs()));
            pick(near.ok_or_else(|| Error::new("err.ms2annot.ref"))?.0)
        }
    }
}

fn tf(b: bool) -> &'static str {
    if b {
        "true"
    } else {
        "false"
    }
}

/// What the writers of the answer share: the reference of the losses and the tolerance.
struct Ctx {
    ref_i: Option<usize>,
    ref_mz: f64,
    ref_f: Option<Formula>,
    zz: f64,
    tol: f64,
    ppm: bool,
}

fn write_precursor(j: &mut Out, ion: &Ion) {
    let ee = crate::composition::annot::even_electron(&ion.counts, ion.z).unwrap_or(true);
    let dbe = crate::composition::annot::twice_dbe(&ion.counts).map(|t| t as f64 / 2.0);
    j.raw(",\"precursor\":{\"ion\":").str(&ion.text());
    j.raw(",\"neutral\":").str(&ion.neutral);
    j.raw(",\"adduct\":").str(&ion.adduct);
    j.raw(",\"charge\":").int(i64::from(ion.z));
    j.raw(",\"mz\":").num(round(ion.mz(), 6));
    j.raw(",\"dbe\":").opt(dbe);
    j.raw(",\"ee\":").raw(tf(ee)).raw("}");
}

fn write_ref(j: &mut Out, c: &Ctx) {
    j.raw(",\"ref\":{\"kind\":").str(if c.ref_i.is_some() {
        "peak"
    } else {
        "precursor"
    });
    j.raw(",\"index\":").opt(c.ref_i.map(|i| i as f64));
    j.raw(",\"mz\":")
        .num(round(c.ref_mz, 6))
        .raw(",\"formula\":");
    match &c.ref_f {
        Some(f) => j.str(&fmt(f)),
        None => j.raw("null"),
    };
    j.raw("}");
}

fn write_settings(j: &mut Out, r: &Request, o: &Opts) {
    j.raw(",\"settings\":{\"tol\":").num(o.tol);
    j.raw(",\"unit\":").str(if o.ppm { "ppm" } else { "mda" });
    j.raw(",\"dbe\":").floats(&[o.dbe.0, o.dbe.1]);
    j.raw(",\"ee\":").str(match o.parity {
        Parity::All => "all",
        Parity::Even => "even",
        Parity::Odd => "odd",
    });
    j.raw(",\"sn\":")
        .num(o.sn)
        .raw(",\"minrel\":")
        .num(o.minrel);
    j.raw(",\"max\":").int(o.max as i64);
    j.raw(",\"elements\":").str(&r.elements).raw("}");
}

fn write_counts(j: &mut Out, peaks: &[Peak]) {
    let n = |s: Status| peaks.iter().filter(|p| p.status == s).count() as i64;
    j.raw(",\"counts\":{\"peaks\":").int(peaks.len() as i64);
    j.raw(",\"noise\":").int(n(Status::Noise));
    j.raw(",\"assigned\":").int(n(Status::Ok));
    j.raw(",\"unassigned\":")
        .int(n(Status::Unassigned))
        .raw("}");
}

/// One candidate with its loss against the reference (`delta` is None for a peak at or above it: no loss).
fn write_cand(j: &mut Out, c: &Cand, delta: Option<f64>, ctx: &Ctx) {
    j.raw("{\"formula\":").str(&fmt(&c.counts));
    j.raw(",\"mz\":").num(round(c.mz, 6));
    j.raw(",\"err_ppm\":").num(round(c.err_ppm, 3));
    j.raw(",\"err_mda\":").num(round(c.err_mda, 4));
    j.raw(",\"dbe\":")
        .opt(c.dbe)
        .raw(",\"ee\":")
        .raw(tf(c.ee))
        .raw(",\"loss\":");
    let loss = ctx
        .ref_f
        .as_ref()
        .filter(|_| delta.is_some())
        .and_then(|rf| minus(rf, &c.counts));
    match loss.filter(|l| !l.is_empty()) {
        Some(l) => {
            let m = mass_of_formula(&l);
            let radical = crate::composition::annot::twice_dbe(&l).is_some_and(|t| t % 2 != 0);
            j.raw("{\"formula\":")
                .str(&fmt(&l))
                .raw(",\"mass\":")
                .num(round(m, 5));
            j.raw(",\"err_mda\":")
                .num(round((delta.unwrap_or(0.0) - m) * 1e3, 4));
            j.raw(",\"known\":").raw(tf(is_known_loss(&l)));
            j.raw(",\"radical\":").raw(tf(radical)).raw("}");
        }
        None => {
            j.raw("null");
        }
    }
    j.raw("}");
}

fn write_peak(j: &mut Out, i: usize, p: &Peak, ctx: &Ctx) {
    j.raw("{\"i\":")
        .int(i as i64)
        .raw(",\"mz\":")
        .num(p.mz)
        .raw(",\"y\":")
        .num(p.y);
    j.raw(",\"status\":")
        .str(status(p.status))
        .raw(",\"truncated\":")
        .raw(tf(p.truncated));
    let below = ctx.ref_i != Some(i) && ctx.ref_mz > p.mz;
    let delta = below.then_some((ctx.ref_mz - p.mz) * ctx.zz);
    j.raw(",\"delta\":")
        .opt(delta.map(|d| round(d, 5)))
        .raw(",\"hint\":");
    let hint = delta
        .filter(|_| p.status != Status::Noise && p.cands.is_empty())
        .and_then(|d| nearest_known(d, tol_da(ctx.tol, ctx.ppm, p.mz) * ctx.zz));
    match hint {
        Some(h) => j.str(&h),
        None => j.raw("null"),
    };
    j.raw(",\"cands\":[");
    for (k, c) in p.cands.iter().enumerate() {
        j.raw(if k > 0 { "," } else { "" });
        write_cand(j, c, delta, ctx);
    }
    j.raw("]}");
}

/// The `ms2-annot/1` document of a request.
/// The shared guard of both entry points: finite numbers, sane bounds.
fn valid(r: &Request) -> bool {
    let finite = |x: f64| x.is_finite();
    let mz_ok = match r.reference {
        Reference::Mz(m) => finite(m),
        _ => true,
    };
    mz_ok
        && r.peaks.len() <= MAX_PEAKS
        && r.peaks
            .iter()
            .all(|&(a, b)| finite(a) && finite(b) && a > 0.0)
        && (1..=20).contains(&r.max)
        && finite(r.sn)
        && finite(r.minrel)
        && r.sn >= 0.0
        && r.minrel >= 0.0
        && finite(r.dbe.0)
        && finite(r.dbe.1)
        && r.dbe.0 <= r.dbe.1
        && r.tol.is_none_or(|(t, _)| finite(t))
}

pub fn run(r: &Request) -> Result<String> {
    if !valid(r) {
        return Err(bad());
    }
    let ion = read_ion(&r.formula, &r.adduct)?;
    let (tol, ppm) = r
        .tol
        .unwrap_or(if r.lr { (300.0, false) } else { (5.0, true) });
    if tol <= 0.0 {
        return Err(bad());
    }
    let limits = parse_limits(&r.elements)?;
    let o = Opts {
        tol,
        ppm,
        dbe: r.dbe,
        parity: r.parity,
        limits,
        sn: r.sn,
        minrel: r.minrel,
        max: r.max.max(1),
    };
    let peaks = annotate(&ion, &r.peaks, &o);
    let (ref_i, ref_mz, ref_f) = reference(r, &peaks, ion.mz(), &ion.counts)?;
    let ctx = Ctx {
        ref_i,
        ref_mz,
        ref_f,
        zz: f64::from(ion.z.abs()),
        tol,
        ppm,
    };
    let mut j = Out::default();
    j.raw("{\"schema\":\"ms2-annot/1\",\"tag\":")
        .raw(&r.tag)
        .raw(",\"key\":")
        .str(&key(r, &o));
    write_precursor(&mut j, &ion);
    write_ref(&mut j, &ctx);
    write_settings(&mut j, r, &o);
    write_counts(&mut j, &peaks);
    j.raw(",\"peaks\":[");
    for (i, p) in peaks.iter().enumerate() {
        j.raw(if i > 0 { "," } else { "" });
        write_peak(&mut j, i, p, &ctx);
    }
    j.raw("]}");
    Ok(j.0)
}

/// The tolerance in Da at `mz`.
fn tol_da(tol: f64, ppm: bool, mz: f64) -> f64 {
    if ppm {
        mz * tol * 1e-6
    } else {
        tol * 1e-3
    }
}

/// `run` on the JSON text of a request (the entry the `.wasm`, the app and the CLI share).
pub fn route(src: &str) -> Result<String> {
    run(&Request::from_json(src)?)
}
