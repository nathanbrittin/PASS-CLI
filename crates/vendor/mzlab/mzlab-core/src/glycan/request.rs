//! The request of `glycan/1`: one flat JSON object. Errors are keys, never a text.

use super::residues::{Chem, Deriv, End, DERIVS, ENDS, N, RESIDUES};
use super::search::Limits;
use crate::error::{Error, Result};
use crate::formula_any::grammar::{parse_adduct, Adduct};
use crate::json::{parse, Value};

pub const MAX_PEAKS: usize = 5000;
/// Most of one residue class.
const MOST: u8 = 40;

#[derive(Clone, Debug)]
pub struct Request {
    pub mz: f64,
    pub adducts: Vec<String>,
    pub deriv: Deriv,
    pub end: End,
    pub residues: Limits,
    /// Tolerance of the precursor and of the MS2 peaks, true = ppm.
    pub tol: (f64, bool),
    pub ms2_tol: (f64, bool),
    /// A peak under this % of the base peak is noise.
    pub minrel: f64,
    pub max: usize,
    pub peaks: Vec<(f64, f64)>,
    /// The JSON text of the caller's `tag`, returned as it came.
    pub tag: String,
}

impl Default for Request {
    fn default() -> Self {
        let mut residues = [(0, 0); N];
        for (l, hi) in residues.iter_mut().zip([12, 10, 5, 5, 5]) {
            *l = (0, hi);
        }
        Request {
            mz: 0.0,
            adducts: vec!["[M+H]+".into()],
            deriv: Deriv::Native,
            end: ENDS[0],
            residues,
            tol: (5.0, true),
            ms2_tol: (10.0, true),
            minrel: 1.0,
            max: 20,
            peaks: Vec::new(),
            tag: "null".into(),
        }
    }
}

#[inline(never)]
pub fn bad() -> Error {
    Error::new("err.glycan.query")
}

/// An error that quotes what was written.
#[cold]
#[inline(never)]
fn quoted(key: &'static str, text: &str) -> Error {
    Error::new(key).with("text", text)
}

/// One range, `Hex:3-9` or `NeuAc:1`: the residue and its limits.
fn read_range(p: &str) -> Option<(usize, u8, u8)> {
    let (n, r) = p.split_once(':')?;
    let i = RESIDUES
        .iter()
        .position(|x| x.name.eq_ignore_ascii_case(n.trim()))?;
    let (lo, hi) = r.split_once('-').unwrap_or((r, r));
    let (lo, hi) = (lo.trim().parse::<u8>().ok()?, hi.trim().parse::<u8>().ok()?);
    (lo <= hi && hi <= MOST).then_some((i, lo, hi))
}

/// `Hex:3-9,HexNAc:2-6,NeuAc:1`: only the residues named are looked for.
pub fn read_residues(t: &str) -> Result<Limits> {
    let mut out = [(0, 0); N];
    for p in t.split(',') {
        let p = p.trim();
        if p.is_empty() {
            continue;
        }
        let Some((i, lo, hi)) = read_range(p) else {
            return Err(quoted("err.glycan.residues", p));
        };
        out[i] = (lo, hi);
    }
    Ok(out)
}

/// The adducts as ions, all of one polarity and of one molecule.
pub fn read_adducts(list: &[String]) -> Result<Vec<Adduct>> {
    let mut out: Vec<Adduct> = Vec::new();
    for t in list {
        let err = || quoted("err.glycan.adduct", t);
        let a = parse_adduct(t.trim()).ok_or_else(err)?;
        if a.k != 1 || out.first().is_some_and(|f| f.z.signum() != a.z.signum()) {
            return Err(err());
        }
        if !out.iter().any(|x| x.label == a.label) {
            out.push(a);
        }
    }
    if out.is_empty() || out.len() > 12 {
        return Err(bad());
    }
    Ok(out)
}

#[inline(never)]
fn num(v: &Value, k: &str) -> Result<Option<f64>> {
    match v.get(k) {
        None => Ok(None),
        Some(x) if x.is_null() => Ok(None),
        Some(x) => x.f64().filter(|n| n.is_finite()).map(Some).ok_or_else(bad),
    }
}

#[inline(never)]
fn text<'a>(v: &'a Value, k: &str) -> Result<Option<&'a str>> {
    match v.get(k) {
        None => Ok(None),
        Some(x) if x.is_null() => Ok(None),
        Some(x) => x.str().map(Some).ok_or_else(bad),
    }
}

pub fn deriv(t: &str) -> Result<Deriv> {
    DERIVS
        .iter()
        .find(|d| d.0 == t)
        .map(|d| d.1)
        .ok_or_else(bad)
}

pub fn reducing_end(t: &str) -> Result<End> {
    ENDS.iter()
        .find(|e| e.name.eq_ignore_ascii_case(t))
        .copied()
        .ok_or_else(bad)
}

fn unit(v: &Value, k: &str) -> Result<bool> {
    match text(v, k)? {
        None | Some("ppm") => Ok(true),
        Some("mda") => Ok(false),
        _ => Err(bad()),
    }
}

impl Request {
    pub fn from_json(src: &str) -> Result<Request> {
        let v = parse(src.as_bytes()).map_err(|_| bad())?;
        let mut r = Request::default();
        r.fill(&v)?;
        Ok(r)
    }

    /// Apart from `from_json`: every `?` there would carry the code that drops a whole request.
    #[inline(never)]
    fn fill(&mut self, v: &Value) -> Result<()> {
        let r = self;
        r.mz = num(v, "mz")?.ok_or_else(bad)?;
        if let Some(Value::Arr(a)) = v.get("adducts") {
            r.adducts = a
                .iter()
                .map(|x| x.str().map(String::from).ok_or_else(bad))
                .collect::<Result<_>>()?;
        }
        if let Some(t) = text(v, "deriv")? {
            r.deriv = deriv(t)?;
        }
        if let Some(t) = text(v, "end")? {
            r.end = reducing_end(t)?;
        }
        if let Some(t) = text(v, "residues")?.filter(|t| !t.trim().is_empty()) {
            r.residues = read_residues(t)?;
        }
        if let Some(t) = num(v, "tol")? {
            r.tol = (t, unit(v, "unit")?);
        }
        if let Some(t) = num(v, "ms2_tol")? {
            r.ms2_tol = (t, unit(v, "ms2_unit")?);
        }
        r.minrel = num(v, "minrel")?.unwrap_or(r.minrel);
        if let Some(n) = num(v, "max")? {
            r.max = if n.fract() == 0.0 && (1.0..=200.0).contains(&n) {
                n as usize
            } else {
                return Err(bad());
            };
        }
        for p in v.get("peaks").map_or(&[][..], Value::arr) {
            match (p.at(0).and_then(Value::f64), p.at(1).and_then(Value::f64)) {
                (Some(a), Some(b)) => r.peaks.push((a, b)),
                _ => return Err(bad()),
            }
        }
        if let Some(t) = v.get("tag") {
            let mut o = crate::json::Out::default();
            crate::json::write_value(&mut o, t);
            r.tag = o.0;
        }
        Ok(())
    }

    /// The chemistry, or why it is not one: numbers out of range, a label on a derivatized glycan, a residue with no single product.
    pub fn chem(&self) -> Result<Chem> {
        let tol =
            |t: (f64, bool)| t.0.is_finite() && t.0 > 0.0 && t.0 <= if t.1 { 1e3 } else { 2e3 };
        let fine = self.mz.is_finite()
            && self.mz > 0.0
            && self.mz < 1e5
            && tol(self.tol)
            && tol(self.ms2_tol)
            && (0.0..=100.0).contains(&self.minrel)
            && (1..=200).contains(&self.max)
            && self.peaks.len() <= MAX_PEAKS
            && self
                .peaks
                .iter()
                .all(|p| p.0.is_finite() && p.1.is_finite() && p.0 > 0.0);
        if !fine {
            return Err(bad());
        }
        let what = |t: &str| quoted("err.glycan.deriv", t);
        let c = Chem::new(self.deriv, self.end).ok_or_else(|| what(self.end.name))?;
        match (0..N).find(|&i| self.residues[i].1 > 0 && c.residue(i).is_none()) {
            Some(i) => Err(what(RESIDUES[i].name)),
            None => Ok(c),
        }
    }
}

/// The limits as text, the residues with a maximum of 0 left out.
pub fn limits_text(l: &Limits) -> String {
    let mut out = String::new();
    for ((lo, hi), r) in l.iter().zip(&RESIDUES) {
        if *hi > 0 {
            out.push_str(if out.is_empty() { "" } else { "," });
            for t in [
                r.name,
                ":",
                &i64::from(*lo).to_string(),
                "-",
                &i64::from(*hi).to_string(),
            ] {
                out.push_str(t);
            }
        }
    }
    out
}
