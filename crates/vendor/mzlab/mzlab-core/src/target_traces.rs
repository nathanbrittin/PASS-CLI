//! The traces of a list of targets in one run, for a targeted panel (docs/agenti/peptide-panel.md): the SRM chromatograms of the file, or, in a run
//! without any, a trace for each target built from its MS2 scans (PRM). They travel as bytes from the engine, which has the file open, to the module
//! that measures them: site, app and CLI measure the same numbers.

use crate::error::{Error, Result};
use crate::idxread::{ReadAt, Scan};
use crate::mzmlhead::{Chrom, Mzml};
use crate::source::{srm_of, Scansioni};
use crate::srm::{impacchetta, spacchetta, Trace};

/// A precursor and one of its product ions.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Target {
    pub precursor: f64,
    pub product: f64,
}

/// What a run has for the targets.
#[derive(Debug, Clone, PartialEq)]
pub enum RunTraces {
    /// Every transition of the file, in its order.
    Srm(Vec<Trace>),
    /// One place for each target: its trace, empty when no scan isolates the precursor, and whether several isolation targets hold it.
    Prm(Vec<(Trace, bool)>),
}

impl RunTraces {
    /// A byte for the kind, then the traces as `srm` packs them; a target with several isolation targets has a mark for name.
    pub fn pack(&self) -> Vec<u8> {
        let (kind, body) = match self {
            RunTraces::Srm(v) => (0, impacchetta(v)),
            RunTraces::Prm(v) => {
                let named = |(t, several): &(Trace, bool)| Trace {
                    name: if *several { "+".into() } else { String::new() },
                    ..t.clone()
                };
                (1, impacchetta(&v.iter().map(named).collect::<Vec<_>>()))
            }
        };
        let mut out = vec![kind];
        out.extend(body);
        out
    }

    pub fn unpack(b: &[u8]) -> Result<RunTraces> {
        match b.split_first() {
            Some((0, rest)) => Ok(RunTraces::Srm(spacchetta(rest)?)),
            Some((1, rest)) => {
                let v = spacchetta(rest)?.into_iter();
                Ok(RunTraces::Prm(
                    v.map(|t| {
                        let several = !t.name.is_empty();
                        (t, several)
                    })
                    .collect(),
                ))
            }
            _ => Err(Error::new("error.badIndex")),
        }
    }
}

/// Two isolation targets this near are one.
const SAME_TARGET: f64 = 0.005;
/// Half the isolation width taken when a file does not say it.
const HALF: f64 = 0.5;

/// Takes the MS2 scans of a run in time order and gives the traces of its targets.
pub struct Collector {
    /// Each target with a trace for each isolation target that holds its precursor.
    slots: Vec<(Target, Vec<(f64, Trace)>)>,
    /// Width of the extraction on each side of a product ion, ppm.
    ppm: f64,
}

impl Collector {
    pub fn new(targets: &[Target], ppm: f64) -> Collector {
        Collector {
            slots: targets.iter().map(|t| (*t, vec![])).collect(),
            ppm,
        }
    }

    /// Whether the isolation window (low and high m/z) holds the precursor of a target: only then the scan is worth reading.
    pub fn wants(&self, window: (f64, f64)) -> bool {
        (self.slots.iter()).any(|(t, _)| t.precursor >= window.0 && t.precursor <= window.1)
    }

    /// One MS2 scan: its time (min), isolation target and window, and its peaks by m/z.
    pub fn scan(&mut self, rt: f64, at: f64, window: (f64, f64), mz: &[f64], y: &[f64]) {
        for (target, found) in &mut self.slots {
            if target.precursor < window.0 || target.precursor > window.1 {
                continue;
            }
            let tol = target.product * self.ppm * 1e-6;
            let a = mz.partition_point(|m| *m < target.product - tol);
            let b = (mz.partition_point(|m| *m <= target.product + tol)).min(y.len());
            // the tallest peak: a sum would add the noise beside it
            let inside = y.get(a..b).unwrap_or(&[]).iter().copied();
            let v = inside.fold(0.0, f64::max);
            let near = |f: &(f64, Trace)| (f.0 - at).abs() <= SAME_TARGET;
            let k = found.iter().position(near).unwrap_or_else(|| {
                let t = Trace {
                    q1: at,
                    q3: target.product,
                    ..Trace::default()
                };
                found.push((at, t));
                found.len() - 1
            });
            let t = &mut found[k].1;
            t.t.push(rt);
            t.y.push(v);
        }
    }

    /// One place for each target: of several isolation targets, the one nearest to the precursor.
    pub fn finish(self) -> Vec<(Trace, bool)> {
        (self.slots.into_iter())
            .map(|(target, found)| {
                let several = found.len() > 1;
                let far = |f: &(f64, Trace)| (f.0 - target.precursor).abs();
                let best = (found.into_iter()).min_by(|a, b| far(a).total_cmp(&far(b)));
                (best.map(|b| b.1).unwrap_or_default(), several)
            })
            .collect()
    }
}

/// The isolation window of a scan, half a unit on each side when the file does not say it.
fn window(s: &Scan, at: f64) -> (f64, f64) {
    s.iso
        .filter(|w| w.1 > w.0)
        .unwrap_or((at - HALF, at + HALF))
}

/// The traces of `targets` in a run: `chroms` and `scans` are what its index lists.
pub fn read<M: ReadAt>(
    m: &mut Mzml<M>,
    chroms: &[Chrom],
    scans: &[Scan],
    targets: &[Target],
    ppm: f64,
) -> Result<RunTraces> {
    let srm = srm_of(m, chroms)?;
    if !srm.is_empty() {
        return Ok(RunTraces::Srm(srm));
    }
    let mut c = Collector::new(targets, ppm);
    for s in scans.iter().filter(|s| s.level == 2) {
        let Some(at) = s.precursor else {
            continue;
        };
        let w = window(s, at);
        if c.wants(w) {
            let (mz, y) = m.r.spettro(s)?;
            c.scan(s.rt, at, w, &mz, &y);
        }
    }
    Ok(RunTraces::Prm(c.finish()))
}

/// The request the module of the panel writes for the engine: `{"ppm":10,"targets":[[precursor,product],...]}`.
pub fn request(targets: &[Target], ppm: f64) -> String {
    let mut o = crate::json::Out::default();
    o.raw("{\"ppm\":").num(ppm).raw(",\"targets\":[");
    for (i, t) in targets.iter().enumerate() {
        o.raw(if i > 0 { ",[" } else { "[" }).num(t.precursor);
        o.raw(",").num(t.product).raw("]");
    }
    o.raw("]}");
    o.0
}

/// `read` for a request written by `request`, as bytes (`RunTraces::pack`).
pub fn answer<M: ReadAt>(
    m: &mut Mzml<M>,
    chroms: &[Chrom],
    scans: &[Scan],
    request: &str,
) -> Result<Vec<u8>> {
    let bad = || Error::new("err.request.badValue").with("name", "targets");
    let doc = crate::json::parse(request.as_bytes())?;
    let ppm = doc.get("ppm").and_then(|v| v.f64()).ok_or_else(bad)?;
    let list = doc.get("targets").ok_or_else(bad)?;
    let targets: Vec<Target> = (list.arr().iter())
        .map(|p| {
            Some(Target {
                precursor: p.at(0)?.f64()?,
                product: p.at(1)?.f64()?,
            })
        })
        .collect::<Option<_>>()
        .ok_or_else(bad)?;
    Ok(read(m, chroms, scans, &targets, ppm)?.pack())
}
