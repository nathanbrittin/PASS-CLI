//! `/api/mdf` (`mzlab-cli raw mdf`, `docs/agenti/for-agents.md`): the mass-defect-filtered chromatogram. The mass defect of a peak is its m/z minus the
//! integer below it, so 250.95 has 0.95. The trace sums, in every scan of one level, the peaks whose defect lies in `md=LO-HI` and whose m/z lies in
//! `mz0..mz1`: one m/z window `N+LO .. N+HI` per integer `N`, each summed by the same code as `/api/chrom` (the window edges are those of `/api/xic`).
//! The CLI, the app and the site (the lazy `.wasm` `raw`) answer through here, so the bytes are one.

use crate::error::Result;
use crate::idxread::ReadAt;
use crate::json::Out;
use crate::rawxic::bad;
use crate::routes::{Query, Routes};

/// The widest m/z range one question may cover when `mz0` / `mz1` are not given.
const DEFAULT_RANGE: (f64, f64) = (0.0, 3000.0);

/// `LO-HI` with both numbers in `[0, 1)` and `LO <= HI`.
fn defect(v: &str) -> Result<(f64, f64)> {
    let num = |t: &str| {
        t.trim()
            .parse::<f64>()
            .ok()
            .filter(|x| (0.0..1.0).contains(x))
    };
    match v.split_once('-').map(|(a, b)| (num(a), num(b))) {
        Some((Some(lo), Some(hi))) if lo <= hi => Ok((lo, hi)),
        _ => Err(bad("md", v)),
    }
}

/// The question: `(lo, hi, level, mz0, mz1)`, or the `err.raw.xic.param` that names what the route refuses.
fn parse(q: &Query) -> Result<(f64, f64, u8, f64, f64)> {
    let v = q.some("md").ok_or_else(|| bad("md", ""))?;
    let (lo, hi) = defect(v)?;
    let level = match q.num("ms_level")? {
        None => 1,
        Some(x) if (1.0..=10.0).contains(&x) && x.fract() == 0.0 => x as u8,
        Some(x) => return Err(bad("ms_level", &x.to_string())),
    };
    let (a, b) = (
        q.num("mz0")?.unwrap_or(DEFAULT_RANGE.0),
        q.num("mz1")?.unwrap_or(DEFAULT_RANGE.1),
    );
    if !(a.is_finite() && b.is_finite() && a >= 0.0 && a <= b) {
        return Err(bad("mz0", q.some("mz0").unwrap_or("")));
    }
    Ok((lo, hi, level, a, b))
}

/// Whether the route would take this question: the CLI refuses a window before it opens any file.
pub fn check(q: &Query) -> Result<()> {
    parse(q).map(|_| ())
}

impl<R: ReadAt> Routes<R> {
    /// `md=LO-HI[&mz0=A][&mz1=B][&ms_level=N]`: `{"md":[lo,hi],"mz":[a,b],"level":N,"windows":W,"rt":[..],"y":[..]}`, the trace as `/api/chrom` rounds it
    /// (RT to 4 decimals, intensity to 1). A file with no scan of the level answers empty arrays.
    pub fn mdf_route(&mut self, q: &Query) -> Result<Option<String>> {
        let (lo, hi, level, a, b) = parse(q)?;
        let mut o = Out::default();
        o.raw("{\"md\":[")
            .num(lo)
            .raw(",")
            .num(hi)
            .raw("],\"mz\":[")
            .num(a)
            .raw(",")
            .num(b)
            .raw(&format!("],\"level\":{level}"));
        let Some(si) = self.idx.section_of(level, self.pol) else {
            o.raw(",\"windows\":0,\"rt\":[],\"y\":[]}");
            return Ok(Some(o.0));
        };
        let mut y = vec![0.0; self.idx.sections[si].n_scans];
        let mut windows = 0usize;
        let mut n = a.floor();
        while n <= b {
            let (w0, w1) = ((n + lo).max(a), (n + hi).min(b));
            if w0 <= w1 {
                let (i, j) = (
                    self.idx.search(si, w0, false)?,
                    self.idx.search(si, w1, true)?,
                );
                if j > i {
                    for (acc, add) in y.iter_mut().zip(self.idx.sum_window(si, i, j)?) {
                        *acc += add;
                    }
                }
                windows += 1;
            }
            n += 1.0;
        }
        let rt = self.idx.arrays(si)?.rt.clone();
        o.raw(&format!(",\"windows\":{windows},\"rt\":"))
            .rounded(&rt, 4)
            .raw(",\"y\":")
            .levels(&y)
            .raw("}");
        Ok(Some(o.0))
    }
}

#[cfg(test)]
#[path = "rawxic_mdf_tests.rs"]
mod tests;
