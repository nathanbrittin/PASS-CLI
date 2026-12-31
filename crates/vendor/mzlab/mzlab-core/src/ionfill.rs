//! The fill times of the trap scans of a level (EMS, EPI of a SCIEX QTRAP) and what they do to the ion scale. The instrument stores counts over the
//! time of a mass step; with a dynamic fill time it also divides each scan by its fill time, so one ion is worth `reference / fill` times more in one
//! scan than in another. The count of a scan is then its intensity x its fill time / a reference, over the ion quantum at that reference.

use crate::error::Result;
use crate::idxread::ReadAt;
use crate::ionscale::{Factor, ScanKind};
use crate::ionstat::{
    quantum, Quantum, QUANTUM_MAX_IONS, QUANTUM_MIN_N, QUANTUM_SUPPORT, QUANTUM_TOL,
};
use crate::json::Out;
use crate::rawinfo::{quantum_json, quantum_of, quantum_text, Probe};
use crate::routes::Routes;

/// Relative gap below which two fill times are one (the file states them to 4 decimals of a ms).
const SAME: f64 = 1e-2;

/// How the scans of a level were filled.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum Fills {
    /// One time for every scan, or no time in the file: one factor holds for the level.
    One,
    /// A time per scan; the longest is the reference (ms).
    PerScan(f64),
    /// Times that change, and scans without one: no count can be given.
    Partial,
}

/// How the intensities of a level turn into counts.
#[derive(Clone, Debug, PartialEq)]
pub struct Counting {
    /// The accepted cps per ion; `None`: the ions cannot be counted.
    pub q: Option<f64>,
    /// With trap scans filled for different times, what the intensity of each scan is multiplied by before `q`.
    pub(crate) weights: Option<Vec<f64>>,
    /// The `ion_quantum` member; `fill_ref_ms` is in it only with trap scans filled for different times.
    pub json: String,
}

impl Counting {
    /// The quantum with the weights of the scans, as `judge_filled` takes them.
    pub(crate) fn by(&self) -> (Option<f64>, Option<&[f64]>) {
        (self.q, self.weights.as_deref())
    }

    /// The weight of scan `i` of the level.
    pub(crate) fn weight(&self, i: usize) -> f64 {
        self.weights.as_ref().map_or(1.0, |w| w[i])
    }
}

/// How long each scan of a level was filled, over the fill time its factor holds for (`Factor::fill_ref_ms`): a point of `x` cps in a scan of weight `w`
/// holds `x` x the factor x `w` ions.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Exposure {
    /// Times of the scans (min), in order.
    pub rt: Vec<f64>,
    pub weight: Vec<f64>,
}

impl Exposure {
    /// The weight of the scan nearest to `t`; 1 without scans.
    fn at(&self, t: f64) -> f64 {
        let k = self.rt.partition_point(|&x| x < t);
        let near = match k {
            0 => 0,
            _ if k == self.rt.len() || t - self.rt[k - 1] <= self.rt[k] - t => k - 1,
            _ => k,
        };
        self.weight.get(near).copied().unwrap_or(1.0)
    }

    /// For the peak of the trace (`rt`, `y`) between `a` and `b`: the weight its area has (the mean of the scans, each as much as its intensity) and
    /// the weight of the scan of its apex.
    pub fn of_peak(&self, rt: &[f64], y: &[f64], (a, b): (f64, f64)) -> (f64, f64) {
        let (mut sum, mut all, mut top) = (0.0, 0.0, (0.0, 1.0));
        for (&t, &y) in rt
            .iter()
            .zip(y)
            .filter(|p| *p.0 >= a && *p.0 <= b && *p.1 > 0.0)
        {
            let w = self.at(t);
            sum += y * w;
            all += y;
            if y > top.0 {
                top = (y, w);
            }
        }
        (if all > 0.0 { sum / all } else { 1.0 }, top.1)
    }
}

/// The trace `y` with each scan times its weight (`weights_of`); as it is without weights.
pub(crate) fn weigh(mut y: Vec<f64>, weights: Option<&[f64]>) -> Vec<f64> {
    for (y, w) in y.iter_mut().zip(weights.unwrap_or_default()) {
        *y *= w;
    }
    y
}

impl<R: ReadAt> Routes<R> {
    /// The fill time (ms) of each scan of `level`, in the order of its traces.
    fn fill_times(&mut self, level: u8) -> Result<Vec<Option<f64>>> {
        let Some(si) = self.idx.trace_section(level, self.pol) else {
            return Ok(Vec::new());
        };
        let ids = self.idx.arrays(si)?.scan_ids.clone();
        let of = |&k: &i64| self.idx.scans.get(k as usize).and_then(|s| s.fill_ms());
        Ok(ids.iter().map(of).collect())
    }

    pub(crate) fn fills(&mut self, level: u8) -> Result<Fills> {
        let t = self.fill_times(level)?;
        let (lo, hi) =
            (t.iter().flatten()).fold((f64::INFINITY, 0.0f64), |(a, b), &x| (a.min(x), b.max(x)));
        Ok(if hi - lo <= SAME * hi || hi == 0.0 {
            Fills::One
        } else if t.iter().all(Option::is_some) {
            Fills::PerScan(hi)
        } else {
            Fills::Partial
        })
    }

    /// What the intensity of each scan of `level` is multiplied by to be that of a scan filled for `reference` ms.
    fn fill_weights(&mut self, level: u8, reference: f64) -> Result<Vec<f64>> {
        let t = self.fill_times(level)?;
        Ok(t.iter()
            .map(|x| x.map_or(f64::NAN, |x| x / reference))
            .collect())
    }

    /// The counting of the level of `probe`: the quantum of the probed intensities, or for trap scans filled for different times that of one time, looked
    /// for in at most `n` scans.
    pub fn counting(&mut self, probe: &Probe, n: usize) -> Result<Counting> {
        let level = probe.level;
        let fills = match self.scan_kind(level).trap() {
            true => self.fills(level)?,
            false => Fills::One,
        };
        let reference = match fills {
            Fills::One => {
                let q = quantum_of(Some(probe)).filter(|q| q.accepted);
                return Ok(Counting {
                    q: q.map(|q| q.q),
                    weights: None,
                    json: quantum_json(Some(probe)),
                });
            }
            Fills::PerScan(t) => Some(t),
            Fills::Partial => None,
        };
        let quantum = match reference {
            Some(t) => self.quantum_at(level, t, n)?,
            None => None,
        };
        let weights = match (reference, &quantum) {
            (Some(t), Some(_)) => Some(self.fill_weights(level, t)?),
            _ => None,
        };
        let mut o = Out::default();
        o.raw(quantum_text(quantum).trim_end_matches('}'))
            .raw(",\"fill_ref_ms\":")
            .opt(reference)
            .raw("}");
        Ok(Counting {
            q: quantum.map(|q| q.q),
            weights,
            json: o.0,
        })
    }

    /// The weights of the scans of `level` for `factor`, `None` when it holds for every scan as it is.
    pub(crate) fn weights_of(
        &mut self,
        level: u8,
        factor: Option<&Factor>,
    ) -> Result<Option<Vec<f64>>> {
        (factor.and_then(|f| f.fill_ref_ms))
            .map(|t| self.fill_weights(level, t))
            .transpose()
    }

    /// The exposure of the scans of `level` for `factor`, `None` when it holds for every scan as it is.
    pub fn exposure(&mut self, level: u8, factor: Option<&Factor>) -> Result<Option<Exposure>> {
        let Some(weight) = self.weights_of(level, factor)? else {
            return Ok(None);
        };
        let rt = match self.idx.trace_section(level, self.pol) {
            Some(si) => self.idx.arrays(si)?.rt.clone(),
            None => Vec::new(),
        };
        Ok(Some(Exposure { rt, weight }))
    }

    /// Whether the ions of trap scans of `level` cannot be counted at all: they were filled for different times and `factor` is none.
    pub fn uncounted(
        &mut self,
        level: u8,
        kind: ScanKind,
        factor: Option<&Factor>,
    ) -> Result<bool> {
        Ok(factor.is_none() && kind.trap() && self.fills(level)? != Fills::One)
    }

    /// The accepted ion quantum (cps per ion) of `level` at the fill time `reference`, from at most `n` scans equally spaced. The quantum of each scan
    /// is looked for in the scan alone, where the intensities are exact multiples of it; the times are rounded, so the one of the longest fill counts.
    pub(crate) fn quantum_at(
        &mut self,
        level: u8,
        reference: f64,
        n: usize,
    ) -> Result<Option<Quantum>> {
        let Some(si) = self.idx.trace_section(level, self.pol) else {
            return Ok(None);
        };
        let w = self.fill_weights(level, reference)?;
        let count = n.min(w.len());
        let mut lut = vec![u32::MAX; w.len()];
        let mut scans: Vec<(f64, Vec<f64>)> = Vec::with_capacity(count);
        for j in 0..count {
            let k = j * (w.len() - 1) / (count - 1).max(1);
            lut[k] = j as u32;
            scans.push((w[k], Vec::new()));
        }
        self.idx
            .each_peak_for(si, &lut, |j, _, y| scans[j].1.push(y))?;
        let each: Vec<(f64, f64)> = scans
            .iter()
            .filter_map(|(w, y)| quantum(y).map(|q| (*w, q.q * w)))
            .collect();
        let least = each.iter().fold(f64::INFINITY, |a, x| a.min(x.1));
        let q = each
            .iter()
            .filter(|x| x.1 <= least * (1.0 + SAME))
            .fold((0.0, 0.0), |a, x| if x.0 > a.0 { *x } else { a })
            .1;
        let mut ions: Vec<f64> = scans
            .iter()
            .flat_map(|(w, y)| y.iter().map(move |v| v * w / q))
            .filter(|v| v.is_finite() && *v > 0.0)
            .collect();
        let on = |v: &&f64| (**v - v.round()).abs() <= QUANTUM_TOL;
        let support = ions.iter().filter(on).count() as f64;
        crate::sortc::by(&mut ions, |a, b| a.total_cmp(b));
        let level = ions.get(ions.len() / 2).copied().unwrap_or(0.0);
        let accepted = ions.len() >= QUANTUM_MIN_N
            && support >= QUANTUM_SUPPORT * ions.len() as f64
            && level <= QUANTUM_MAX_IONS;
        Ok(accepted.then_some(Quantum {
            q,
            support: support / ions.len() as f64,
            n_positive: ions.len(),
            level,
            accepted,
        }))
    }
}

#[cfg(test)]
#[path = "ionfill_tests.rs"]
mod tests;
