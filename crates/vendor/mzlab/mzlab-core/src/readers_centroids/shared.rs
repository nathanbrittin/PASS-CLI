//! What the readers of one build share when several threads reduce the profile scans of one sample (`mzidx_par`): the parameters, estimated once
//! for all, and what the caller's reader needs of a scan it did not decode.

use std::collections::BTreeMap;
use std::sync::{Mutex, MutexGuard, PoisonError};

use super::*;

/// Of a scan reduced by a worker: its flagged centroids and the highest of its profile points (the base peak of the reader's BPC).
#[derive(Clone, Copy)]
struct Scan {
    merged: usize,
    saturated: usize,
    top: f64,
}

#[derive(Default)]
pub struct Shared {
    heavy: Mutex<BTreeMap<usize, bool>>,
    params: Mutex<BTreeMap<usize, Estimate>>,
    scans: Mutex<BTreeMap<(usize, usize), Scan>>,
}

fn held<T>(m: &Mutex<T>) -> MutexGuard<'_, T> {
    m.lock().unwrap_or_else(PoisonError::into_inner)
}

/// The value of `c`, made by `make` for the first that asks; the others wait, so one set of profile scans is in memory at a time.
fn once<T: Clone>(
    m: &Mutex<BTreeMap<usize, T>>,
    c: usize,
    make: impl FnOnce() -> Result<T>,
) -> Result<T> {
    let mut known = held(m);
    if let Some(v) = known.get(&c) {
        return Ok(v.clone());
    }
    let v = make()?;
    known.insert(c, v.clone());
    Ok(v)
}

impl Shared {
    pub(super) fn heavy(&self, c: usize, make: impl FnOnce() -> Result<bool>) -> Result<bool> {
        once(&self.heavy, c, make)
    }

    pub(super) fn params(
        &self,
        c: usize,
        make: impl FnOnce() -> Result<Estimate>,
    ) -> Result<Estimate> {
        once(&self.params, c, make)
    }
}

impl Centroidato {
    /// `worker_scan` of a sample whose scans are reduced; `None` without a `Shared`: the caller would not know the parameters or the counts.
    pub(super) fn reduced_scan(&mut self, c: usize, k: usize, limit: usize) -> Option<Spectrum> {
        let shared = self.shared.clone()?;
        let mut s = self.l.worker_scan(c, k, limit)?;
        if s.profile {
            let p = self.params(c).ok()?;
            let narrow = || {
                s.intensity
                    .iter()
                    .map(|&v| f64::from(v))
                    .fold(0.0, f64::max)
            };
            let wide = |w: &Vec<f64>| w.iter().copied().fold(0.0, f64::max);
            let top = s.wide.as_ref().map_or_else(narrow, wide);
            let (merged, saturated) = picchi(&mut s, &p, &mut self.buf);
            let scan = Scan {
                merged,
                saturated,
                top,
            };
            held(&shared.scans).insert((c, k), scan);
        }
        Some(s)
    }

    /// `decoded_elsewhere`: the counts of the worker added here, and the base peak of the profile told to the reader, as when it decodes the scan.
    pub(super) fn reduced_elsewhere(&mut self, c: usize, k: usize, s: &Spectrum) -> Result<()> {
        let of = self.shared.as_ref();
        let Some(scan) = of.and_then(|x| held(&x.scans).remove(&(c, k))) else {
            return self.l.decoded_elsewhere(c, k, s);
        };
        self.params(c)?;
        self.count(c, k, (scan.merged, scan.saturated));
        let top = Spectrum {
            wide: Some(vec![scan.top]),
            ..Spectrum::default()
        };
        self.l.decoded_elsewhere(c, k, &top)
    }
}
