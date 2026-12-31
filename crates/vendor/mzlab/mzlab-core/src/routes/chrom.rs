//! The TIC and base peak chromatogram routes of one file (`/api/chrom`), with the optional m/z of the base peak of every point (`withmz=1`).

use super::*;

/// `(rt, y, mz)` of a trace; `mz` is empty when it was not asked for.
pub(crate) type Pairs = (Vec<f64>, Vec<f64>, Vec<f64>);

/// The trace JSON with `"mz"` after `"y"`: `null` where the point has no base peak m/z.
pub(crate) fn trace_mz(rt: &[f64], y: &[f64], mz: &[f64]) -> String {
    let mut o = Out(String::with_capacity(rt.len() * 32 + 32));
    o.raw("{\"rt\":")
        .rounded(rt, 4)
        .raw(",\"y\":")
        .levels(y)
        .raw(",\"mz\":[");
    for (i, &m) in mz.iter().enumerate() {
        o.raw(if i > 0 { "," } else { "" });
        o.opt((m > 0.0 && m.is_finite()).then(|| crate::json::round(m, 5)));
    }
    o.raw("]}");
    o.0
}

impl<R: ReadAt> Routes<R> {
    pub(super) fn chrom(&mut self, q: &Query) -> Result<Option<String>> {
        if q.some("ref").is_some() {
            return Ok(None);
        }
        let kind = q.get("kind").unwrap_or("tic");
        if kind != "tic" && kind != "bpc" {
            return Ok(None);
        }
        let want_mz = q.some("withmz").is_some() && kind == "bpc";
        let level = q.level();
        let plain = q.num("mz0")?.is_none()
            && q.num("mz1")?.is_none()
            && q.some("filt").is_none()
            && !(q.num("prec")?.is_some() && level > 1);
        if plain && self.turns(level)?.is_none() {
            let Some(si) = self.idx.trace_cycles(level, self.pol) else {
                return Ok(Some(if want_mz {
                    "{\"rt\":[],\"y\":[],\"mz\":[]}".into()
                } else {
                    "{\"rt\":[],\"y\":[]}".into()
                }));
            };
            let ar = self.idx.arrays(si)?;
            let y = if kind == "tic" {
                &ar.sumint
            } else {
                &ar.bp_inten
            };
            return Ok(Some(if want_mz {
                trace_mz(&ar.rt, y, &ar.bp_mz)
            } else {
                trace(&ar.rt, y)
            }));
        }
        // `withmz=1` on a base peak trace adds `"mz"`: the m/z of the base peak of each point, from the same scan and window as its intensity (`null` where the scan has none)
        if want_mz {
            return Ok(self
                .chrom_pairs(q, true)?
                .map(|(rt, y, mz)| trace_mz(&rt, &y, &mz)));
        }
        Ok(self.chrom_raw(q)?.map(|(rt, y)| trace(&rt, &y)))
    }

    /// The TIC or base peak chromatogram of one file (the window, the scan type and the precursor `prec` within `ptol` of the query applied), not rounded;
    /// `None` = another kind of trace (Python's).
    pub fn chrom_raw(&mut self, q: &Query) -> Result<Option<(Vec<f64>, Vec<f64>)>> {
        Ok(self.chrom_pairs(q, false)?.map(|(rt, y, _)| (rt, y)))
    }

    /// `chrom_raw` with, for a base peak trace when `want_mz`, the m/z of the base peak of every point (NaN where the scan has no peak in the window; empty otherwise).
    pub(crate) fn chrom_pairs(&mut self, q: &Query, want_mz: bool) -> Result<Option<Pairs>> {
        let kind = q.get("kind").unwrap_or("tic");
        if kind != "tic" && kind != "bpc" {
            return Ok(None);
        }
        let level = q.level();
        let (mz0, mz1, prec) = (q.num("mz0")?, q.num("mz1")?, q.num("prec")?);
        let filt = q.some("filt");
        let si = match filt {
            Some(_) => self.idx.section_of(level, self.pol),
            None => self.idx.trace_cycles(level, self.pol),
        };
        let Some(si) = si else {
            return Ok(Some((Vec::new(), Vec::new(), Vec::new())));
        };
        let mut mz = Vec::new();
        let y = if mz0.is_some() || mz1.is_some() {
            let a = match mz0 {
                None => 0,
                Some(v) => self.idx.search(si, v, false)?,
            };
            let b = match mz1 {
                None => self.idx.sections[si].n_peaks,
                Some(v) => self.idx.search(si, v, true)?,
            };
            let b = b.max(a);
            if kind == "tic" {
                self.idx.sum_window(si, a, b)?
            } else if want_mz {
                let (y, m) = self.idx.max_window_mz(si, a, b)?;
                mz = m;
                y
            } else {
                self.idx.max_window(si, a, b)?
            }
        } else {
            let ar = self.idx.arrays(si)?;
            if kind == "tic" {
                ar.sumint.clone()
            } else {
                if want_mz {
                    // a scan without a peak stores no m/z (0); a peak of zero intensity keeps its own
                    mz = ar
                        .bp_mz
                        .iter()
                        .map(|&m| if m > 0.0 { m } else { f64::NAN })
                        .collect();
                }
                ar.bp_inten.clone()
            }
        };
        if let (None, Some(t)) = (filt, self.turns(level)?) {
            let rt = &self.idx.arrays(si)?.rt;
            return Ok(Some(crate::scanturn::one_type_mz(&t, rt, &y, &mz)));
        }
        if filt.is_none() && !(prec.is_some() && level > 1) {
            return Ok(Some((self.idx.arrays(si)?.rt.clone(), y, mz)));
        }
        let (rt, ids) = {
            let ar = self.idx.arrays(si)?;
            (ar.rt.clone(), ar.scan_ids.clone())
        };
        let mut keep = vec![true; rt.len()];
        if let Some(f) = self.filtro(filt)? {
            for (j, &id) in ids.iter().enumerate() {
                keep[j] = f.passes(id as usize, &self.idx.scans[id as usize]);
            }
        }
        if let (Some(p), true) = (prec, level > 1) {
            // `ptol`: the precursor window of a high-resolution file (the page sends the file's tolerance); 0.6 Da otherwise
            let tol = q.num("ptol")?.filter(|t| *t > 0.0).unwrap_or(0.6);
            for (j, &id) in ids.iter().enumerate() {
                if keep[j] && (self.idx.scans[id as usize].prec(-1.0) - p).abs() > tol {
                    keep[j] = false;
                }
            }
        }
        Ok(Some((
            kept(&rt, &keep),
            kept(&y, &keep),
            if mz.is_empty() { mz } else { kept(&mz, &keep) },
        )))
    }
}
