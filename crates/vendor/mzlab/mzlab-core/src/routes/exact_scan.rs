//! `/api/nearest_scan` with `exact=1`: the scan a caller already holds by identity, found again in the index, never a nearest one.
//! The caller names the scan by its time and by `scank` (the physical number of the scan in the reader) or `native` (the id of the scan in the
//! mzML); `sample` and `polarity` are checked when given. The answer is the one scan, or all `null` when none or more than one fits.

use super::*;

/// What a request of an exact lookup says about the scan.
struct Want<'a> {
    rt: f64,
    scank: Option<usize>,
    native: Option<&'a str>,
    polarity: Option<i8>,
}

impl Want<'_> {
    /// The scan has the time (to the four decimals of `scanlist`), the polarity and every identity asked.
    fn fits(&self, s: &crate::idxread::Scan) -> bool {
        crate::json::round(s.rt, 4) == crate::json::round(self.rt, 4)
            && self.polarity.is_none_or(|p| s.polarity == p)
            && self.scank.is_none_or(|k| s.k == Some(k))
            && self.native.is_none_or(|n| s.native == n)
    }
}

const NONE: &str = "{\"si\":null,\"sid\":null,\"rt\":null}";

impl<R: ReadAt> Routes<R> {
    /// The scan of the level (and `filter` or `precursor`, as the nearest lookup selects) that has the time and the identity of the request.
    /// `si` is its place among the scans the request selects (the index of the same list in `scanlist`), `sid` its row in the scan table.
    /// Without an identity, with a sample the index is not of, with a polarity that does not agree or with more than one scan that fits:
    /// all `null`. A `scank` is a reader number: it is never compared with a `sid`.
    pub(super) fn exact_scan(&mut self, q: &Query) -> Result<Option<String>> {
        let Some(rt) = q.num("rt")? else {
            return Ok(None);
        };
        let scank = q.num("scank")?;
        if scank.is_some_and(|k| k < 0.0 || k.fract() != 0.0 || k > u32::MAX as f64) {
            return Err(Error::new("err.request.badNumber").with("name", "scank"));
        }
        let native = q.some("native");
        let polarity = q.num("polarity")?.map(|p| p as i8);
        if scank.is_none() && native.is_none() || !rt.is_finite() {
            return Ok(Some(NONE.into()));
        }
        if let Some(c) = q.num("sample")? {
            // an mzML is one sample; a vendor file says which one the index was built from
            let own = self.idx.r.reader().map_or(0, |(_, c)| c);
            if c != own as f64 {
                return Ok(Some(NONE.into()));
            }
        }
        let want = Want {
            rt,
            scank: scank.map(|k| k as usize),
            native,
            polarity,
        };
        let (level, precursor) = (q.level(), q.num("precursor")?);
        let Some(section) = self.idx.section_of(level, self.pol) else {
            return Ok(Some(NONE.into()));
        };
        let fl = self.filtro(q.get("filter"))?;
        let (ar, scans) = self.idx.arrays_scans(section)?;
        let mut selected = 0;
        let mut hit: Option<(usize, usize)> = None;
        let mut hits = 0;
        for &id in &ar.scan_ids {
            let s = &scans[id as usize];
            let ok = match (&fl, precursor) {
                (Some(f), _) => f.passes(id as usize, s),
                (None, Some(p)) => (s.prec(-100.0) - p).abs() <= 0.6,
                (None, None) => true,
            };
            if !ok {
                continue;
            }
            if want.fits(s) {
                hits += 1;
                hit = Some((selected, id as usize));
            }
            selected += 1;
        }
        let (Some((si, id)), 1) = (hit, hits) else {
            return Ok(Some(NONE.into()));
        };
        let mut o = Out::default();
        o.raw("{\"si\":")
            .int(si as i64)
            .raw(",\"sid\":")
            .int(id as i64)
            .raw(",\"rt\":")
            .num(scans[id].rt)
            .raw("}");
        Ok(Some(o.0))
    }
}
