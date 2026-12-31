//! `/api/scanlist`: the scan metadata arrays of one level, streamed directly into a pre-reserved JSON buffer without temporary vectors.

use super::*;

impl<R: ReadAt> Routes<R> {
    pub(super) fn scanlist(&mut self, q: &Query) -> Result<Option<String>> {
        let level = q.level();
        let filt = q.some("filt");
        let Some(si) = self.idx.section_of(level, self.pol) else {
            let mut o = Out::default();
            o.raw("{\"level\":").int(level as i64);
            o.raw(",\"n\":0,\"sid\":[],\"no\":[],\"rt\":[],\"tic\":[],\"prec\":[],\"bpmz\":[],\"bpint\":[]}");
            return Ok(Some(o.0));
        };
        let fl = self.filtro(filt)?;
        let untimed = self.idx.no_times();
        let (ar, scans) = self.idx.arrays_scans(si)?;
        let sel: Option<Vec<usize>> = fl.as_ref().map(|f| {
            (0..ar.scan_ids.len())
                .filter(|&j| f.passes(ar.scan_ids[j] as usize, &scans[ar.scan_ids[j] as usize]))
                .collect()
        });
        let count = sel.as_ref().map_or(ar.scan_ids.len(), Vec::len);
        let bp_dec = if sel.is_none() {
            crate::smallint::decimals(&ar.bp_inten)
        } else {
            let bp: Vec<f64> = sel
                .as_deref()
                .unwrap_or_default()
                .iter()
                .map(|&j| ar.bp_inten[j])
                .collect();
            crate::smallint::decimals(&bp)
        };
        let mut o = Out(String::with_capacity(count * 56 + 128));
        o.raw("{\"level\":")
            .int(level as i64)
            .raw(",\"n\":")
            .int(count as i64);
        write_scanlist_cols(&mut o, ar, scans, sel.as_deref(), untimed, bp_dec);
        o.raw("}");
        Ok(Some(o.0))
    }
}

#[inline]
fn write_rounded_num(o: &mut Out, v: f64, nd: usize) {
    if v.to_bits() == 0 {
        o.raw("0");
    } else {
        o.num(crate::json::round(v, nd));
    }
}

fn for_each_sel(n: usize, sel: Option<&[usize]>, mut f: impl FnMut(usize, usize)) {
    match sel {
        Some(s) => s.iter().copied().enumerate().for_each(|(i, j)| f(i, j)),
        None => (0..n).enumerate().for_each(|(i, j)| f(i, j)),
    }
}

fn write_scanlist_cols(
    o: &mut Out,
    ar: &crate::idxread::ScanArrays,
    scans: &[crate::idxread::Scan],
    sel: Option<&[usize]>,
    untimed: bool,
    bp_dec: usize,
) {
    let n = ar.scan_ids.len();
    o.raw(",\"sid\":[");
    for_each_sel(n, sel, |i, j| {
        o.raw(if i > 0 { "," } else { "" }).int(ar.scan_ids[j]);
    });
    o.raw("],\"no\":[");
    for_each_sel(n, sel, |i, j| {
        let sid = ar.scan_ids[j] as usize;
        o.raw(if i > 0 { "," } else { "" })
            .int(scans[sid].number(sid));
    });
    o.raw("],\"rt\":[");
    for_each_sel(n, sel, |i, j| {
        o.raw(if i > 0 { "," } else { "" });
        let v = if untimed {
            f64::NAN
        } else {
            scans[ar.scan_ids[j] as usize].rt
        };
        write_rounded_num(o, v, 4);
    });
    o.raw("],\"tic\":[");
    // a scan whose header states no total ion current takes the sum of its points, as the TIC trace does
    for_each_sel(n, sel, |i, j| {
        let t = scans[ar.scan_ids[j] as usize].tic;
        o.raw(if i > 0 { "," } else { "" })
            .num(crate::idxread::tic_shown(t, ar.sumint[j]).0);
    });
    o.raw("],\"prec\":[");
    for_each_sel(n, sel, |i, j| {
        o.raw(if i > 0 { "," } else { "" });
        let p = scans[ar.scan_ids[j] as usize].prec(f64::NAN);
        o.opt((!p.is_nan()).then(|| crate::json::round(p, 5)));
    });
    o.raw("],\"bpmz\":[");
    for_each_sel(n, sel, |i, j| {
        o.raw(if i > 0 { "," } else { "" });
        write_rounded_num(o, ar.bp_mz[j], 5);
    });
    o.raw("],\"bpint\":[");
    for_each_sel(n, sel, |i, j| {
        o.raw(if i > 0 { "," } else { "" });
        write_rounded_num(o, ar.bp_inten[j], bp_dec);
    });
    o.raw("]");
}
