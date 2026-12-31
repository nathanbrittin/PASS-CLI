//! `raw ms2 spectrum` (`rawms2`): the precursor asked is matched to one group of product-ion scans, and only those scans are read.
//! The spectrum is the mean per bin over the group's scans (nothing subtracted), each bin with its loss from the precursor named from `rawloss`; its
//! `sum_evidence` is the evidence of `spectrum get --sum` (`specsum`) for the same window and precursor. The XIC is in `rawms2/xic.rs`.

use std::collections::{BTreeMap, BTreeSet};

use crate::error::{Error, Result};
use crate::idxread::ReadAt;
use crate::ionfill::Counting;
use crate::json::{round, Out};
use crate::rawms2::{ce_of, members_head, Ask, Group, Groups, CE_TOL, LEVEL};
use crate::rawscan::ScanOut;
use crate::routes::Routes;

/// The group of `p`: the one whose precursors span `p`, else the one whose median is nearest, within the tolerance at `p`; else `err.raw.ms2.precursor`
/// naming the nearest three.
pub(crate) fn pick(g: &Groups, p: f64) -> Result<&Group> {
    // a precursor as `list` prints it, 4 decimals, is inside its own group
    if let Some(b) = g.v.iter().find(|b| p >= b.lo - 5e-5 && p <= b.hi + 5e-5) {
        return Ok(b);
    }
    let mut by: Vec<&Group> = g.v.iter().collect();
    crate::sortc::slice_by(&mut by, |a, b| {
        (a.mz - p)
            .abs()
            .total_cmp(&(b.mz - p).abs())
            .then(a.mz.total_cmp(&b.mz))
    });
    match by.first() {
        Some(b) if (b.mz - p).abs() <= g.tol.tol.at(p) => Ok(b),
        _ => {
            let near: Vec<String> = by
                .iter()
                .take(3)
                .map(|x| round(x.mz, 4).to_string())
                .collect();
            Err(Error::new("err.raw.ms2.precursor")
                .with("precursor", p)
                .with(
                    "nearest",
                    if near.is_empty() {
                        "none".into()
                    } else {
                        near.join(", ")
                    },
                ))
        }
    }
}

/// The `precursor` asked and the `match` found: the group's m/z, its spread, the distance and the channel-free count of its scans.
pub(crate) fn match_json(o: &mut Out, p: f64, grp: &Group) {
    o.raw(",\"precursor\":").num(p);
    o.raw(",\"match\":{\"precursor_mz\":")
        .num(round(grp.mz, 4))
        .raw(",\"precursor_min\":")
        .num(round(grp.lo, 4))
        .raw(",\"precursor_max\":")
        .num(round(grp.hi, 4));
    o.raw(",\"delta\":")
        .num(round(grp.mz - p, 4))
        .raw(",\"n_scans\":")
        .int(grp.pos.len() as i64)
        .raw("}");
}

/// The bins of a spectrum: the sum of each bin over the scans and the scans that hold it.
struct Bins {
    sums: BTreeMap<i64, f64>,
    present: BTreeMap<i64, usize>,
    /// The sums in ions, when the intensities are counts.
    ions: BTreeMap<i64, f64>,
}

/// The rows of the spectrum (`cells` by sum, highest first, `n` scans) and the losses named among them, in mass order.
fn spectrum_rows(
    ask: &Ask,
    grp: &Group,
    cells: &[(i64, f64)],
    b: &Bins,
    n: f64,
    dia: bool,
) -> (Vec<String>, Vec<&'static str>) {
    let base = cells.first().map_or(1.0, |c| c.1 / n);
    let keep = if ask.top == 0 {
        cells.len()
    } else {
        ask.top.min(cells.len())
    };
    let pc = ask.bin.centre(ask.bin.of(grp.mz));
    let nd = if ask.bin == crate::rawscan::Bin::Tenth {
        1
    } else {
        0
    };
    let mut losses: Vec<(i64, &'static str)> = Vec::new();
    let rows = cells[..keep]
        .iter()
        .map(|&(k, s)| {
            let mz = ask.bin.centre(k);
            let loss = round(pc - mz, nd);
            let name = (loss > 0.0 && !dia)
                .then(|| crate::rawloss::name_of(loss, 0.3))
                .flatten();
            if let Some(nm) = name.filter(|nm| !losses.iter().any(|l| l.1 == *nm)) {
                losses.push((loss.round() as i64, nm));
            }
            let mut o = Out::default();
            o.raw("{\"bin\":").int(k).raw(",\"mz\":").num(mz);
            o.raw(",\"mean\":")
                .num(crate::smallint::rounded_mean(s / n));
            o.raw(",\"share\":").num(round(100.0 * s / n / base, 2));
            o.raw(",\"loss_da\":")
                .opt((!dia).then_some(loss))
                .raw(",\"loss_name\":");
            match name {
                Some(nm) => o.str(nm),
                None => o.raw("null"),
            };
            o.raw(",\"n_scans_present\":")
                .int(b.present.get(&k).copied().unwrap_or(0) as i64);
            o.raw(",\"counts\":")
                .opt(b.ions.get(&k).map(|&n| round(n, 3)))
                .raw("}");
            o.0
        })
        .collect();
    crate::sortc::slice_by(&mut losses, |a, b| a.0.cmp(&b.0));
    (rows, losses.into_iter().map(|l| l.1).collect())
}

/// The `summary` of a spectrum.
fn spectrum_summary(ask: &Ask, n_scans: usize, cells: &[(i64, f64)], losses: &[&str]) -> String {
    let mut s = Out::default();
    s.raw("{\"n_scans\":")
        .int(n_scans as i64)
        .raw(",\"base_peak\":");
    match cells.first() {
        Some(&(k, v)) => s
            .raw("{\"mz\":")
            .num(ask.bin.centre(k))
            .raw(",\"mean\":")
            .num(crate::smallint::rounded_mean(v / n_scans.max(1) as f64))
            .raw("}"),
        None => s.raw("null"),
    };
    s.raw(",\"losses_found\":[");
    for (i, l) in losses.iter().enumerate() {
        s.raw(if i > 0 { "," } else { "" }).str(l);
    }
    s.raw("],\"n_bins\":").int(cells.len() as i64).raw("}");
    s.0
}

/// Times of the scans and one trace per window.
pub type ProductTraces = (Vec<f64>, Vec<Vec<f64>>);

impl<R: ReadAt> Routes<R> {
    /// The ion quantum of the product-ion level (`raw info`'s rule) with its JSON.
    pub(crate) fn ms2_counting(&mut self) -> Result<Counting> {
        let probe = self.probe(LEVEL, crate::rawxic::PROBE)?;
        self.counting(&probe, crate::rawxic::PROBE)
    }

    /// The group's scans inside the window and, with `ce`, within `CE_TOL` of it.
    fn spectrum_scans(
        &mut self,
        si: usize,
        grp: &Group,
        ask: &Ask,
        (lo, hi): (f64, f64),
    ) -> Result<Vec<usize>> {
        let (ar, scans) = self.idx.arrays_scans(si)?;
        let ce_ok = |j: usize| {
            ask.ce.is_none_or(|e| {
                scans
                    .get(ar.scan_ids[j] as usize)
                    .and_then(ce_of)
                    .is_some_and(|c| (c - e).abs() <= CE_TOL)
            })
        };
        Ok(grp
            .pos
            .iter()
            .copied()
            .filter(|&j| ar.rt[j] >= lo && ar.rt[j] <= hi && ce_ok(j))
            .collect())
    }

    /// The bins of the scans `pos` of section `si`, and their ions with the quantum of `by`.
    fn bins(
        &mut self,
        si: usize,
        pos: &[usize],
        bin: crate::rawscan::Bin,
        by: &Counting,
    ) -> Result<Bins> {
        let mut lut = vec![u32::MAX; self.idx.arrays(si)?.rt.len()];
        for (n, &j) in pos.iter().enumerate() {
            lut[j] = n as u32;
        }
        let mut sums: BTreeMap<i64, f64> = BTreeMap::new();
        let mut weighed: BTreeMap<i64, f64> = BTreeMap::new();
        let mut seen: BTreeSet<(i64, usize)> = BTreeSet::new();
        if !pos.is_empty() {
            self.idx.each_peak_for(si, &lut, |c, mz, y| {
                let k = bin.of(mz);
                *sums.entry(k).or_default() += y;
                if by.weights.is_some() {
                    *weighed.entry(k).or_default() += y * by.weight(pos[c]);
                }
                seen.insert((k, c));
            })?;
        }
        let mut present: BTreeMap<i64, usize> = BTreeMap::new();
        for (k, _) in &seen {
            *present.entry(*k).or_default() += 1;
        }
        let counts = if by.weights.is_some() {
            &weighed
        } else {
            &sums
        };
        // filled one by one: `collect` brings a std sort of its own (`.wasm` weight)
        let mut ions = BTreeMap::new();
        if let Some(q) = by.q {
            for (&k, s) in counts {
                ions.insert(k, s / q);
            }
        }
        Ok(Bins {
            sums,
            present,
            ions,
        })
    }

    pub(crate) fn ms2_spectrum(&mut self, ask: &Ask) -> Result<ScanOut> {
        let p = ask.precursor.unwrap_or(f64::NAN);
        let g = self.ms2_groups(ask, None)?;
        let grp = pick(&g, p)?;
        let counting = self.ms2_counting()?;
        let si = g.si.unwrap_or(0);
        let win = ask.rt.unwrap_or((f64::NEG_INFINITY, f64::INFINITY));
        let pos = self.spectrum_scans(si, grp, ask, win)?;
        let b = self.bins(si, &pos, ask.bin, &counting)?;
        let mut cells: Vec<(i64, f64)> = b
            .sums
            .iter()
            .map(|(&k, &s)| (k, s))
            .filter(|c| c.1 > 0.0)
            .collect();
        crate::sortc::slice_by(&mut cells, |a, b| b.1.total_cmp(&a.1).then(a.0.cmp(&b.0)));
        // the centre of a DIA window is no ion: no loss is counted from it
        let dia = self.wide(si, &pos)?;
        let (rows, losses) = spectrum_rows(ask, grp, &cells, &b, pos.len() as f64, dia);
        let mut m = Out::default();
        m.raw(&members_head(ask, &g));
        match_json(&mut m, p, grp);
        m.raw(",\"bin\":")
            .str(ask.bin.name())
            .raw(",\"ce\":")
            .opt(ask.ce);
        m.raw(",\"top\":").int(ask.top as i64);
        m.raw(",\"ion_quantum\":").raw(&counting.json);
        let ev = self.sum_evidence(
            LEVEL,
            win,
            (Some(grp.mz), None),
            None,
            crate::specsum::NO_BACKGROUND,
        )?;
        m.raw(",\"sum_evidence\":").raw(&ev);
        Ok(ScanOut {
            members: m.0,
            summary: spectrum_summary(ask, pos.len(), &cells, &losses),
            n_bins: cells.len(),
            rows,
        })
    }

    /// The summed intensity inside each window (mass, half width in Da) of `mzs`, per scan of `pos` (positions of section `si`, in rt order).
    pub(crate) fn traces(
        &mut self,
        si: usize,
        pos: &[usize],
        mzs: &[(f64, f64)],
    ) -> Result<Vec<Vec<f64>>> {
        let mut lut = vec![u32::MAX; self.idx.arrays(si)?.rt.len()];
        for (n, &j) in pos.iter().enumerate() {
            lut[j] = n as u32;
        }
        let mut y = vec![vec![0.0; pos.len()]; mzs.len()];
        if !pos.is_empty() {
            self.idx.each_peak_for(si, &lut, |c, mz, v| {
                for (k, (m, win)) in mzs.iter().enumerate() {
                    if (mz - m).abs() <= *win {
                        y[k][c] += v;
                    }
                }
            })?;
        }
        Ok(y)
    }

    /// The traces of the product windows `mzs` over the MS2 scans whose precursor is within `tol` Da of `precursor`, in scan order; `None`
    /// without such a scan.
    pub fn product_traces(
        &mut self,
        precursor: f64,
        tol: f64,
        mzs: &[(f64, f64)],
    ) -> Result<Option<ProductTraces>> {
        let Some(si) = self.idx.section_of(LEVEL, self.pol) else {
            return Ok(None);
        };
        let (ar, scans) = self.idx.arrays_scans(si)?;
        let (rt, pos): (Vec<f64>, Vec<usize>) = (ar.rt.iter().zip(&ar.scan_ids).enumerate())
            .filter(|&(_, (_, &id))| {
                let ion = scans.get(id as usize).map_or(f64::NAN, |s| s.ion(f64::NAN));
                (ion - precursor).abs() <= tol
            })
            .map(|(j, (&t, _))| (t, j))
            .unzip();
        if pos.is_empty() {
            return Ok(None);
        }
        let y = self.traces(si, &pos, mzs)?;
        Ok(Some((rt, y)))
    }

    /// The MS1 trace of `mz` (± `da`) over the scans inside `(a, b)`: times and intensities; `None` without MS1 scans.
    pub(crate) fn ms1_trace(
        &mut self,
        mz: f64,
        da: f64,
        (a, b): (f64, f64),
    ) -> Result<Option<(Vec<f64>, Vec<f64>)>> {
        let Some(s1) = self.idx.section_of(1, self.pol) else {
            return Ok(None);
        };
        let (t1, pos1): (Vec<f64>, Vec<usize>) = {
            let ar = self.idx.arrays(s1)?;
            ar.rt
                .iter()
                .enumerate()
                .filter(|&(_, &t)| t >= a && t <= b)
                .map(|(j, &t)| (round(t, 4), j))
                .unzip()
        };
        let y1 = self.traces(s1, &pos1, &[(mz, da)])?.remove(0);
        Ok(Some((t1, y1)))
    }
}
