//! `raw ms2 find` (`rawms2`, `docs/agenti/raw-ms2.md`): which product-ion scans hold a given fragment (a peak within the tolerance) or a given neutral
//! loss (precursor minus peak), each peak at least `min_rel` % of its scan's base peak. Several targets are all required in the same scan. The text
//! form (`frag 91.0542 65.0386`, `nl 43.9898`, `product 91.05 loss 18.01`) is read here, so the site, the app and the CLI read one grammar.

use crate::error::Result;
use crate::json::{round, Out};
use crate::rawms2::{bad, members_head, tol_used, Ask, Groups, Tol, LEVEL};
use crate::rawscan::ScanOut;
use crate::routes::{Query, Routes};

/// Smallest share of the scan's base peak a fragment must reach (%), and the rows the route returns when `limit` is not given.
pub const MIN_REL: f64 = 5.0;
pub const LIMIT: usize = 200;

/// The targets of the question: fragment m/z values and neutral losses (Da), the share asked and the rows kept.
#[derive(Clone, Debug, PartialEq)]
pub struct Find {
    pub frag: Vec<f64>,
    pub loss: Vec<f64>,
    pub min_rel: f64,
    pub limit: usize,
    /// A tolerance written in the text form (`tol 5ppm`, `tol 0.01`); the route's `tol`/`ppm` keys win over it.
    pub tol: Option<Tol>,
}

/// What the text form holds: the targets and, when written, the tolerance and the least share of the base peak.
#[derive(Debug, Default, PartialEq)]
pub struct Text {
    pub frag: Vec<f64>,
    pub loss: Vec<f64>,
    pub tol: Option<Tol>,
    pub min_rel: Option<f64>,
}

/// `5ppm`, `0.01da` or `0.01` (Da): the tolerance word of the text form, in the ranges of the `tol` and `ppm` keys.
fn tol_of(t: &str) -> Result<Tol> {
    let w = t.to_ascii_lowercase().replace(',', ".");
    let (num, ppm) = match w.strip_suffix("ppm") {
        Some(n) => (n, true),
        None => (w.strip_suffix("da").unwrap_or(&w), false),
    };
    match num.trim().parse::<f64>() {
        Ok(x) if ppm && (1e-3..=1e4).contains(&x) => Ok(Tol::Ppm(x)),
        Ok(x) if !ppm && (1e-6..=5.0).contains(&x) => Ok(Tol::Da(x)),
        _ => Err(bad("tol", t)),
    }
}

/// `10` or `10%`: the least share of the base peak in the text form.
fn rel_of(t: &str) -> Result<f64> {
    t.trim_end_matches('%')
        .replace(',', ".")
        .parse::<f64>()
        .ok()
        .filter(|x| (0.0..=100.0).contains(x))
        .ok_or_else(|| bad("min_rel", t))
}

/// A comma list of positive finite numbers.
fn list(k: &str, v: &str, one: fn(&str) -> Result<f64>) -> Result<Vec<f64>> {
    v.split(',')
        .map(|t| {
            let t = t.trim();
            if t.is_empty() {
                Err(bad(k, v))
            } else {
                one(t)
            }
        })
        .collect()
}

/// A fragment word of the text form: a number (m/z).
fn frag_of(t: &str) -> Result<f64> {
    match t.replace(',', ".").parse::<f64>() {
        Ok(x) if x.is_finite() && x > 0.0 => Ok(x),
        Ok(_) => Err(bad("frag", t)),
        Err(_) => Err(bad("frag", t)),
    }
}

/// A loss word of the text form: a number (Da). Formula words wait for the common text reader (TEXT-READ-CORE).
fn loss_of(t: &str) -> Result<f64> {
    match t.replace(',', ".").parse::<f64>() {
        Ok(x) if x.is_finite() && x > 0.0 => Ok(x),
        Ok(_) => Err(bad("loss", t)),
        Err(_) => Err(bad("loss", t)),
    }
}

/// `frag 91.0542 65.0386 nl 43.99 tol 5ppm min 10`: the words after `frag`/`fragment`/`product` are fragments, after `nl`/`loss` neutral losses, after
/// `tol` the tolerance and after `min`/`rel` the least share of the base peak (%); a text with no target is refused.
pub fn read_text(text: &str) -> Result<Text> {
    let mut o = Text::default();
    let mut mode = 0u8;
    for w in text
        .split(|c: char| c.is_whitespace() || c == ';')
        .filter(|w| !w.is_empty())
    {
        match w.to_ascii_lowercase().as_str() {
            "frag" | "fragment" | "product" | "fragments" => mode = 1,
            "nl" | "loss" | "losses" => mode = 2,
            "tol" | "tolerance" => mode = 3,
            "min" | "rel" => mode = 4,
            _ if mode == 1 => o.frag.push(frag_of(w)?),
            _ if mode == 2 => o.loss.push(loss_of(w)?),
            _ if mode == 3 && o.tol.is_none() => o.tol = Some(tol_of(w)?),
            _ if mode == 4 && o.min_rel.is_none() => o.min_rel = Some(rel_of(w)?),
            _ => return Err(bad("q", text)),
        }
    }
    // a `tol` or `min` with no value after it is a typo, not a default
    let dangling = (mode == 3 && o.tol.is_none()) || (mode == 4 && o.min_rel.is_none());
    if (o.frag.is_empty() && o.loss.is_empty()) || dangling {
        return Err(bad("q", text));
    }
    Ok(o)
}

impl Find {
    /// `frag=A,B` and/or `loss=X`, or the text `q=frag 91.05 nl 43.99`; `min_rel=P` (0..100, default 5) and `limit=N` (default 200, 0 keeps every scan).
    pub fn of(q: &Query) -> Result<Find> {
        let (mut frag, mut loss) = (Vec::new(), Vec::new());
        let (mut tol, mut text_rel) = (None, None);
        if let Some(t) = q.some("q") {
            if q.some("frag").is_some() || q.some("loss").is_some() {
                return Err(bad("q", t));
            }
            let x = read_text(t)?;
            (frag, loss, tol, text_rel) = (x.frag, x.loss, x.tol, x.min_rel);
        }
        if let Some(v) = q.some("frag") {
            frag = list("frag", v, frag_of)?;
        }
        if let Some(v) = q.some("loss") {
            loss = list("loss", v, loss_of)?;
        }
        if frag.is_empty() && loss.is_empty() {
            return Err(bad("frag", ""));
        }
        let min_rel = match q.some("min_rel") {
            None => text_rel.unwrap_or(MIN_REL),
            Some(v) => v
                .trim()
                .parse::<f64>()
                .ok()
                .filter(|x| (0.0..=100.0).contains(x))
                .ok_or_else(|| bad("min_rel", v))?,
        };
        let limit = match q.some("limit") {
            None => LIMIT,
            Some(v) => v.trim().parse::<usize>().map_err(|_| bad("limit", v))?,
        };
        Ok(Find {
            frag,
            loss,
            min_rel,
            limit,
            tol,
        })
    }

    /// The targets in the order they are printed: fragments, then losses.
    fn targets(&self) -> impl Iterator<Item = (bool, f64)> + '_ {
        self.frag
            .iter()
            .map(|&m| (false, m))
            .chain(self.loss.iter().map(|&m| (true, m)))
    }
}

/// The strongest peak of one scan near one target: its m/z and intensity.
#[derive(Clone, Copy)]
struct Best {
    mz: f64,
    y: f64,
}

/// One matching scan: where it is and the peak found for each target.
struct Hit {
    sid: i64,
    rt: f64,
    prec: f64,
    ce: Option<f64>,
    peaks: Vec<(f64, f64)>,
    rel_min: f64,
    /// Another product-ion scan within `NEAR_MIN` has its precursor inside this scan's isolation window: the fragments may come from either ion.
    mixed: bool,
}

/// Minutes either side of a hit searched for a scan whose precursor lies in its isolation window.
const NEAR_MIN: f64 = 0.05;
/// Two precursors this close (Da) are the same ion fragmented twice, not a second ion.
const SAME_ION: f64 = 0.02;
/// Where the losses of a scan are counted from: its precursor, NaN for a DIA window (its centre is no ion).
fn loss_origin(s: &crate::idxread::Scan) -> f64 {
    match s.wide_window() {
        Some(_) => f64::NAN,
        None => s.ion(f64::NAN),
    }
}

/// The isolation half-width assumed (Da) for a scan whose file gives none; the same as `rawms2_checks`.
const ASSUMED_HALF: f64 = crate::rawms2_checks::ASSUMED_HALF;

impl<R: crate::idxread::ReadAt> Routes<R> {
    /// `op=find`: the product-ion scans of the sample (inside `rt`) that hold every fragment and loss asked.
    pub(crate) fn ms2_find(&mut self, ask: &Ask) -> Result<ScanOut> {
        let fd = ask.find.as_ref().ok_or_else(|| bad("frag", ""))?;
        let si = self.idx.section_of(LEVEL, self.pol);
        let mut g = Groups {
            si,
            n_level: 0,
            n_no_precursor: 0,
            tol: tol_used(ask, None),
            v: Vec::new(),
        };
        let (mut hits, mut n_read) = (Vec::new(), 0);
        if let Some(si) = si {
            (hits, n_read) = self.find_hits(si, ask, fd, &mut g)?;
        }
        crate::sortc::slice_by(&mut hits, |a, b| {
            b.rel_min
                .total_cmp(&a.rel_min)
                .then(a.rt.total_cmp(&b.rt))
                .then(a.sid.cmp(&b.sid))
        });
        let n_match = hits.len();
        let keep = if fd.limit == 0 {
            n_match
        } else {
            fd.limit.min(n_match)
        };
        // every match in time order, whatever `limit` keeps: the page marks each one on the chromatogram
        let mut rts: Vec<f64> = hits.iter().map(|h| round(h.rt, 4)).collect();
        crate::sortc::slice_by(&mut rts, |a, b| a.total_cmp(b));
        let n_mixed = hits.iter().filter(|h| h.mixed).count();
        let targets: Vec<(bool, f64)> = fd.targets().collect();
        let rows: Vec<String> = hits[..keep].iter().map(|h| row(h, &targets)).collect();
        let mut m = Out::default();
        m.raw(&members_head(ask, &g));
        m.raw(",\"frag\":").floats(&fd.frag);
        m.raw(",\"loss\":").floats(&fd.loss);
        m.raw(",\"min_rel\":").num(fd.min_rel);
        let mut s = Out::default();
        s.raw("{\"n_scans\":")
            .int(n_read as i64)
            .raw(",\"n_matches\":")
            .int(n_match as i64)
            .raw(",\"n_shown\":")
            .int(keep as i64)
            .raw(",\"limit\":")
            .int(fd.limit as i64)
            .raw(",\"n_mixed\":")
            .int(n_mixed as i64)
            .raw(",\"matched_rt\":");
        s.floats(&rts);
        s.raw("}");
        Ok(ScanOut {
            members: m.0,
            summary: s.0,
            n_bins: rows.len(),
            rows,
        })
    }

    /// The scans of section `si` inside the window that hold every target, and how many were read; `g` gets the scan counts and the tolerance in force.
    fn find_hits(
        &mut self,
        si: usize,
        ask: &Ask,
        fd: &Find,
        g: &mut Groups,
    ) -> Result<(Vec<Hit>, usize)> {
        let (ar, scans) = self.idx.arrays_scans(si)?;
        g.n_level = ar.rt.len();
        let an = ar
            .scan_ids
            .iter()
            .filter_map(|&k| scans.get(k as usize)?.an.clone())
            .find(|a| !a.is_empty() && a != "?");
        g.tol = tol_used(ask, an);
        let tol = g.tol.tol;
        let mut lut = vec![u32::MAX; ar.rt.len()];
        let (mut pos, mut prec, mut from) = (Vec::<usize>::new(), Vec::new(), Vec::<f64>::new());
        for (j, &t) in ar.rt.iter().enumerate() {
            let s = scans.get(ar.scan_ids[j] as usize);
            let p = s.map_or(f64::NAN, |s| s.ion(f64::NAN));
            g.n_no_precursor += usize::from(!p.is_finite());
            if ask.rt.is_none_or(|(a, b)| t >= a && t <= b) {
                lut[j] = pos.len() as u32;
                pos.push(j);
                prec.push(p);
                from.push(s.map_or(f64::NAN, loss_origin));
            }
        }
        let targets: Vec<(bool, f64)> = fd.targets().collect();
        let nt = targets.len();
        let mut best: Vec<Option<Best>> = vec![None; pos.len() * nt];
        let mut base = vec![0.0f64; pos.len()];
        if !pos.is_empty() {
            self.idx.each_peak_for(si, &lut, |c, mz, y| {
                base[c] = base[c].max(y);
                for (t, &(is_loss, v)) in targets.iter().enumerate() {
                    let want = if is_loss { from[c] - v } else { v };
                    if want.is_finite() && (mz - want).abs() <= tol.at(want) {
                        let b = &mut best[c * nt + t];
                        if b.is_none_or(|o| y > o.y) {
                            *b = Some(Best { mz, y });
                        }
                    }
                }
            })?;
        }
        let (ar, scans) = self.idx.arrays_scans(si)?;
        let (precs, iso): (Vec<f64>, Vec<Option<(f64, f64)>>) = (0..ar.rt.len())
            .map(|j| scans.get(ar.scan_ids[j] as usize))
            .map(|s| {
                (
                    s.map_or(f64::NAN, |s| s.ion(f64::NAN)),
                    s.and_then(|s| s.iso),
                )
            })
            .unzip();
        let mut hits = Vec::new();
        for (c, &j) in pos.iter().enumerate() {
            let rel = |b: Best| 100.0 * b.y / base[c];
            let found: Option<Vec<Best>> = best[c * nt..(c + 1) * nt]
                .iter()
                .map(|b| b.filter(|b| base[c] > 0.0 && rel(*b) >= fd.min_rel))
                .collect();
            let Some(found) = found else { continue };
            hits.push(Hit {
                sid: ar.scan_ids[j],
                rt: ar.rt[j],
                prec: prec[c],
                ce: scans
                    .get(ar.scan_ids[j] as usize)
                    .and_then(crate::rawms2::ce_of),
                peaks: found.iter().map(|b| (b.mz, rel(*b))).collect(),
                rel_min: found.iter().map(|b| rel(*b)).fold(f64::INFINITY, f64::min),
                mixed: prec[c].is_finite() && is_mixed(&ar.rt, &precs, &iso, j),
            });
        }
        Ok((hits, pos.len()))
    }
}

/// Whether scan `j` (retention times `rt`, precursors `precs`, isolation windows `iso`, in time order) shares its isolation window with another ion: a scan
/// within `NEAR_MIN` whose precursor is more than `SAME_ION` away and inside the window (the file's, else the precursor +-`ASSUMED_HALF`).
fn is_mixed(rt: &[f64], precs: &[f64], iso: &[Option<(f64, f64)>], j: usize) -> bool {
    let p = precs[j];
    let w = iso[j].unwrap_or((p - ASSUMED_HALF, p + ASSUMED_HALF));
    let near = |k: &usize| (rt[*k] - rt[j]).abs() <= NEAR_MIN;
    let before = (0..j).rev().take_while(near);
    let after = (j + 1..rt.len()).take_while(near);
    before.chain(after).any(|k| {
        let q = precs[k];
        q.is_finite() && (q - p).abs() > SAME_ION && q >= w.0 && q <= w.1
    })
}

/// One row: the scan, its precursor and, for each target, the peak found with its error and its share of the base peak.
fn row(h: &Hit, targets: &[(bool, f64)]) -> String {
    let mut o = Out::default();
    o.raw("{\"scan\":")
        .int(h.sid)
        .raw(",\"rt\":")
        .num(round(h.rt, 4));
    o.raw(",\"precursor_mz\":")
        .opt(h.prec.is_finite().then(|| round(h.prec, 4)))
        .raw(",\"ce\":")
        .opt(h.ce.map(|c| round(c, 2)));
    o.raw(",\"rel_min\":").num(round(h.rel_min, 2));
    o.raw(",\"mixed\":")
        .raw(if h.mixed { "true" } else { "false" });
    o.raw(",\"hits\":[");
    for (i, (&(is_loss, v), &(mz, rel))) in targets.iter().zip(&h.peaks).enumerate() {
        let err = if is_loss { (h.prec - mz) - v } else { mz - v };
        o.raw(if i > 0 { "," } else { "" });
        o.raw("{\"kind\":")
            .str(if is_loss { "loss" } else { "frag" });
        o.raw(",\"target\":").num(v);
        o.raw(",\"mz\":").num(round(mz, 4));
        o.raw(",\"error_da\":").num(round(err, 5));
        o.raw(",\"error_ppm\":").num(round(err / mz * 1e6, 2));
        o.raw(",\"rel\":").num(round(rel, 2)).raw("}");
    }
    o.raw("]}");
    o.0
}

#[cfg(test)]
#[path = "rawms2_find_tests.rs"]
mod tests;
