//! `/api/specions` (`spectrum ions`): the ions of a window as a table, one row per ion of the mean spectrum. A direct infusion has no peak in time, so what it
//! says of an ion is not a height at an apex but its mean, in how many scans it is and how much it moves from scan to scan. The lines are the ones of the
//! mean spectrum (`Cells`): one per ion at high resolution, one per nominal mass at unit resolution, the tops of the averaged line at a profile level.

use crate::error::{Error, Result};
use crate::hrpeaks::Made;
use crate::hrroutes::precursor_tol;
use crate::idxread::ReadAt;
use crate::isogroup::{group, Peaks, Rule, D_13C};
use crate::iteminfo::hr_profile;
use crate::json::{round, Out};
use crate::routes::{Query, Routes};
use crate::smallint::rounded_or;
use crate::specpeaks::{nominal, profile_peaks};
use crate::specsum::scan_mask;

use super::cells::Cells;

/// Lines under this percentage of the base peak are counted, not listed (`min_rel=`).
pub const MIN_REL: f64 = 0.1;
/// Highest charge looked for at high resolution; the isotopes of a multiply charged ion are not resolved at unit resolution.
const MAX_CHARGE: i32 = 6;
/// Half window (Da) of an isotope step at unit resolution.
const UNIT_TOL: f64 = 0.3;
/// Cells of 3 ppm without a point after which a peak of a high-resolution profile ends.
const GAP: i64 = 8;

/// The scans a request takes: the row each position of the section has among them (`u32::MAX` = not taken) and their number.
struct Taken {
    si: usize,
    lut: Vec<u32>,
    n: usize,
    neg: bool,
}

/// One line of the mean spectrum: m/z, mean intensity and the m/z between which the points of a scan are its own.
#[derive(Clone, Copy)]
struct Line {
    mz: f64,
    y: f64,
    span: (f64, f64),
    /// The mean of the background taken off `y` (0 without one).
    under: f64,
}

/// What the scans say of a line: how many hold it, the relative standard deviation (%) of its intensity over all of them, and its mean.
type Seen = (u32, Option<f64>, f64);

/// Two bounds: from and to in minutes, or a precursor and its tolerance.
type Span = (f64, f64);

/// The scans to average and those of the background, as the request gives them (minutes).
struct Stretches {
    own: (f64, f64),
    background: Vec<(f64, f64)>,
}

/// An ion of the stream stays when it is this many standard deviations of its background over it.
const OVER_STREAM: f64 = 3.0;

impl<R: ReadAt> Routes<R> {
    /// `/api/specions?[rt0=A&rt1=B][&level=N][&precursor=P][&scans=RANGES][&min_rel=0.1]`: without `rt0` and `rt1` the whole file. `bg0=A&bg1=B[&bg2=C&bg3=D]`
    /// takes off the mean of one or two stretches of the run; `injection=N` gives the window and the background of a plug of `/api/injections`.
    pub fn spec_ions_route(&mut self, q: &Query) -> Result<Option<String>> {
        let level = q.level();
        let Stretches {
            own: (a, b),
            background,
        } = self.stretches(q, level)?;
        let min_rel = super::param(q, "min_rel", MIN_REL, (0.0, 100.0), false)?;
        let hr = hr_profile(&self.idx.scans, level == 1, true);
        let tol_ppm = if hr.ppm > 0.0 { hr.ppm } else { 5.0 };
        let tol = |p: f64| if hr.on { precursor_tol(p, hr.ppm) } else { 0.6 };
        let want = q
            .num("precursor")?
            .filter(|_| level > 1)
            .map(|p| (p, tol(p)));
        let mask = scan_mask(q.some("scans"), self.idx.scans.len())?;
        let taken = self.taken(level, &[(a.min(b), a.max(b))], want, mask.as_deref())?;
        let Some(t) = taken.filter(|t| t.n > 0) else {
            let whole = a.is_infinite() && b.is_infinite();
            let span = if whole {
                String::new()
            } else {
                format!("between {a} and {b} min ")
            };
            let id = format!("{span}at MS level {level}");
            return Err(Error::new("err.scan.unknown").with("id", id));
        };
        let profile = self.idx.scans.iter().any(|s| s.level == level && s.profile);
        let cells = self.cells(level, hr.on.then_some(tol_ppm), profile)?;
        let mut lines = self.lines(&t, cells, profile)?;
        let stream = self.without_stream(&t, &mut lines, (level, &background, want), profile)?;
        let top = lines.iter().fold(0.0, |m: f64, l| m.max(l.y));
        let kept: Vec<Line> = lines
            .iter()
            .copied()
            .filter(|l| l.y > 0.0 && l.y >= top * min_rel / 100.0)
            .collect();
        let off = lines.iter().filter(|l| l.y <= 0.0 && l.under > 0.0).count();
        let seen = self.seen(&t, &kept, profile)?;
        let mut o = Out::default();
        o.raw("{\"ms_level\":").int(i64::from(level));
        o.raw(",\"scans\":").int(t.n as i64);
        if let Some(n) = q.num("injection")? {
            o.raw(",\"injection\":{\"n\":").num(n);
            o.raw(",\"rt\":[").num(a).raw(",").num(b).raw("]}");
        }
        o.raw(",\"mode\":").str(if hr.on { "hr" } else { "unit" });
        o.raw(",\"profile\":")
            .raw(if profile { "true" } else { "false" });
        o.raw(",\"tol_ppm\":").opt(hr.on.then_some(tol_ppm));
        o.raw(",\"min_rel\":").num(min_rel);
        o.raw(",\"n_ions\":").int(kept.len() as i64);
        o.raw(",\"n_below\":")
            .int((lines.len() - kept.len() - off) as i64);
        if !background.is_empty() {
            o.raw(",\"background\":{\"rt\":[");
            for (i, (a, b)) in background.iter().enumerate() {
                o.raw(if i > 0 { ",[" } else { "[" }).num(*a);
                o.raw(",").num(*b).raw("]");
            }
            o.raw("],\"scans\":").int(stream as i64);
            o.raw(",\"n_ions\":").int(off as i64).raw("}");
        }
        let rule = Rule {
            max_charge: if hr.on { MAX_CHARGE } else { 1 },
            rt_tol: 1.0,
            tol: if hr.on { tol_ppm } else { -UNIT_TOL },
            legacy_plus2_cap: false,
            neg: t.neg,
        };
        rows(
            &mut o,
            &kept,
            &seen,
            (t.n, top, !background.is_empty()),
            &rule,
            if hr.on { hr.dec + 1 } else { 3 },
        );
        Ok(Some(o.raw("}").0.clone()))
    }

    fn cells(&mut self, level: u8, ppm: Option<f64>, profile: bool) -> Result<Cells> {
        Ok(match (ppm, profile) {
            (Some(ppm), _) => Cells::Hr(ppm),
            (None, false) => Cells::Nominal,
            (None, true) => match self.level_step(level)? {
                Some((_, step)) => Cells::Profile(step),
                None => Cells::Nominal,
            },
        })
    }

    fn stretches(&mut self, q: &Query, level: u8) -> Result<Stretches> {
        if let Some(n) = q.num("injection")? {
            let (found, _) = self.injections_of(level, q.num("precursor")?)?;
            // NaN and a number under 1 become 0, which is no injection
            let p = (n as usize)
                .checked_sub(1)
                .filter(|_| n.fract() == 0.0)
                .and_then(|i| found.get(i));
            let p = p.ok_or_else(|| {
                Error::new("err.spec.injection")
                    .with("n", n)
                    .with("found", found.len())
            })?;
            return Ok(Stretches {
                own: p.window,
                background: p.background.into_iter().collect(),
            });
        }
        let mut background = Vec::new();
        for (lo, hi) in [("bg0", "bg1"), ("bg2", "bg3")] {
            if let (Some(a), Some(b)) = (q.num(lo)?, q.num(hi)?) {
                background.push((a.min(b), a.max(b)));
            }
        }
        Ok(Stretches {
            own: (
                q.num("rt0")?.unwrap_or(f64::NEG_INFINITY),
                q.num("rt1")?.unwrap_or(f64::INFINITY),
            ),
            background,
        })
    }

    /// Takes the mean of the background off each line and keeps it in `under`; a line that is not over the stream becomes 0. The scans of the background.
    fn without_stream(
        &mut self,
        t: &Taken,
        lines: &mut [Line],
        (level, background, want): (u8, &[Span], Option<Span>),
        profile: bool,
    ) -> Result<usize> {
        if background.is_empty() {
            return Ok(0);
        }
        let Some(b) = self
            .taken(level, background, want, None)?
            .filter(|b| b.n > 0)
        else {
            let (from, to) = background[0];
            let id = format!("between {from} and {to} min at MS level {level}");
            return Err(Error::new("err.scan.unknown").with("id", id));
        };
        let under = self.seen(&b, lines, profile)?;
        // the line of a profile is the top of the mean, the scans give the mean of the tops: the share of the two is the same measure
        let own = if profile {
            self.seen(t, lines, true)?
        } else {
            Vec::new()
        };
        for (i, l) in lines.iter_mut().enumerate() {
            let (_, rsd, mean) = under[i];
            let scale = own.get(i).map_or(1.0, |o| l.y / o.2.max(f64::MIN_POSITIVE));
            l.under = mean * scale;
            let net = l.y - l.under;
            let noise = rsd.unwrap_or(0.0) / 100.0 * l.under;
            l.y = if l.under > 0.0 && net <= OVER_STREAM * noise {
                0.0
            } else {
                net
            };
        }
        Ok(b.n)
    }

    /// The scans of `level` in the windows, of the precursor and of the mask when given; `None` = no section of this level.
    fn taken(
        &mut self,
        level: u8,
        windows: &[(f64, f64)],
        want: Option<(f64, f64)>,
        mask: Option<&[bool]>,
    ) -> Result<Option<Taken>> {
        let Some(si) = self.idx.section_of(level, self.pol) else {
            return Ok(None);
        };
        let (ar, scans) = self.idx.arrays_scans(si)?;
        let mut t = Taken {
            si,
            lut: vec![u32::MAX; ar.rt.len()],
            n: 0,
            neg: true,
        };
        for (j, row) in t.lut.iter_mut().enumerate() {
            let id = ar.scan_ids[j] as usize;
            let s = &scans[id];
            let rt = ar.rt[j];
            if windows.iter().any(|(lo, hi)| rt >= *lo && rt <= *hi)
                && mask.is_none_or(|m| m[id])
                && want.is_none_or(|(p, tol)| (s.prec(-1.0) - p).abs() <= tol)
            {
                *row = t.n as u32;
                t.n += 1;
                t.neg &= s.polarity < 0;
            }
        }
        Ok(Some(t))
    }

    /// The lines of the mean spectrum, in order of m/z.
    fn lines(&mut self, t: &Taken, cells: Cells, profile: bool) -> Result<Vec<Line>> {
        // cells come in order because the peaks do
        let (mut cell, mut acc, mut points) = (i64::MIN, crate::analysis::Acc::default(), 0usize);
        let (mut key, mut mz, mut y, mut n) = (vec![], vec![], vec![], vec![]);
        let mut together = crate::linejoin::Together::default();
        let mut own = crate::hrstep::OwnRead::new(if profile { t.n } else { 0 });
        let hr_lines = matches!(cells, Cells::Hr(_)) && !profile;
        self.idx.each_peak_for(t.si, &t.lut, |row, m, v| {
            let c = cells.key(m);
            if c != cell {
                if cell != i64::MIN {
                    key.push(cell);
                    mz.push(acc.mz());
                    y.push(acc.sy);
                    n.push(points);
                }
                (cell, acc, points) = (c, Default::default(), 0);
            }
            acc.add(v, m);
            points += 1;
            if hr_lines {
                together.see(row, mz.len());
            }
            if profile {
                own.see(row, m);
            }
        })?;
        if cell != i64::MIN {
            key.push(cell);
            mz.push(acc.mz());
            y.push(acc.sy);
            n.push(points);
        }
        let scans = t.n as f64;
        Ok(match cells {
            Cells::Hr(ppm) if profile => {
                let own = own.done();
                // a cell that takes two points of a scan holds their mean, not their sum
                let y: Vec<f64> = y
                    .iter()
                    .zip(&n)
                    .map(|(v, n)| v / scans.max(*n as f64))
                    .collect();
                tops(
                    &key,
                    &mz,
                    &y,
                    Made {
                        scans: t.n,
                        ppm: if t.n > 1 { ppm } else { 0.0 },
                        own: (t.n > 1).then_some(&own),
                    },
                )
            }
            Cells::Hr(ppm) => {
                let (mz, y) = together.join(&mz, &y, ppm);
                let half = |m: f64| 2.0 * ppm * 1e-6 * m;
                between(mz.iter().zip(&y).map(|(m, v)| (*m, v / scans)), half)
            }
            Cells::Nominal => {
                let (mz, y) = super::per_nominal(&mz, &y);
                unit(mz.iter().zip(&y).map(|(m, v)| (*m, v / scans)))
            }
            Cells::Profile(_) => {
                let y: Vec<f64> = y.iter().map(|v| v / scans).collect();
                let (mz, y) = profile_peaks(&mz, &y, 0.0);
                unit(mz.into_iter().zip(y))
            }
        })
    }

    /// In how many scans each line is and how its intensity varies over them (a scan without it counts as 0).
    fn seen(&mut self, t: &Taken, lines: &[Line], profile: bool) -> Result<Vec<Seen>> {
        let mut out: Vec<Seen> = vec![(0, None, 0.0); lines.len()];
        let mut of = vec![0.0f64; t.n];
        let mut at = 0;
        // the spans are in order and do not overlap, so the points of a line come together
        self.idx.each_peak_for(t.si, &t.lut, |row, m, v| {
            while at < lines.len() && m > lines[at].span.1 {
                out[at] = spread(&mut of);
                at += 1;
            }
            if at < lines.len() && m >= lines[at].span.0 {
                let x = &mut of[row];
                *x = if profile { x.max(v) } else { *x + v };
            }
        })?;
        if at < lines.len() {
            out[at] = spread(&mut of);
        }
        Ok(out)
    }
}

/// The scans above zero and the relative standard deviation (%) of a line; the row is emptied for the next one.
fn spread(of: &mut [f64]) -> Seen {
    let n = of.len() as f64;
    let mean = of.iter().sum::<f64>() / n;
    let hits = of.iter().filter(|v| **v > 0.0).count() as u32;
    let sq = of.iter().map(|v| (v - mean) * (v - mean)).sum::<f64>();
    of.fill(0.0);
    let rsd = (n > 1.0 && mean > 0.0).then(|| (sq / (n - 1.0)).sqrt() / mean * 100.0);
    (hits, rsd, mean)
}

/// Unit resolution: the points of a scan in the nominal window of a line are its own.
fn unit(lines: impl Iterator<Item = (f64, f64)>) -> Vec<Line> {
    let window = |m: f64| nominal(m) as f64 - crate::specpeaks::XIC_BELOW;
    lines
        .map(|(mz, y)| Line {
            mz,
            y,
            span: (window(mz), (window(mz) + 1.0).next_down()),
            under: 0.0,
        })
        .collect()
}

/// High resolution: a line reaches `half` of its m/z on each side, or the middle between two lines nearer than that.
fn between(lines: impl Iterator<Item = (f64, f64)>, half: impl Fn(f64) -> f64) -> Vec<Line> {
    let mut out: Vec<Line> = Vec::new();
    for (mz, y) in lines {
        let mut lo = mz - half(mz);
        if let Some(p) = out.last_mut() {
            let mid = (p.mz + mz) / 2.0;
            p.span.1 = p.span.1.min(mid.next_down());
            lo = lo.max(mid);
        }
        out.push(Line {
            mz,
            y,
            span: (lo, mz + half(mz)),
            under: 0.0,
        });
    }
    out
}

/// The tops of a high-resolution profile (`hrpeaks::tops`): a peak ends at a gap wider than the step of a scan, or of the cells around it.
fn tops(key: &[i64], mz: &[f64], y: &[f64], made: Made) -> Vec<Line> {
    let keep = crate::hrpeaks::kept(mz, y, made);
    let key: Vec<i64> = keep.iter().map(|&i| key[i]).collect();
    let (mz, y) = &crate::hrpeaks::pick(mz, y, &keep);
    let joined = |i: usize| {
        made.own.is_none() && key[i] - key[i - 1] <= GAP
            || crate::hrpeaks::next_to(mz, i, 0.0, made)
    };
    let line = |t: crate::hrpeaks::Top| Line {
        mz: t.mz,
        y: t.y,
        span: (mz[t.span.0], mz[t.span.1]),
        under: 0.0,
    };
    crate::hrpeaks::tops(mz, y, made, joined)
        .into_iter()
        .map(line)
        .collect()
}

/// `"ions":[...]`: a row per line, with the charge and the monoisotopic ion where the isotopes show them.
fn rows(
    o: &mut Out,
    lines: &[Line],
    seen: &[Seen],
    (n, top, stream): (usize, f64, bool),
    rule: &Rule,
    dec: usize,
) {
    let mz: Vec<f64> = lines.iter().map(|l| l.mz).collect();
    let area: Vec<f64> = lines.iter().map(|l| l.y).collect();
    let g = group(
        &Peaks {
            mz: &mz,
            rt: &vec![0.0; mz.len()],
            area: &area,
        },
        rule,
    );
    o.raw(",\"ions\":[");
    for (i, (l, (hits, rsd, _))) in lines.iter().zip(seen).enumerate() {
        o.raw(if i > 0 { ",{\"mz\":" } else { "{\"mz\":" })
            .num(round(l.mz, dec));
        o.raw(",\"intensity\":")
            .num(rounded_or(l.y, if l.y < 10.0 { 4 } else { 1 }));
        if stream {
            o.raw(",\"background\":")
                .num(rounded_or(l.under, if l.under < 10.0 { 4 } else { 1 }));
        }
        o.raw(",\"rel\":").num(round(l.y / top * 100.0, 2));
        o.raw(",\"scans\":").int(i64::from(*hits));
        o.raw(",\"share\":")
            .num(round(f64::from(*hits) / n as f64 * 100.0, 1));
        o.raw(",\"rsd\":").opt(rsd.map(|r| round(r, 1)));
        let z = f64::from(g.charge[i]);
        o.raw(",\"charge\":").opt((z > 0.0).then_some(z));
        // the group carries the number (from 1) of its lightest peak
        let mono = (g.gid[i] > 0).then(|| mz[g.gid[i] as usize - 1]);
        o.raw(",\"mono_mz\":").opt(mono.map(|m| round(m, dec)));
        o.raw(",\"isotope\":")
            .opt(mono.map(|m| ((l.mz - m) * z / D_13C).round_ties_even()));
        o.raw("}");
    }
    o.raw("]");
}

#[cfg(test)]
#[path = "specions_tests.rs"]
mod tests;
