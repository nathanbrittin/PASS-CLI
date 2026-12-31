//! `raw ms2 xic` (`rawms2`): the trace of each product inside the scans of one precursor, judged by the `raw xic` judge, with its correlation to the MS1
//! trace of the precursor (or of the ion the question names, for a DIA window) and, with `points=1`, the points the page draws.

use crate::error::Result;
use crate::idxcycle::{cycles_of, join_points, joined_scans};
use crate::idxread::ReadAt;
use crate::json::{round, Out};
use crate::rawms2::{members_head, Ask};
use crate::rawms2_spec::{match_json, pick};
use crate::rawscan::ScanOut;
use crate::routes::Routes;

/// Pearson's r of two equal-length series; `None` under 3 points or for a flat series.
fn pearson(x: &[f64], y: &[f64]) -> Option<f64> {
    let n = x.len() as f64;
    if x.len() < 3 {
        return None;
    }
    let (mx, my) = (x.iter().sum::<f64>() / n, y.iter().sum::<f64>() / n);
    let (mut sxy, mut sxx, mut syy) = (0.0, 0.0, 0.0);
    for (a, b) in x.iter().zip(y) {
        sxy += (a - mx) * (b - my);
        sxx += (a - mx) * (a - mx);
        syy += (b - my) * (b - my);
    }
    (sxx > 0.0 && syy > 0.0).then(|| sxy / (sxx * syy).sqrt())
}

/// `y` of the trace (`t`, `y`) at `at` by straight lines, `None` outside its first and last point.
fn interp(t: &[f64], y: &[f64], at: f64) -> Option<f64> {
    let k = t.partition_point(|&x| x < at);
    if k < t.len() && t[k] == at {
        return Some(y[k]);
    }
    if k == 0 || k >= t.len() {
        return None;
    }
    let f = (at - t[k - 1]) / (t[k] - t[k - 1]);
    Some(y[k - 1] + f * (y[k] - y[k - 1]))
}

/// The members of an `xic` answer after the head and the match: the product window, the quantum and the thresholds of the judge.
fn xic_members(o: &mut Out, x: &crate::rawxic::Ask, qjson: &str) {
    o.raw(",\"da\":").num(x.da);
    crate::rawxic_json::window_json(o, x);
    o.raw(",\"ion_quantum\":").raw(qjson);
    let t = &x.t;
    o.raw(",\"thresholds\":{\"min_sn\":")
        .num(t.min_sn)
        .raw(",\"min_points\":")
        .int(t.min_points as i64)
        .raw(",\"alpha\":")
        .num(t.alpha)
        .raw(",\"side_min\":")
        .num(t.side_min)
        .raw(",\"gap_min\":")
        .num(t.gap_min)
        .raw("}");
}

/// The correlation of a product's points inside `(a, b)` with the MS1 trace interpolated at their times, and how many points it used.
fn to_precursor(
    rt: &[f64],
    y: &[f64],
    (a, b): (f64, f64),
    ms1: Option<&(Vec<f64>, Vec<f64>)>,
) -> String {
    let (mut u, mut v) = (Vec::new(), Vec::new());
    if let Some((t1, y1)) = ms1 {
        for (i, &t) in rt.iter().enumerate().filter(|&(_, &t)| t >= a && t <= b) {
            if let Some(w) = interp(t1, y1, t) {
                u.push(y[i]);
                v.push(w);
            }
        }
    }
    let mut o = Out::default();
    o.raw(",\"r_to_precursor\":")
        .opt(pearson(&u, &v).map(|r| round(r, 3)))
        .raw(",\"r_points\":")
        .int(u.len() as i64)
        .raw("}");
    o.0
}

/// The points inside the window `(a, b)`: the times of the product-ion scans, the intensities of each product in the order asked, the MS1 trace.
fn points_json(
    o: &mut Out,
    (a, b): (f64, f64),
    rt: &[f64],
    ys: &[Vec<f64>],
    ms1: Option<&(Vec<f64>, Vec<f64>)>,
) {
    let first = rt.partition_point(|&t| t < a);
    let end = rt.partition_point(|&t| t <= b).max(first);
    let tenth = crate::smallint::rounded;
    o.raw(",\"points\":{\"rt\":")
        .floats(rt.get(first..end).unwrap_or(&[]))
        .raw(",\"y\":[");
    for (k, y) in ys.iter().enumerate() {
        o.raw(if k > 0 { "," } else { "" })
            .floats(&tenth(y.get(first..end).unwrap_or(&[])));
    }
    o.raw("],\"ms1\":");
    match ms1 {
        Some((t, y)) => o
            .raw("{\"rt\":")
            .floats(t)
            .raw(",\"y\":")
            .floats(&tenth(y))
            .raw("}"),
        None => o.raw("null"),
    };
    o.raw("}");
}

impl<R: ReadAt> Routes<R> {
    /// Whether a scan of `pos` (section `si`) has a DIA window.
    pub(crate) fn wide(&mut self, si: usize, pos: &[usize]) -> Result<bool> {
        let (ar, scans) = self.idx.arrays_scans(si)?;
        Ok(pos.iter().any(|&j| {
            let s = scans.get(ar.scan_ids[j] as usize);
            s.is_some_and(|s| s.wide_window().is_some())
        }))
    }

    /// The traces of the scans `pos` with one point for each cycle of FAIMS voltages, as an MS1 trace has it, and the voltages each point adds up: a
    /// precursor measured at two voltages in turn gives a saw otherwise.
    fn per_cycle(
        &mut self,
        si: usize,
        pos: &[usize],
        rt: Vec<f64>,
        ys: Vec<Vec<f64>>,
    ) -> Result<(Vec<f64>, Vec<Vec<f64>>, String)> {
        let (ar, scans) = self.idx.arrays_scans(si)?;
        let of: Vec<(&str, i8)> = (pos.iter())
            .map(|&j| &scans[ar.scan_ids[j] as usize])
            .map(|s| (s.filter.as_str(), s.polarity))
            .collect();
        let Some(c) = cycles_of(crate::rawms2::LEVEL, &of) else {
            return Ok((rt, ys, String::new()));
        };
        let rt = join_points(&c, &rt, true);
        Ok((
            rt.iter().map(|&t| round(t, 4)).collect(),
            ys.iter().map(|y| join_points(&c, y, false)).collect(),
            joined_scans(of.iter().map(|s| s.0)),
        ))
    }

    pub(crate) fn ms2_xic(&mut self, ask: &Ask) -> Result<ScanOut> {
        let x = ask
            .xic
            .as_ref()
            .ok_or_else(|| crate::rawms2::bad("product", ""))?;
        let x = &x.for_analyzer(self.level_analyzer(crate::rawms2::LEVEL)?);
        let p = ask.precursor.unwrap_or(f64::NAN);
        let g = self.ms2_groups(ask, None)?;
        let grp = pick(&g, p)?;
        let counting = self.ms2_counting()?;
        let q = counting.q;
        // the weights of the scans of this precursor
        let weights: Option<Vec<f64>> =
            (counting.weights.as_ref()).map(|w| grp.pos.iter().map(|&j| w[j]).collect());
        let si = g.si.unwrap_or(0);
        let rt: Vec<f64> = {
            let ar = self.idx.arrays(si)?;
            grp.pos.iter().map(|&j| round(ar.rt[j], 4)).collect()
        };
        let ys = self.traces(si, &grp.pos, &x.windows(0.0))?;
        let (rt, ys, added) = self.per_cycle(si, &grp.pos, rt, ys)?;
        // the centre of a DIA window is no ion: only the ion the question names has an MS1 trace to compare with
        let ion = match ask.mz {
            Some(m) => Some(m),
            None => (!self.wide(si, &grp.pos)?).then_some(grp.mz),
        };
        let ms1 = match ion {
            Some(m) => {
                let half = self.survey_half(x, m)?;
                self.ms1_trace(m, half, x.rt)?
            }
            None => None,
        };
        let dt_s = crate::rawxic_judge::step_seconds(&rt);
        let (mut rows, mut peaks, mut traces) = (Vec::with_capacity(x.mz.len()), 0, 0);
        for (k, &m) in x.mz.iter().enumerate() {
            let y = crate::smallint::rounded(&ys[k]);
            let j = crate::rawxic_judge::judge_filled(&rt, &y, x.rt, (q, weights.as_deref()), &x.t);
            peaks += usize::from(j.verdict == "peak");
            traces += usize::from(j.verdict == "trace");
            let mut row =
                crate::rawxic_json::row_json(m, x.half(k), x.rt, &j, (dt_s, q), false, &x.t.gates);
            row.pop();
            rows.push(row + &to_precursor(&rt, &y, x.rt, ms1.as_ref()));
        }
        let n_win = rt.iter().filter(|&&t| t >= x.rt.0 && t <= x.rt.1).count();
        let mut m = Out::default();
        m.raw(&members_head(ask, &g));
        match_json(&mut m, p, grp);
        m.raw(&added);
        xic_members(&mut m, x, &counting.json);
        m.raw(",\"ion\":").opt(ion.map(|v| round(v, 4)));
        if ask.points {
            points_json(&mut m, x.rt, &rt, &ys, ms1.as_ref());
        }
        let mut s = Out::default();
        s.raw("{\"n_scans\":")
            .int(n_win as i64)
            .raw(",\"n_ms1_scans\":");
        match &ms1 {
            Some((t1, _)) => s.int(t1.len() as i64),
            None => s.raw("null"),
        };
        s.raw(",\"n_products\":").int(x.mz.len() as i64);
        s.raw(",\"products_with_peak\":").int(peaks as i64);
        s.raw(",\"products_with_trace\":")
            .int(traces as i64)
            .raw("}");
        Ok(ScanOut {
            members: m.0,
            summary: s.0,
            n_bins: rows.len(),
            rows,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::{interp, pearson};

    #[test]
    fn pearson_and_interp_on_hand_numbers() {
        assert_eq!(
            pearson(&[1.0, 2.0, 3.0], &[2.0, 4.0, 6.0]).map(|r| (r * 1e9).round()),
            Some(1e9)
        );
        assert_eq!(pearson(&[1.0, 2.0], &[1.0, 2.0]), None);
        assert_eq!(pearson(&[1.0, 1.0, 1.0], &[1.0, 2.0, 3.0]), None);
        assert_eq!(interp(&[0.0, 1.0], &[0.0, 10.0], 0.25), Some(2.5));
        assert_eq!(interp(&[0.0, 1.0], &[0.0, 10.0], 1.0), Some(10.0));
        assert_eq!(interp(&[0.0, 1.0], &[0.0, 10.0], 1.5), None);
    }
}
