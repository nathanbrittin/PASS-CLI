//! What the first look says of a run: the errors of its m/z, the width of its peaks and the times of the library.

use super::assay::Assay;
use super::calibrate::{errors, Curve};
use super::candidates::{Asked, Place, Scale, Work};
use super::ground::{Ground, Pair, HALF};
use super::judge::judge;
use super::run::Report;
use crate::error::Result;
use crate::idxread::ReadAt;
use crate::routes::Routes;

/// Fewer sure precursors than this do not tell what a run is like.
const ENOUGH: usize = 60;

/// Errors of the fragments and of the precursors, ppm, and widths of the peaks, turns.
#[derive(Default)]
struct Seen {
    own: Vec<f64>,
    survey: Vec<f64>,
    wide: Vec<f64>,
}

impl Seen {
    fn add(&mut self, place: &Place, assay: &Assay, turn: usize, s: &Scale, work: &mut Work) {
        let ppm = |m: f64, mz: f64| (m - mz) / mz * 1e6;
        for ion in &assay.ions {
            let m = (place.peaks).found(ion.mz, ion.mz * s.fragment.0 * 1e-6, turn);
            self.own.extend(m.map(|m| ppm(m, ion.mz)));
        }
        if let Some((peaks, near)) = place.survey {
            let t = assay.mz * s.survey.0 * 1e-6;
            let m = peaks.found(assay.mz, t, near[turn] as usize);
            self.survey.extend(m.map(|m| ppm(m, assay.mz)));
        }
        let asked = Asked {
            assay,
            decoy: false,
            rt: None,
        };
        let rt = place.rt;
        let each = (rt[rt.len() - 1] - rt[0]) / (rt.len() - 1) as f64;
        self.wide
            .push(place.measure(&asked, s, turn, work).width / each);
    }
}

/// The scale of the run and the times of the library in it. With too few sure precursors `start` stays.
pub(super) fn known<R: ReadAt>(
    r: &mut Routes<R>,
    g: &Ground,
    assays: &[Assay],
    first: &[Pair],
    start: Scale,
    out: &mut Report,
) -> Result<(Scale, Option<Curve>)> {
    let (won, _) = judge(first);
    let sure: Vec<_> = won.iter().filter(|w| !w.decoy && w.q <= 0.01).collect();
    out.notes.insert("n_probe", first.len() as f64);
    out.notes.insert("n_sure", sure.len() as f64);
    if sure.len() < ENOUGH {
        return Ok((start, None));
    }
    let mut by: Vec<Vec<(usize, usize)>> = vec![vec![]; g.layout.windows.len()];
    let mut points = vec![];
    for s in &sure {
        let (a, turn) = (&assays[s.assay], s.candidate.turn as usize);
        let w = g.window_of(a);
        by[w].push((s.assay, turn));
        if let Some(t) = a.rt {
            points.push((t, g.layout.windows[w].rt[turn]));
        }
    }
    let wanted = |w: usize| !by[w].is_empty();
    let seen = g.windows(r, wanted, &mut |_| true, |w, place| {
        let (mut seen, mut work) = (Seen::default(), Work::default());
        for (a, turn) in &by[w] {
            seen.add(place, &assays[*a], *turn, &start, &mut work);
        }
        seen
    })?;
    let mut all = Seen::default();
    for (_, s) in seen {
        all.own.extend(s.own);
        all.survey.extend(s.survey);
        all.wide.extend(s.wide);
    }
    let mut s = start;
    s.fragment = errors(&all.own, (3.0, start.fragment.0));
    s.survey = errors(&all.survey, (3.0, start.survey.0));
    let width = mzlab_picchi::signal::median_or(&all.wide, HALF as f64);
    s.half = (width.round() as usize).clamp(3, 12);
    let curve = Curve::of(&points);
    if let Some(c) = &curve {
        (s.window, s.spread) = (c.window, c.spread);
    }
    out.notes.extend([
        ("fragment_ppm", s.fragment.0),
        ("fragment_shift", s.fragment.1),
        ("survey_ppm", s.survey.0),
        ("survey_shift", s.survey.1),
        ("width_turns", width),
        ("rt_window", s.window),
        ("rt_spread", s.spread),
    ]);
    Ok((s, curve))
}
