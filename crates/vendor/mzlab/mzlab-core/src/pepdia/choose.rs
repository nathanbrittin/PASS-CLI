//! The fragments a run shows for a peptide, where no library says them.

use super::assay::Ion;
use super::candidates::{correlation, smooth, Place, Scale};
use super::library::{LEAST, MOST};

/// Steps from a scan to the apex of its peak.
const CLIMB: usize = 6;

/// The fragments of a peptide at the apex of its peak.
pub(super) struct Chosen {
    /// The best first.
    pub ions: Vec<Ion>,
    pub turn: usize,
    /// How many of all the ions follow the reference one well.
    pub follow: usize,
}

/// `pick` again from the apex it finds, until the apex stays: a scan that shows the ions can be on the side of the peak.
pub(super) fn climb(place: &Place, s: &Scale, all: &[Ion], mut turn: usize) -> Option<Chosen> {
    let mut last = None;
    for _ in 0..CLIMB {
        let next = pick(place, s, all, turn)?;
        let there = next.turn;
        last = Some(next);
        if there == turn {
            break;
        }
        turn = there;
    }
    last
}

/// The ions that follow each other around `turn`.
fn pick(place: &Place, s: &Scale, all: &[Ion], turn: usize) -> Option<Chosen> {
    let half = s.half;
    let slack = 2;
    if turn < half + slack || turn + half + slack >= place.rt.len() {
        return None;
    }
    let turns = (turn - half - slack, turn + half + slack + 1);
    let mut raw = vec![0.0f32; turns.1 - turns.0];
    let mut lines: Vec<(usize, Vec<f32>)> = vec![];
    for (k, i) in all.iter().enumerate() {
        let mz = i.mz * (1.0 + s.fragment.1 * 1e-6);
        place
            .peaks
            .trace(mz, mz * s.fragment.0 * 1e-6, turns, &mut raw);
        if raw[half + slack - 1..=half + slack + 1]
            .iter()
            .any(|y| *y > 0.0)
        {
            let mut t = vec![];
            smooth(&raw, &mut t);
            lines.push((k, t));
        }
    }
    if lines.len() < LEAST {
        return None;
    }
    // the reference among the tallest ones
    let mid = half + slack;
    let mut tall: Vec<usize> = (0..lines.len()).collect();
    crate::sortc::by(&mut tall, |a, b| {
        lines[*b].1[mid].total_cmp(&lines[*a].1[mid]).then(a.cmp(b))
    });
    tall.truncate(8);
    let mut best = (0.0, tall[0]);
    for a in &tall {
        let sum: f64 = (tall.iter().filter(|b| *b != a))
            .map(|b| correlation(&lines[*a].1, &lines[*b].1).max(0.0))
            .sum();
        if sum > best.0 {
            best = (sum, *a);
        }
    }
    let guide = &lines[best.1].1;
    let at = (half..=half + 2 * slack).fold(half, |b, t| if guide[t] > guide[b] { t } else { b });
    let around = at - half..at + half + 1;
    let mut ranked: Vec<(f64, usize, f32)> = (lines.iter())
        .map(|(k, t)| {
            let c = correlation(&guide[around.clone()], &t[around.clone()]).max(0.0);
            (c * f64::from(t[at]).sqrt(), *k, t[at])
        })
        .collect();
    let met = (lines.iter())
        .filter(|(_, t)| correlation(&guide[around.clone()], &t[around.clone()]) > 0.8)
        .count();
    crate::sortc::by(&mut ranked, |a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
    ranked.retain(|r| r.0 > 0.0);
    ranked.truncate(MOST);
    if ranked.len() < LEAST {
        return None;
    }
    let top = ranked.iter().fold(0.0f32, |m, r| m.max(r.2));
    let chosen = ranked
        .iter()
        .map(|r| Ion {
            share: r.2 / top,
            ..all[r.1]
        })
        .collect();
    Some(Chosen {
        ions: chosen,
        turn: turns.0 + at,
        follow: met,
    })
}
