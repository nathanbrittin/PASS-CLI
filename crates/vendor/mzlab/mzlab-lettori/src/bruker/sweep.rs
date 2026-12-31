//! diaPASEF with a moving quadrupole (synchro-PASEF): the isolation window shifts by a little at every mobility scan, so each scan is a window of its own
//! and a frame is hundreds of MS2 spectra of a few points. Here the neighbours are joined, for a caller that works window by window (docs/agenti/bruker.md). The spectra must have their `names`.

use super::spectra::Desc;
use super::tables::Window;

/// Two windows of a frame are steps of one movement when the centre moves by at most this share of the width; the windows of a plain diaPASEF method,
/// overlapping ones included, are farther apart.
const STEP: f64 = 0.25;
/// The centres joined in one spectrum, with the step to the next, span at most this share of the width: an ion nearer to the middle of the joined window
/// than to the middle of the next one was then inside every window joined.
const SPAN: f64 = 0.5;

/// The window of `d` when it is one of a diaPASEF frame.
fn window(d: &Desc) -> Option<Window> {
    d.iso.filter(|_| d.id().contains(" window="))
}

/// Joins in `desc` the consecutive windows of one frame whose centre moves. Gives the number of spectra before and after; `None` when no window moves, and
/// `desc` is then as it was.
pub fn join(desc: &mut Vec<Desc>) -> Option<(usize, usize)> {
    let before = desc.len();
    let mut out: Vec<Desc> = Vec::new();
    let mut from = 0;
    while from < desc.len() {
        let mut to = from + 1;
        while to < desc.len() && follows(&desc[from], &desc[to - 1], &desc[to]) {
            to += 1;
        }
        out.push(match to - from {
            1 => desc[from].clone(),
            _ => joined(&desc[from..to]),
        });
        from = to;
    }
    if out.len() == before {
        return None;
    }
    *desc = out;
    Some((before, desc.len()))
}

/// Whether `next` goes on the movement of `last` in the group that `first` opens.
fn follows(first: &Desc, last: &Desc, next: &Desc) -> bool {
    let (Some(a), Some(b), Some(c)) = (window(first), window(last), window(next)) else {
        return false;
    };
    next.frame == first.frame
        && b.scan.1 == c.scan.0
        && b.width == c.width
        && (c.mz - b.mz).abs() <= STEP * c.width
        && (c.mz - a.mz).abs() + (c.mz - b.mz).abs() <= SPAN * c.width
}

/// The windows `d` of one frame as one spectrum: their scans, the m/z from the lowest to the highest edge, the mean collision energy over the scans.
fn joined(d: &[Desc]) -> Desc {
    let own: Vec<Window> = d.iter().filter_map(window).collect();
    let edge = |w: &Window, side: f64| w.mz + side * w.width / 2.0;
    let lo = own.iter().map(|w| edge(w, -1.0)).fold(f64::MAX, f64::min);
    let hi = own.iter().map(|w| edge(w, 1.0)).fold(f64::MIN, f64::max);
    let scans = |w: &Window| f64::from(w.scan.1.saturating_sub(w.scan.0));
    let total: f64 = own.iter().map(scans).sum();
    let ce: f64 = own.iter().map(|w| w.ce * scans(w)).sum();
    let w = Window {
        scan: (own[0].scan.0, own[own.len() - 1].scan.1),
        mz: (lo + hi) / 2.0,
        width: hi - lo,
        ce: if total > 0.0 { ce / total } else { own[0].ce },
    };
    let last = d[d.len() - 1].id().rsplit('=').next().unwrap_or_default();
    Desc {
        scan: vec![w.scan],
        names: Some(Box::new((
            format!("{}-{last}", d[0].id()),
            format!("TOF diaPASEF MS2 {:.4}@{:.2}", w.mz, w.ce),
        ))),
        iso: Some(w),
        mz_prec: Some(w.mz),
        ..d[0].clone()
    }
}

#[cfg(test)]
#[path = "sweep_tests.rs"]
mod tests;
