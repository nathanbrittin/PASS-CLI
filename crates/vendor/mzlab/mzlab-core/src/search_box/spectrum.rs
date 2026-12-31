//! «Is this m/z in the spectrum on screen?» (`search/1` with `spectrum`): the page sends the peaks of the open spectrum panel (`{mz, y}`); a typed
//! m/z, a number or a formula ion then also gets one row: the nearest peak within the window (ppm at high resolution, Da otherwise), its error and its
//! share of the base peak, or «not in this spectrum». A peak is a local maximum, so profile data work as centroids do.

use super::jn;
use super::row::{fixed, signed};
use super::{Answer, Req, Row};

/// The peaks of the open spectrum: the local maxima above zero (a plateau counts for each of its points), `(m/z, intensity)`; the base peak is the highest.
fn peaks(mz: &[f64], y: &[f64]) -> Vec<(f64, f64)> {
    let n = mz.len().min(y.len());
    (0..n)
        .filter(|&i| y[i] > 0.0 && (i == 0 || y[i] >= y[i - 1]) && (i + 1 == n || y[i] >= y[i + 1]))
        .map(|i| (mz[i], y[i]))
        .collect()
}

/// The row of a spectrum for this m/z, or none when the page sent no spectrum or it has no peak.
pub(super) fn rows(q: &Req, x: f64, hr: bool, out: &mut Answer) {
    let Some((mz, y)) = q.spectrum.as_ref() else {
        return;
    };
    let pk = peaks(mz, y);
    let Some(base) = pk.iter().map(|p| p.1).reduce(f64::max) else {
        return;
    };
    let win = if hr { x * q.tol.ppm * 1e-6 } else { q.tol.da };
    let near = pk
        .iter()
        .filter(|p| (p.0 - x).abs() <= win)
        .min_by(|a, b| (a.0 - x).abs().total_cmp(&(b.0 - x).abs()));
    let row = match near {
        Some(&(m, h)) => {
            let args = format!("{{\"mz\":{}}}", jn(m));
            Row::new("where", "pal.inspec.found")
                .v("mz", &fixed(m, if hr { 4 } else { 1 }))
                .v("ppm", &signed((m - x) / x * 1e6, 1))
                .v("pct", &fixed(h / base * 100.0, 0))
                .act("", "peak", &args)
        }
        None => Row::new("where", "pal.inspec.none").act("", "peak", "{}"),
    };
    out.groups.push(("inspec", "pal.res.inspec", vec![row]));
}
