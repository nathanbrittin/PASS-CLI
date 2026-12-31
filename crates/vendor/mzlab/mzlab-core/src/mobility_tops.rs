//! The separate tops of a mobilogram: two ions of one m/z that the ramp takes apart. An end between two tops is where the signal between them is lowest.

use crate::error::{Error, Result};
use crate::mobility_axis::Axis;
use crate::routes::Query;

/// The smoothing of the mobilogram (one sigma, as a part of the mobility): a quarter of the width of a narrow ion, so two ions stay two and the noise of
/// single steps goes.
const SMOOTH: f64 = 0.003;
/// The scans a top must be seen in, or all of them when the window has fewer: a single scan is no ion.
const SCANS: usize = 3;
/// The points a top must have within three sigma, counted by their weight: a few high points of noise are no ion.
const POINTS: f64 = 8.0;

/// What makes a top separate.
pub(super) struct Tops {
    /// The signal between two tops is at most this part of the lower one.
    valley: f64,
    /// A top is at least this part of the highest.
    top: f64,
}

impl Tops {
    /// `valley` (0.3) and `top` (0.1), both from 0 to 1.
    pub fn of(q: &Query) -> Result<Tops> {
        let part = |name: &str, or: f64| {
            let v = q.num(name)?.unwrap_or(or);
            if v > 0.0 && v <= 1.0 {
                return Ok(v);
            }
            Err(Error::new("err.request.badValue")
                .with("name", name)
                .with("value", v))
        };
        Ok(Tops {
            valley: part("valley", 0.3)?,
            top: part("top", 0.1)?,
        })
    }

    /// The ends between the tops of `axis`, ascending; none for one top. `scans` holds the points (mobility, intensity) of each scan.
    pub fn ends(&self, axis: &Axis, scans: &[Vec<(f64, f64)>]) -> Vec<f64> {
        let y = smooth(&axis.mob, &axis.sums);
        let mut tops = self.tops(&y);
        loop {
            let ends: Vec<f64> = tops
                .windows(2)
                .filter_map(|w| axis.mob.get(lowest(&y, *w.first()?, *w.last()?)).copied())
                .collect();
            let at = |i: &usize| axis.mob.get(*i).copied().unwrap_or(0.0);
            let Some(weak) = tops.iter().position(|i| !is_ion(at(i), scans)) else {
                return ends;
            };
            tops.remove(weak);
        }
    }

    /// The steps of the separate tops of `y`, ascending.
    fn tops(&self, y: &[f64]) -> Vec<usize> {
        let at = |i: usize| y.get(i).copied().unwrap_or(0.0);
        let least = y.iter().copied().fold(0.0, f64::max) * self.top;
        let is_top = |i: &usize| {
            let before = i.checked_sub(1).map_or(0.0, at);
            at(*i) > before && at(*i) >= at(i + 1) && at(*i) >= least
        };
        let mut tops: Vec<usize> = (0..y.len()).filter(is_top).collect();
        // the pair with the shallowest valley first: its lower top is a shoulder of the other
        loop {
            let mut worst: Option<(f64, usize)> = None;
            for (k, w) in tops.windows(2).enumerate() {
                let &[a, b] = w else { continue };
                let depth = at(lowest(y, a, b)) / at(a).min(at(b));
                if depth > self.valley && worst.is_none_or(|x| depth > x.0) {
                    worst = Some((depth, if at(a) < at(b) { k } else { k + 1 }));
                }
            }
            let Some((_, k)) = worst else { return tops };
            tops.remove(k);
        }
    }
}

/// Whether the points near the top at `mob` are those of an ion: in enough scans, and enough of them.
fn is_ion(mob: f64, scans: &[Vec<(f64, f64)>]) -> bool {
    let (mut seen, mut sum, mut squares) = (0, 0.0, 0.0);
    for s in scans {
        let near = s.iter().filter(|p| (p.0 - mob).abs() <= 3.0 * SMOOTH * mob);
        let before = sum;
        for (_, y) in near {
            sum += y;
            squares += y * y;
        }
        seen += usize::from(sum > before);
    }
    seen >= SCANS.min(scans.len()) && sum * sum >= POINTS * squares
}

/// The step with the lowest signal between the tops `a` and `b`, the middle one of a flat valley.
fn lowest(y: &[f64], a: usize, b: usize) -> usize {
    let part = y.get(a..=b).unwrap_or(&[]);
    let low = part.iter().copied().fold(f64::INFINITY, f64::min);
    let first = part.iter().position(|v| *v <= low).unwrap_or(0);
    let last = part.iter().rposition(|v| *v <= low).unwrap_or(first);
    a + (first + last) / 2
}

/// `y` with a Gaussian of `SMOOTH` times the mobility.
fn smooth(mob: &[f64], y: &[f64]) -> Vec<f64> {
    let mut from = 0;
    let one = |m: &f64| {
        let sigma = (m * SMOOTH).max(f64::MIN_POSITIVE);
        while mob.get(from).is_some_and(|x| *x < m - 3.0 * sigma) {
            from += 1;
        }
        let (mut sum, mut weight) = (0.0, 0.0);
        for (x, v) in mob.iter().zip(y).skip(from) {
            let d = (x - m) / sigma;
            if d > 3.0 {
                break;
            }
            let w = libm::exp(-0.5 * d * d);
            sum += w * v;
            weight += w;
        }
        sum / weight
    };
    mob.iter().map(one).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    const HOW: Tops = Tops {
        valley: 0.3,
        top: 0.1,
    };

    /// A ramp of 0.001 with one Gaussian (sigma 0.006) per `(mobility, height)`.
    fn axis(ions: &[(f64, f64)]) -> Axis {
        let mob: Vec<f64> = (0..400).map(|i| 0.8 + 0.001 * f64::from(i)).collect();
        let ion = |m: f64, (at, h): &(f64, f64)| h * libm::exp(-0.5 * ((m - at) / 0.006).powi(2));
        let all = |m: &f64| ions.iter().map(|i| ion(*m, i)).sum();
        Axis {
            sums: mob.iter().map(all).collect(),
            mob,
            steps: 1,
        }
    }

    fn ends(ions: &[(f64, f64)]) -> Vec<f64> {
        let a = axis(ions);
        let scan: Vec<(f64, f64)> = a.mob.iter().copied().zip(a.sums.iter().copied()).collect();
        HOW.ends(&a, &[scan.clone(), scan.clone(), scan])
    }

    #[test]
    fn two_ions_apart_have_one_end_between_them() {
        let e = ends(&[(0.9, 1000.0), (0.95, 400.0)]);
        assert_eq!(e.len(), 1);
        assert!(e.iter().all(|x| *x > 0.915 && *x < 0.94), "{e:?}");
        assert_eq!(ends(&[(0.9, 900.0), (0.95, 400.0), (1.05, 700.0)]).len(), 2);
    }

    #[test]
    fn a_shoulder_a_small_top_and_one_ion_are_not_split() {
        for ions in [
            &[(0.9, 1000.0)][..],
            &[(0.9, 1000.0), (0.912, 700.0)],
            &[(0.9, 1000.0), (0.95, 50.0)],
        ] {
            assert_eq!(ends(ions), Vec::<f64>::new(), "{ions:?}");
        }
        assert!(HOW.ends(&axis(&[]), &[]).is_empty());
    }

    #[test]
    fn a_top_of_one_scan_or_of_a_few_points_is_no_ion() {
        let a = axis(&[(0.9, 1000.0), (0.95, 400.0)]);
        let both: Vec<(f64, f64)> = a.mob.iter().copied().zip(a.sums.iter().copied()).collect();
        let mut first = both.clone();
        first.retain(|p| p.0 < 0.925);
        let one = [both.clone(), first.clone(), first];
        assert!(HOW.ends(&a, &one).is_empty());
        let spikes = vec![(0.9, 1000.0), (0.95, 400.0)];
        assert!(HOW
            .ends(&a, &[spikes.clone(), spikes.clone(), spikes])
            .is_empty());
        assert_eq!(HOW.ends(&a, &[both.clone(), both.clone(), both]).len(), 1);
    }
}
