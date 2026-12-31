//! The share of each transition, and how far it is from a reference: the labelled standard of the same run, or the runs of a pure standard.

use super::chance::TIMES;
use super::{median, GroupResult, IonFlag, Measured, Params, State};

/// The areas of each channel relative to their sum, the median over the runs of a standard. Empty where fewer than two transitions were found in them.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Shares(pub Vec<Vec<Vec<Option<f64>>>>);

fn found(m: &Option<Measured>) -> Option<f64> {
    m.as_ref()
        .filter(|m| m.state == State::Detected && m.area > 0.0)
        .map(|m| m.area)
}

/// The shares of one channel in one run, only with every transition of the list found: a missing one would raise all the others.
fn one_run(ions: &[Option<Measured>]) -> Option<Vec<Option<f64>>> {
    let areas: Vec<Option<f64>> = ions.iter().map(found).collect();
    let whole = ions
        .iter()
        .zip(&areas)
        .all(|(m, a)| m.is_some() == a.is_some());
    let sum: f64 = areas.iter().flatten().sum();
    let n = areas.iter().flatten().count();
    (whole && n > 1).then(|| areas.iter().map(|a| a.map(|a| a / sum)).collect())
}

impl Shares {
    /// From the results of the standard runs, all measured with one panel.
    pub fn of(runs: &[&[GroupResult]]) -> Shares {
        let Some(first) = runs.first() else {
            return Shares::default();
        };
        let channel = |g: usize, c: usize, ions: usize| -> Vec<Option<f64>> {
            let all: Vec<Vec<Option<f64>>> = (runs.iter())
                .filter_map(|r| one_run(&r.get(g)?.channels.get(c)?.ions))
                .collect();
            (0..ions)
                .map(|i| median(all.iter().filter_map(|v| *v.get(i)?).collect()))
                .collect()
        };
        let groups = first.iter().enumerate().map(|(g, r)| {
            (r.channels.iter().enumerate())
                .map(|(c, ch)| channel(g, c, ch.ions.len()))
                .collect()
        });
        Shares(groups.collect())
    }

    /// As a reference: the median over the runs of a pure standard, taken as exact.
    pub(super) fn get(&self, group: usize, channel: usize) -> Option<Reference> {
        let shares = self.0.get(group)?.get(channel)?;
        Some(shares.iter().map(|s| Some(((*s)?, 0.0))).collect())
    }
}

/// The areas of a reference and what chance gives to each, as a relative variance.
pub(super) type Reference = Vec<Option<(f64, f64)>>;

/// The areas found in a channel, as a reference for another.
pub(super) fn areas(ions: &[Option<Measured>]) -> Reference {
    (ions.iter())
        .map(|m| {
            let area = found(m)?;
            Some((area, m.as_ref()?.chance(area)))
        })
        .collect()
}

/// The scale between a channel and its reference: the median over the transitions found in both, which one interference among three or more does not
/// move; how many they are, and the relative variance of the median.
fn scale(ions: &[Option<Measured>], reference: &Reference) -> Option<(f64, usize, f64)> {
    let each: Vec<(f64, f64)> = (ions.iter().zip(reference))
        .filter_map(|(m, r)| {
            let (area, (whole, var)) = (found(m)?, (*r)?);
            Some((area / whole, m.as_ref()?.chance(area) + var))
        })
        .collect();
    let middle = median(each.iter().map(|x| x.0).collect())?;
    let weight: f64 = each.iter().map(|x| 1.0 / x.1.max(1e-12)).sum();
    Some((middle, each.len(), std::f64::consts::FRAC_PI_2 / weight))
}

/// Compares each transition with the reference. A flag needs a difference over the limit and over what the number of ions explains.
pub(super) fn judge(ions: &mut [Option<Measured>], reference: &Reference, p: &Params) {
    let Some((middle, n, var)) = scale(ions, reference) else {
        return;
    };
    // height over area is the same for every transition of one peak
    let tall = median(
        (ions.iter().flatten())
            .filter(|m| m.area > 0.0 && m.state == State::Detected)
            .map(|m| m.height / m.area)
            .collect(),
    );
    for (m, r) in ions.iter_mut().zip(reference) {
        let (Some(m), Some((whole, of_reference))) = (m, *r) else {
            continue;
        };
        let expected = whole * middle;
        let d = m.area / expected - 1.0;
        let sure = d.abs() > TIMES * (m.chance(expected) + of_reference + var).sqrt();
        if m.state == State::Detected && m.area > 0.0 && n > 1 {
            m.deviation = Some(d);
            if d.abs() > p.share_tol && sure {
                m.flags.push(match (n, d > 0.0) {
                    (2, _) => IonFlag::ShareUnclear,
                    (_, true) => IonFlag::ShareHigh,
                    (_, false) => IonFlag::ShareLow,
                });
            }
        } else if let (State::Low, Some(tall)) = (m.state, tall)
            && sure
            && expected * tall > 2.0 * p.min_sn * m.noise
        {
            m.flags.push(IonFlag::Missing);
        }
    }
}
