//! Removal for one explicitly selected analyte. No phase is inferred from a legacy dark time.
use std::collections::BTreeMap;
#[path = "photocatalysis_json.rs"]
mod report;
pub use report::report_json;

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Phase {
    Initial,
    Adsorption,
    Adsorbed,
    Light,
    ParallelDark,
    Blank,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Basis<'a> {
    Concentration(&'a str),
    RelativeSignal,
}

#[derive(Debug, Clone, Copy)]
pub struct Observation<'a> {
    pub id: &'a str,
    pub reactor: &'a str,
    pub phase: Phase,
    pub adsorption_min: Option<f64>,
    pub irradiation_min: Option<f64>,
    pub basis: Basis<'a>,
    pub measured: Option<f64>,
    pub reconstructed: bool,
    pub reinjection: bool,
}

/// Percentages refer to measured endpoints. Negative removal indicates an increase.
#[derive(Debug, PartialEq)]
pub struct Removal<'a> {
    pub baseline: &'a str,
    pub endpoint: &'a str,
    pub basis: Basis<'a>,
    pub percent: f64,
}

#[derive(Debug, Default, PartialEq)]
pub struct Report<'a> {
    pub apparent_adsorption: Option<Removal<'a>>,
    pub light_removal: Option<Removal<'a>>,
    pub total_removal: Option<Removal<'a>>,
}

fn removal<'a>(start: Observation<'a>, end: Observation<'a>) -> Option<Removal<'a>> {
    if start.basis != end.basis
        || matches!(start.basis, Basis::Concentration(u) if u.trim().is_empty())
    {
        return None;
    }
    let (a, b) = (start.measured?, end.measured?);
    let percent = (a - b) / a * 100.0;
    (a > 0.0 && b >= 0.0 && percent.is_finite()).then_some(Removal {
        baseline: start.id,
        endpoint: end.id,
        basis: start.basis,
        percent,
    })
}

fn eligible(r: &Observation<'_>) -> bool {
    !r.reinjection && !r.reconstructed && !r.reactor.trim().is_empty() && !r.id.trim().is_empty()
}

/// A concentration point on the irradiation clock. Preserve the source identifier even
/// when the end of adsorption was explicitly marked as the start of irradiation.
#[derive(Debug, PartialEq)]
pub struct LightPoint<'a> {
    pub id: &'a str,
    pub minutes: f64,
    pub concentration: f64,
    pub unit: &'a str,
}

/// Prepare a single reactor for physical fitting. A distinct light zero takes precedence
/// over a shared endpoint, even if the distinct measurement is unusable. Never substitute
/// an adsorption duration for irradiation time or select an ambiguous zero by row order.
pub fn irradiation_series<'a>(
    rows: &[Observation<'a>],
    reactor: &str,
) -> Option<Vec<LightPoint<'a>>> {
    let observations = rows
        .iter()
        .filter(|r| r.reactor == reactor && !r.reinjection);
    let separate = observations
        .clone()
        .any(|r| r.phase == Phase::Light && r.irradiation_min == Some(0.0));
    let mut points = Vec::new();
    let mut ids = std::collections::BTreeSet::new();
    for r in observations {
        let shared = !separate && r.phase == Phase::Adsorbed && r.irradiation_min == Some(0.0);
        if !shared && r.phase != Phase::Light {
            continue;
        }
        let minutes = r.irradiation_min?;
        let Basis::Concentration(unit) = r.basis else {
            return None;
        };
        let concentration = r.measured?;
        if !eligible(r)
            || !ids.insert(r.id)
            || unit.trim().is_empty()
            || !minutes.is_finite()
            || minutes < 0.0
            || !concentration.is_finite()
            || concentration < 0.0
        {
            return None;
        }
        points.push(LightPoint {
            id: r.id,
            minutes,
            concentration,
            unit,
        });
    }
    crate::sortc::slice_by(&mut points, |a, b| {
        a.minutes.total_cmp(&b.minutes).then(a.id.cmp(b.id))
    });
    let zero = points.first()?;
    if zero.minutes != 0.0
        || zero.concentration == 0.0
        || points.get(1)?.minutes == 0.0
        || points.iter().any(|p| p.unit != zero.unit)
    {
        return None;
    }
    Some(points)
}

/// Return one report per input row. Ambiguous baselines are never chosen by input order.
/// Missing light endpoints cannot turn dark-only loss into a light-phase result.
pub fn reports<'a>(rows: &[Observation<'a>]) -> Vec<Report<'a>> {
    let mut endpoints = BTreeMap::new();
    for &r in rows.iter().filter(|r| eligible(r)) {
        if matches!(r.phase, Phase::Initial | Phase::Adsorbed) {
            endpoints
                .entry((r.reactor, r.phase == Phase::Initial))
                .and_modify(|v| *v = None)
                .or_insert(Some(r));
        }
    }
    rows.iter()
        .map(|&r| {
            let mut report = Report::default();
            if !eligible(&r) {
                return report;
            }
            let initial = endpoints.get(&(r.reactor, true)).copied().flatten();
            let adsorbed = endpoints.get(&(r.reactor, false)).copied().flatten();
            match r.phase {
                Phase::Adsorbed if adsorbed.is_some() => {
                    report.apparent_adsorption = initial.and_then(|a| removal(a, r));
                }
                Phase::Light if r.irradiation_min.is_some_and(|t| t.is_finite() && t >= 0.0) => {
                    report.light_removal = adsorbed.and_then(|a| removal(a, r));
                    report.total_removal = initial.and_then(|a| removal(a, r));
                }
                _ => {}
            }
            report
        })
        .collect()
}

#[cfg(test)]
#[path = "photocatalysis_tests.rs"]
mod tests;
