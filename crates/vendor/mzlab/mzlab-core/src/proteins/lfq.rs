//! How much of a protein each run has, from the areas of its peptides (the principle of MaxLFQ: Cox et al. 2014, 10.1074/mcp.M113.031591). Two runs are compared
//! by the ratios of the peptides both have, never by sums over different peptides. The median of the ratios of each pair of runs is one equation; the
//! least-squares answer of all of them is the profile. What is missing stays missing.

use mzlab_picchi::signal::{median_or, solve};

/// The areas of one peptide ion in every run.
pub type Areas = Vec<Option<f64>>;

/// The abundance of one protein in the runs.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Profile {
    /// The sum of the areas of the run, as measured; none without an area. It depends on which peptides were found there.
    pub sum: Vec<Option<f64>>,
    /// Comparable between the runs that have it; none where there is no area, or no peptide in common with the other runs.
    pub abundance: Vec<Option<f64>>,
    /// Peptide ions with an area in the run.
    pub ions: Vec<usize>,
}

/// A run is compared with another when they have this many peptide ions in common.
pub const COMMON: usize = 1;

fn good(v: Option<f64>) -> Option<f64> {
    v.filter(|v| v.is_finite() && *v > 0.0)
}

/// The median log ratio of each pair of runs `(a, b)`, `a < b`: how much more there is in `a`.
fn pairs(ions: &[Areas], runs: usize, factors: &[f64], common: usize) -> Vec<(usize, usize, f64)> {
    let logs: Vec<Vec<Option<f64>>> = ions
        .iter()
        .map(|i| {
            let at = |r: usize| good(i.get(r).copied().flatten());
            (0..runs)
                .map(|r| Some(libm::log(at(r)? * factors[r])))
                .collect()
        })
        .collect();
    let mut out = vec![];
    for a in 0..runs {
        for b in a + 1..runs {
            let ratios: Vec<f64> = logs.iter().filter_map(|l| Some(l[a]? - l[b]?)).collect();
            if ratios.len() >= common.max(1) {
                out.push((a, b, median_or(&ratios, 0.0)));
            }
        }
    }
    out
}

/// The runs in groups that the pairs join, each in order, the one with more runs first.
fn joined(pairs: &[(usize, usize, f64)], runs: usize) -> Vec<Vec<usize>> {
    let mut of: Vec<usize> = (0..runs).collect();
    for (a, b, _) in pairs {
        let (x, y) = (of[*a].min(of[*b]), of[*a].max(of[*b]));
        of.iter_mut().filter(|o| **o == y).for_each(|o| *o = x);
    }
    let mut out: Vec<Vec<usize>> = (0..runs)
        .map(|k| (0..runs).filter(|r| of[*r] == k).collect())
        .collect();
    out.retain(|g: &Vec<usize>| !g.is_empty());
    mzlab_picchi::sortc::slice_by_key(&mut out, |g| std::cmp::Reverse(g.len()));
    out
}

/// The logs of the runs in `of` that fit the pairs best, with mean zero.
fn fit(pairs: &[(usize, usize, f64)], of: &[usize]) -> Option<Vec<f64>> {
    let n = of.len();
    let place = |r: usize| of.iter().position(|o| *o == r);
    // the pairs say only differences: 1 everywhere asks for the answer whose sum is zero
    let (mut m, mut v) = (vec![1.0; n * n], vec![0.0; n]);
    for (a, b, ratio) in pairs {
        let (Some(a), Some(b)) = (place(*a), place(*b)) else {
            continue;
        };
        m[a * n + a] += 1.0;
        m[b * n + b] += 1.0;
        m[a * n + b] -= 1.0;
        m[b * n + a] -= 1.0;
        v[a] += ratio;
        v[b] -= ratio;
    }
    solve(m, v, n)
}

/// What the areas of each run are multiplied by so that most peptides do not change. It holds when less than half of them do. A run with nothing in common
/// with the others keeps 1.
pub fn factors(ions: &[Areas], runs: usize) -> Vec<f64> {
    let mut out = vec![1.0; runs];
    let pairs = pairs(ions, runs, &out, COMMON);
    let main = joined(&pairs, runs).into_iter().next().unwrap_or_default();
    if let Some(logs) = fit(&pairs, &main).filter(|_| main.len() > 1) {
        for (r, l) in main.iter().zip(logs) {
            out[*r] = libm::exp(-l);
        }
    }
    out
}

/// The sums alone, without a profile.
pub fn sums<'a>(ions: impl Iterator<Item = &'a Areas>, runs: usize) -> Profile {
    let mut p = Profile {
        sum: vec![None; runs],
        abundance: vec![None; runs],
        ions: vec![0; runs],
    };
    for i in ions {
        for (r, v) in i.iter().enumerate().take(runs) {
            if let Some(v) = good(*v) {
                p.sum[r] = Some(p.sum[r].unwrap_or(0.0) + v);
                p.ions[r] += 1;
            }
        }
    }
    p
}

/// The profile of a protein from the ions that are its own.
pub fn profile(ions: &[Areas], factors: &[f64], common: usize) -> Profile {
    let runs = factors.len();
    let mut p = sums(ions.iter(), runs);
    let level = |r: usize| p.sum[r].map_or(0.0, |s| s * factors[r]);
    let pairs = pairs(ions, runs, factors, common);
    let mut groups = joined(&pairs, runs);
    groups.retain(|g| p.ions[g[0]] > 0);
    // between groups of as many runs, the one with more signal
    let total = |g: &[usize]| g.iter().map(|r| level(*r)).sum::<f64>();
    let main = groups.iter().max_by(|a, b| {
        let by = a.len().cmp(&b.len());
        by.then(total(a).total_cmp(&total(b))).then(b.cmp(a))
    });
    let Some(main) = main else {
        return p;
    };
    let Some(logs) = fit(&pairs, main) else {
        return p;
    };
    let shape: Vec<f64> = logs.into_iter().map(libm::exp).collect();
    let scale = total(main) / shape.iter().sum::<f64>();
    let values: Vec<(usize, f64)> = main.iter().copied().zip(shape).collect();
    for (r, s) in values {
        p.abundance[r] = Some(s * scale);
    }
    p
}
