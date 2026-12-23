//! Collapsing repeat scans of one ion: data-dependent acquisition fragments the
//! same precursor several times, and those scans only repeat one another.

use crate::similarity::{weigh, within, Scorer, Scratch};
use crate::{LevelParams, Metric, MetricKind, SpectrumSet, Tolerance};

/// Smallest cosine score between a repeat and its representative.
pub const MIN_COSINE: f32 = 0.9;

/// The spectra of one level grouped by ion. Every index is a position in the
/// set that was given to [`merge_repeats`].
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Repeats {
    /// The spectrum of highest TIC of each group, ascending.
    pub representatives: Vec<u32>,
    /// The members of group `k` are `members[offsets[k]..offsets[k + 1]]`.
    pub offsets: Vec<u32>,
    /// Ascending within each group; the representative is one of them.
    pub members: Vec<u32>,
}

/// Group each spectrum with the most intense one (by TIC, ties by position)
/// that it repeats: same polarity and charge, precursor m/z within
/// `precursor_tolerance`, at most `rt_window` minutes apart and a cosine score
/// of at least [`MIN_COSINE`] under the tolerance and weighting of `level`.
/// Spectra without peaks or without a precursor stay on their own.
pub fn merge_repeats(
    set: &SpectrumSet,
    level: &LevelParams,
    precursor_tolerance: Tolerance,
    rt_window: f32,
) -> Repeats {
    let n = set.len();
    let cosine = Metric {
        kind: MetricKind::Cosine,
        modified: false,
    };
    let weighted = weigh(set, cosine, level);
    let scorer = Scorer {
        metric: cosine,
        tolerance: level.tolerance,
    };
    let mergeable = |i: u32| set.meta[i as usize].precursor_mz > 0.0 && !set.range(i as usize).is_empty();
    let precursor = |i: u32| set.meta[i as usize].precursor_mz;

    let mut by_precursor: Vec<u32> = (0..n as u32).filter(|&i| mergeable(i)).collect();
    by_precursor.sort_unstable_by(|&a, &b| precursor(a).total_cmp(&precursor(b)));
    let mut by_tic: Vec<u32> = (0..n as u32).collect();
    by_tic.sort_unstable_by(|&a, &b| {
        set.meta[b as usize]
            .tic
            .total_cmp(&set.meta[a as usize].tic)
            .then(a.cmp(&b))
    });

    const UNASSIGNED: u32 = u32::MAX;
    let mut representative = vec![UNASSIGNED; n];
    let mut scratch = Scratch::default();
    for &r in &by_tic {
        if representative[r as usize] != UNASSIGNED {
            continue;
        }
        representative[r as usize] = r;
        if !mergeable(r) {
            continue;
        }
        let own = set.meta[r as usize];
        // Generous bounds: `within` applies the exact test.
        let margin = 2.0 * precursor_tolerance.at(own.precursor_mz) + own.precursor_mz * f32::EPSILON;
        let start = by_precursor.partition_point(|&i| precursor(i) < own.precursor_mz - margin);
        for &j in by_precursor[start..]
            .iter()
            .take_while(|&&i| precursor(i) <= own.precursor_mz + margin)
        {
            let other = set.meta[j as usize];
            if representative[j as usize] == UNASSIGNED
                && other.polarity == own.polarity
                && other.charge == own.charge
                && (other.rt_s - own.rt_s).abs() <= rt_window * 60.0
                && within(own.precursor_mz, other.precursor_mz, precursor_tolerance)
                && scorer
                    .score(&weighted, r as usize, &weighted, j as usize, &mut scratch)
                    .value
                    >= MIN_COSINE
            {
                representative[j as usize] = r;
            }
        }
    }

    let representatives: Vec<u32> = (0..n as u32).filter(|&i| representative[i as usize] == i).collect();
    // Sorting by representative lines the groups up in the order of `representatives`.
    let mut members: Vec<u32> = (0..n as u32).collect();
    members.sort_by_key(|&i| representative[i as usize]);
    let mut offsets = Vec::with_capacity(representatives.len() + 1);
    let mut end = 0;
    offsets.push(end);
    for group in members.chunk_by(|&a, &b| representative[a as usize] == representative[b as usize]) {
        end += group.len() as u32;
        offsets.push(end);
    }
    Repeats {
        representatives,
        offsets,
        members,
    }
}
