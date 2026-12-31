//! The proteins a list of peptides proves. Proteins with the same peptides are one group; a protein whose peptides are all in the groups kept is not
//! proved, and is listed beside them. The smallest list of groups that explains every peptide is kept (parsimony). Targets and decoys are read apart, with the
//! same rules, so the errors of the rules are in the error rate too.

use std::cmp::Reverse;
use std::collections::BTreeMap;

use mzlab_picchi::sortc;

use super::picked::pick;

/// A peptide that won over its own decoy, or the decoy that won: once in the list.
#[derive(Debug, Clone, PartialEq)]
pub struct Evidence {
    /// The proteins that hold it, numbered as the caller likes: in order, each once. A decoy names the proteins of the peptide it was made from.
    pub proteins: Vec<u32>,
    /// Higher is better.
    pub score: f64,
    pub decoy: bool,
}

/// Proteins the peptides do not tell apart.
#[derive(Debug, Clone, PartialEq)]
pub struct Group {
    pub members: Vec<u32>,
    pub decoy: bool,
    /// Its peptides: places in the list of the evidence.
    pub peptides: Vec<usize>,
    /// The ones no other group has. There is always one: a group without is not kept.
    pub own: Vec<usize>,
    /// How many of `own` are in no protein outside the group, the explained ones included.
    pub only: usize,
    /// The score of the best of `own`.
    pub score: f64,
    /// The lowest error rate of a list that holds the group; none when its own decoy scores as well or better.
    pub q: Option<f64>,
}

/// Proteins with peptides that the groups explain without them. They may be in the sample: nothing here says it.
#[derive(Debug, Clone, PartialEq)]
pub struct Explained {
    pub members: Vec<u32>,
    pub decoy: bool,
    pub peptides: Vec<usize>,
    /// The groups that have its peptides.
    pub by: Vec<usize>,
    /// One group has them all; else it takes more than one.
    pub whole: bool,
}

#[derive(Debug, Clone, PartialEq, Default)]
pub struct Inference {
    /// From the best score, targets and decoys.
    pub groups: Vec<Group>,
    pub explained: Vec<Explained>,
}

/// Proteins with the same peptides.
struct Set {
    members: Vec<u32>,
    peptides: Vec<usize>,
}

/// The sets of one kind, in the order of their first protein.
fn sets(evidence: &[Evidence], decoy: bool) -> Vec<Set> {
    let mut held: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
    for (i, e) in evidence
        .iter()
        .enumerate()
        .filter(|(_, e)| e.decoy == decoy)
    {
        for p in &e.proteins {
            held.entry(*p).or_default().push(i);
        }
    }
    let mut same: BTreeMap<Vec<usize>, Vec<u32>> = BTreeMap::new();
    for (protein, peptides) in held {
        same.entry(peptides).or_default().push(protein);
    }
    let mut out: Vec<Set> = same
        .into_iter()
        .map(|(peptides, members)| Set { members, peptides })
        .collect();
    sortc::slice_by_key(&mut out, |s| s.members[0]);
    out
}

/// For each peptide, the sets among `of` that hold it.
fn holders(sets: &[Set], of: impl Iterator<Item = usize>, n: usize) -> Vec<Vec<usize>> {
    let mut out = vec![vec![]; n];
    for s in of {
        for p in &sets[s].peptides {
            out[*p].push(s);
        }
    }
    out
}

/// Both lists are in order.
fn within(small: &[usize], large: &[usize]) -> bool {
    let mut rest = large.iter();
    small.len() <= large.len() && small.iter().all(|p| rest.any(|q| q == p))
}

/// The sets that are not a part of another one.
fn whole(sets: &[Set], n: usize) -> Vec<usize> {
    let by = holders(sets, 0..sets.len(), n);
    let part = |k: usize| {
        let mine = &sets[k].peptides;
        // a set that holds all of them holds the rarest one
        let rare = mine.iter().min_by_key(|p| by[**p].len());
        rare.is_some_and(|p| {
            let others = by[*p].iter().filter(|o| **o != k);
            others.into_iter().any(|o| within(mine, &sets[*o].peptides))
        })
    };
    (0..sets.len()).filter(|k| !part(*k)).collect()
}

/// The fewest sets that explain all the peptides: the ones with a peptide of their own, then the one that explains most of what is left, and so on.
/// Between two that explain as many, the better peptides win, then the first protein.
fn cover(sets: &[Set], evidence: &[Evidence]) -> Vec<bool> {
    let n = evidence.len();
    let open = whole(sets, n);
    let by = holders(sets, open.iter().copied(), n);
    let mut keep = vec![false; sets.len()];
    for one in by.iter().filter(|b| b.len() == 1) {
        keep[one[0]] = true;
    }
    let mut left: Vec<bool> = by.iter().map(|b| !b.is_empty()).collect();
    let clear = |left: &mut [bool], s: &Set| s.peptides.iter().for_each(|p| left[*p] = false);
    for s in open.iter().filter(|s| keep[**s]) {
        clear(&mut left, &sets[*s]);
    }
    let mut rest: Vec<usize> = open.into_iter().filter(|s| !keep[*s]).collect();
    let mut added = vec![];
    loop {
        let news = |s: usize| {
            let new = sets[s].peptides.iter().filter(|p| left[**p]);
            new.fold((0usize, 0.0f64), |(n, y), p| {
                (n + 1, y + evidence[*p].score)
            })
        };
        rest.retain(|s| news(*s).0 > 0);
        let best = rest.iter().copied().max_by(|a, b| {
            let ((n, y), (m, z)) = (news(*a), news(*b));
            n.cmp(&m).then(y.total_cmp(&z)).then(b.cmp(a))
        });
        let Some(best) = best else {
            break;
        };
        keep[best] = true;
        added.push(best);
        clear(&mut left, &sets[best]);
    }
    // one taken early may have nothing of its own once the others are in
    let mut times = vec![0usize; n];
    for s in (0..sets.len()).filter(|s| keep[*s]) {
        sets[s].peptides.iter().for_each(|p| times[*p] += 1);
    }
    for s in added {
        if sets[s].peptides.iter().all(|p| times[*p] > 1) {
            keep[s] = false;
            sets[s].peptides.iter().for_each(|p| times[*p] -= 1);
        }
    }
    keep
}

/// The groups and the explained proteins of one kind; the numbers in `by` start at `from`.
fn resolve(evidence: &[Evidence], decoy: bool, from: usize) -> Inference {
    let sets = sets(evidence, decoy);
    let keep = cover(&sets, evidence);
    let n = evidence.len();
    let all = holders(&sets, 0..sets.len(), n);
    let kept = holders(&sets, (0..sets.len()).filter(|s| keep[*s]), n);
    let mut out = Inference::default();
    let mut number = vec![0; sets.len()];
    for (k, s) in sets.iter().enumerate().filter(|(k, _)| keep[*k]) {
        number[k] = from + out.groups.len();
        let own: Vec<usize> = (s.peptides.iter().copied())
            .filter(|p| kept[*p].len() == 1)
            .collect();
        let scores = own.iter().map(|p| evidence[*p].score);
        out.groups.push(Group {
            members: s.members.clone(),
            decoy,
            peptides: s.peptides.clone(),
            only: own.iter().filter(|p| all[**p].len() == 1).count(),
            score: scores.fold(f64::NEG_INFINITY, f64::max),
            own,
            q: None,
        });
    }
    for (_, s) in sets.iter().enumerate().filter(|(k, _)| !keep[*k]) {
        let mut by: Vec<usize> = s.peptides.iter().flat_map(|p| kept[*p].clone()).collect();
        crate::sortc::slice_ord(&mut by);
        by.dedup();
        out.explained.push(Explained {
            members: s.members.clone(),
            decoy,
            peptides: s.peptides.clone(),
            whole: by.iter().any(|k| within(&s.peptides, &sets[*k].peptides)),
            by: by.into_iter().map(|k| number[k]).collect(),
        });
    }
    out
}

/// The protein groups of `evidence`, with their error rates. Give it the peptides at the error rate you accept, decoys too: they are what the error rate
/// of the groups is counted on.
pub fn infer(evidence: &[Evidence]) -> Inference {
    let mut all = resolve(evidence, false, 0);
    let decoys = resolve(evidence, true, all.groups.len());
    all.groups.extend(decoys.groups);
    all.explained.extend(decoys.explained);
    pick(&mut all.groups);
    // from the best; `by` follows its groups
    let mut order: Vec<usize> = (0..all.groups.len()).collect();
    sortc::slice_by(&mut order, |a, b| {
        let (g, h) = (&all.groups[*a], &all.groups[*b]);
        h.score.total_cmp(&g.score).then(a.cmp(b))
    });
    let mut place = vec![0; order.len()];
    for (new, old) in order.iter().enumerate() {
        place[*old] = new;
    }
    let mut groups: Vec<(usize, Group)> = place.iter().copied().zip(all.groups).collect();
    sortc::slice_by_key(&mut groups, |g| g.0);
    for e in &mut all.explained {
        e.by.iter_mut().for_each(|k| *k = place[*k]);
        crate::sortc::slice_ord(&mut e.by);
    }
    sortc::slice_by_key(&mut all.explained, |e| {
        (e.decoy, Reverse(e.whole), e.by.clone())
    });
    all.groups = groups.into_iter().map(|g| g.1).collect();
    all
}
