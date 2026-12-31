//! The first peaks that go to the scratch file, when the budget of pass 1 runs out.
use super::{Group, NB};
use crate::error::Result;
use crate::mzidx_spill::{Parts, Spill};

/// The budget ran out with a scratch file: what is kept goes to it in the order of the scans (the groups merged by scan number), and the next scans follow it.
#[allow(clippy::indexing_slicing)] // the indexes come from the groups just counted
pub(super) fn start(groups: &mut [Group], sp: &mut dyn Spill) -> Result<Parts> {
    let mut counts = vec![0u64; NB];
    for g in groups.iter() {
        for (c, &x) in counts.iter_mut().zip(&g.counts) {
            *c += u64::from(x);
        }
    }
    let mut parts = Parts::new(&counts);
    let mut next = vec![0usize; groups.len()];
    loop {
        // the group whose next scan comes first (the first group on a tie); its peaks of that scan follow one another, so they go as a run
        let mut best: Option<(usize, u32)> = None;
        for (i, g) in groups.iter().enumerate() {
            if let Some(p) = g.peak(next[i])
                && best.is_none_or(|(_, b)| p.2 < b)
            {
                best = Some((i, p.2));
            }
        }
        let Some((i, pos)) = best else {
            break;
        };
        let (g, at) = (&groups[i], next[i]);
        let n = (at..)
            .take_while(|&j| g.peak(j).is_some_and(|p| p.2 == pos))
            .count();
        if g.f32 {
            parts.push32(sp, (n, pos), &|j| {
                (g.kept32[at + j].mz, g.kept32[at + j].it)
            })?;
        } else {
            let ms1 = g.level == 1;
            parts.push(sp, (n, pos, ms1), &|j| {
                (g.kept[at + j].mz, g.kept[at + j].it)
            })?;
        }
        next[i] += n;
    }
    Ok(parts)
}
