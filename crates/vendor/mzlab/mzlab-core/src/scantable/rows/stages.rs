//! The path of an MSn scan whose filter states none (every maker but Thermo): one stage for each precursor of the list, in the order the stages happened.

use std::collections::HashMap;
use std::sync::Arc;

use super::super::Prec;

/// ((m/z, activation, collision energy), ...): the activation is empty and the energy NaN where the file states none.
pub(super) type Path = Vec<(f64, String, f64)>;

/// The path of a level-`level` scan from its precursors: the immediate one (`spechead::immediate`) is the last stage, and the same rule on the others gives
/// the ones before. `first` is the first precursor of a file that keeps it apart (a QTRAP MS3). `None` unless every stage is there: a gap is not guessed.
pub(super) fn listed(
    precs: &[Prec],
    first: Option<f64>,
    level: u8,
    level_of: &HashMap<Arc<str>, u8>,
) -> Option<Path> {
    let stages = usize::from(level).checked_sub(1)?;
    let mz = |v: Option<f64>| v.filter(|m| m.is_finite() && *m > 0.0);
    let apart = mz(first).filter(|_| precs.len() + 1 == stages);
    if precs.len() + usize::from(apart.is_some()) != stages {
        return None;
    }
    let mut left: Vec<&Prec> = precs.iter().collect();
    let mut path = Path::new();
    let mut at = level;
    while !left.is_empty() {
        let refs: Vec<_> = left
            .iter()
            .map(|p| (p.target, p.selected, p.refer.as_deref()))
            .collect();
        let i = crate::spechead::immediate(&refs, at, None, &|r| level_of.get(r).copied())?;
        let p = left.remove(i);
        path.push((
            mz(p.target).or(mz(p.selected))?,
            p.act.unwrap_or_default().to_string(),
            p.ce.unwrap_or(f64::NAN),
        ));
        at -= 1;
    }
    path.extend(apart.map(|m| (m, String::new(), f64::NAN)));
    path.reverse();
    Some(path)
}
