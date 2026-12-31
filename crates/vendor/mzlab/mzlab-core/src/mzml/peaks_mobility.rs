//! The points of a spectrum with an ion mobility array: an ion seen at several mobilities has one m/z many times. The spectrum the engine works on
//! holds each m/z once, with the intensities added, as the reader of a maker's folder gives it; the points stay with the mobility (`Mobility::apart`).

use super::peaks::pick;

/// m/z, intensity, its wide copy, extra arrays.
pub type Points = (
    Vec<f64>,
    Vec<f32>,
    Option<Vec<f64>>,
    Vec<(String, Vec<f64>)>,
);

/// The m/z and the intensity of each point of the file.
type Apart = Option<(Vec<f64>, Vec<f64>)>;

/// Leaves in `p`, the points of a spectrum with the mobility `mob`, each m/z once and returns the points as they were. A build without the feature
/// `mobility` does not keep them: where points were added it has no mobility per point either.
#[inline(always)]
pub(super) fn one_per_mz(p: &mut Points, mob: &mut Option<Vec<f64>>) -> Apart {
    let apart = mob.as_ref().and_then(|_| added(p));
    if cfg!(feature = "mobility") || apart.is_none() {
        return apart;
    }
    *mob = None;
    None
}

/// Adds the points of equal m/z that follow each other in `p` (an extra array keeps the first value of each m/z) and returns the m/z and the
/// intensity of the points as they were; `None`, with `p` untouched, when no m/z repeats.
#[allow(clippy::cast_possible_truncation)] // `f32` is the width of the shown intensities; the exact sums stay in the wide copy
pub fn added(p: &mut Points) -> Option<(Vec<f64>, Vec<f64>)> {
    let (mz, it, wide, extra) = p;
    // the first point of each m/z
    let mut last = f64::NAN;
    let mut keep = Vec::with_capacity(mz.len());
    for m in mz.iter() {
        keep.push(*m != last);
        last = *m;
    }
    if keep.iter().all(|k| *k) {
        return None;
    }
    let y = match wide.take() {
        Some(w) => w,
        None => it.iter().map(|v| f64::from(*v)).collect(),
    };
    // the sum of each m/z on its first point, from the last one back
    let mut sums = y.clone();
    let mut rest = 0.0;
    for (s, first) in sums.iter_mut().zip(&keep).rev() {
        *s += rest;
        rest = if *first { 0.0 } else { *s };
    }
    let sums = pick(&sums, &keep);
    for (_, v) in extra.iter_mut() {
        *v = pick(v, &keep);
    }
    *it = sums.iter().map(|v| *v as f32).collect();
    // the wide copy only where 32 bits do not hold every sum
    let exact = sums.iter().zip(&*it).all(|(s, f)| f64::from(*f) == *s);
    *wide = (!exact).then_some(sums);
    let peaks = pick(mz, &keep);
    Some((std::mem::replace(mz, peaks), y))
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;

    #[test]
    fn equal_mz_become_one_and_the_points_stay_apart() {
        let mut p: Points = (
            vec![100.0, 100.0, 200.0],
            vec![1.0, 2.0, 5.0],
            None,
            vec![("a".into(), vec![7.0, 8.0, 9.0])],
        );
        let apart = added(&mut p).unwrap();
        assert_eq!(apart, (vec![100.0, 100.0, 200.0], vec![1.0, 2.0, 5.0]));
        assert_eq!((p.0, p.1, p.2), (vec![100.0, 200.0], vec![3.0, 5.0], None));
        assert_eq!(p.3[0].1, [7.0, 9.0]);
    }

    #[test]
    fn a_sum_past_32_bits_keeps_its_wide_copy() {
        let mut p: Points = (vec![1.0, 1.0], vec![16_777_216.0, 1.0], None, Vec::new());
        added(&mut p).unwrap();
        assert_eq!(p.2, Some(vec![16_777_217.0]));
    }

    #[test]
    fn different_mz_are_left_as_they_are() {
        let mut p: Points = (vec![1.0, 2.0], vec![1.0, 1.0], None, Vec::new());
        let before = p.clone();
        assert_eq!(added(&mut p), None);
        assert_eq!(p, before);
        assert_eq!(added(&mut Points::default()), None);
    }
}
