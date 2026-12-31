//! The points of a stored profile that say something. A Q-TOF spectrum is up to a million samples, nearly all zero: like msconvert, a run of zeros is
//! cut down to the zero on each side of a point that is not.

/// Samples looked at together: a piece with no signal in it or beside it is passed over with one test.
const PIECE: usize = 64;

/// The indices, ascending, of the samples that are not zero or are next to one that is not.
pub fn beside_signal<T: PartialEq + Default>(y: &[T]) -> impl Iterator<Item = usize> + '_ {
    let zero = T::default();
    // no early way out: a test of every sample is what a compiler turns into wide instructions
    let empty = move |s: &[T]| !s.iter().fold(false, |any, v| any | (*v != zero));
    let full = |i: usize| y.get(i).is_some_and(|v| *v != T::default());
    (0..y.len())
        .step_by(PIECE)
        .filter(move |&from| {
            let to = (from + PIECE + 1).min(y.len());
            !y.get(from.saturating_sub(1)..to).is_none_or(&empty)
        })
        .flat_map(move |from| {
            (from..(from + PIECE).min(y.len()))
                .filter(move |&i| full(i) || full(i + 1) || (i > 0 && full(i - 1)))
        })
}

#[test]
fn a_zero_stays_only_beside_a_point_that_is_not_zero() {
    // signals at and around the ends of the pieces, alone and together, against the rule written out
    let n = 3 * PIECE + 5;
    let places = [0, 1, 62, 63, 64, 65, 127, 128, 129, n - 2, n - 1];
    for (k, &a) in places.iter().enumerate() {
        for &b in &places[k..] {
            let mut y = vec![0i32; n];
            y[a] = -3;
            y[b] = 7;
            let near =
                |i: usize| (i.saturating_sub(1)..=i + 1).any(|j| y.get(j).is_some_and(|v| *v != 0));
            let rule: Vec<usize> = (0..n).filter(|&i| near(i)).collect();
            assert_eq!(beside_signal(&y).collect::<Vec<_>>(), rule, "{a} {b}");
        }
    }
    assert_eq!(beside_signal(&[0.0; 200]).count(), 0);
    assert_eq!(beside_signal::<f64>(&[]).count(), 0);
    assert_eq!(beside_signal(&[0.0, f64::NAN, 0.0, 0.0]).count(), 3);
}
