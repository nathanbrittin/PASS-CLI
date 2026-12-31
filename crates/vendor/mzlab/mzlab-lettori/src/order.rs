//! Scans whose file stores the points in another order than ascending m/z (some Shimadzu acquisitions, the mzML and mzXML of programs that sort by
//! intensity or add points at the end): what the readers give on is always ascending, points of equal m/z in the order of the file.
use mzlab_core::mzml::{Extra, Spectrum};

/// The places of the `n` values `key` in ascending order, `None` when they already are. By value, then by place: a total order, so this heap sort
/// gives what a stable sort would; the sort of the standard library would add 14 KB to a module of the site.
pub fn ascending(n: usize, key: &dyn Fn(usize) -> f64) -> Option<Vec<usize>> {
    if !(1..n).any(|i| key(i) < key(i - 1)) {
        return None;
    }
    let after = |a: usize, b: usize| key(a).total_cmp(&key(b)).then(a.cmp(&b)).is_gt();
    let sift = |ix: &mut [usize], mut root: usize, end: usize| loop {
        let mut child = 2 * root + 1;
        if child >= end {
            break;
        }
        if child + 1 < end && after(ix[child + 1], ix[child]) {
            child += 1;
        }
        if !after(ix[child], ix[root]) {
            break;
        }
        ix.swap(root, child);
        root = child;
    };
    let mut ix: Vec<usize> = (0..n).collect();
    for start in (0..n / 2).rev() {
        sift(&mut ix, start, n);
    }
    for end in (1..n).rev() {
        ix.swap(0, end);
        sift(&mut ix, 0, end);
    }
    Some(ix)
}

/// The largest m/z a scan out of order may hold to be taken for a real one.
const MZ_MAX: f64 = 1e6;

/// Whether the m/z of a scan are real ones, whatever their order: junk bytes decode to values far out of range (`readers::plausible` then tells
/// them). One value out of place is no damage: deisotoped spectra have such points.
fn real(mz: &[f64]) -> bool {
    mz.iter().all(|x| *x == 0.0 || (1e-3..MZ_MAX).contains(x))
}

/// Puts the points of `s` and the per-peak arrays `extras` in ascending m/z.
pub fn sort_points(s: &mut Spectrum, extras: &mut [Extra]) {
    // nearly every scan is in order already
    let sorted = !s.mz.windows(2).any(|w| w[1] < w[0]);
    if sorted || s.intensity.len() != s.mz.len() || !real(&s.mz) {
        return;
    }
    let Some(ix) = ascending(s.mz.len(), &|i| s.mz[i]) else {
        return;
    };
    let wide = |v: &mut Vec<f64>| {
        if v.len() == ix.len() {
            *v = ix.iter().map(|&i| v[i]).collect();
        }
    };
    s.intensity = ix.iter().map(|&i| s.intensity[i]).collect();
    s.wide.iter_mut().for_each(wide);
    extras.iter_mut().for_each(|e| wide(&mut e.values));
    wide(&mut s.mz);
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sorted(mz: &[f64]) -> Vec<f64> {
        let mut s = Spectrum {
            mz: mz.to_vec(),
            intensity: (0..mz.len()).map(|i| i as f32).collect(),
            wide: Some((0..mz.len()).map(|i| i as f64).collect()),
            ..Spectrum::default()
        };
        let mut e = [Extra {
            values: s.mz.clone(),
            ..Extra::default()
        }];
        sort_points(&mut s, &mut e);
        assert_eq!(e[0].values, s.mz);
        // each point keeps its intensity
        for (k, x) in s.mz.iter().enumerate() {
            assert_eq!(mz[s.intensity[k] as usize], *x);
            assert_eq!(s.wide.as_ref().unwrap()[k], f64::from(s.intensity[k]));
        }
        s.mz
    }

    #[test]
    fn points_by_intensity_come_out_by_mz() {
        assert_eq!(
            sorted(&[300.5, 100.5, 200.5, 100.5]),
            [100.5, 100.5, 200.5, 300.5]
        );
        // one point added at the end
        assert_eq!(
            sorted(&[100.0, 200.0, 300.0, 150.0]),
            [100.0, 150.0, 200.0, 300.0]
        );
        // two ranges one after the other
        let two: Vec<f64> = (0..20).map(|i| f64::from(100 + i % 10)).collect();
        assert!(sorted(&two).windows(2).all(|w| w[0] <= w[1]));
        let scrambled: Vec<f64> = (0..500).map(|k| f64::from((k * 7919) % 97)).collect();
        let mut want = scrambled.clone();
        want.sort_by(f64::total_cmp);
        assert_eq!(sorted(&scrambled), want);
    }

    #[test]
    fn damage_stays_as_it_is_for_the_check() {
        // junk out of range, a negative value
        for (k, x) in [(3, 1e200), (3, -1.0), (0, 1e7), (9, 1e-9)] {
            let mut mz: Vec<f64> = (0..10).map(|i| 100.0 + f64::from(i)).collect();
            mz[k] = x;
            assert_eq!(sorted(&mz), mz, "{k} {x}");
        }
        assert!(sorted(&[]).is_empty());
    }
}
