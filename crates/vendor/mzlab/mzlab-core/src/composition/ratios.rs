//! M+1/M and M+2/M of an ion formula at the natural abundances: the isotope check of the formula search and of the TP filters.

use super::{iso_info, lookup, sym_mass};
use crate::isoscore::{isotopes_of, SI};

const SI_PATTERN: [(usize, f64); 3] = [(0, SI[0].1), (1, SI[1].1), (2, SI[2].1)];
const ISO_PATTERN: [(&str, &[(usize, f64)]); 13] = [
    ("C", &[(0, 0.9893), (1, 0.0107)]),
    ("H", &[(0, 0.999885), (1, 0.000115)]),
    ("N", &[(0, 0.99636), (1, 0.00364)]),
    ("O", &[(0, 0.99757), (1, 0.00038), (2, 0.00205)]),
    ("S", &[(0, 0.9499), (1, 0.0075), (2, 0.0425), (4, 0.0001)]),
    ("Cl", &[(0, 0.7576), (2, 0.2424)]),
    ("Br", &[(0, 0.5069), (2, 0.4931)]),
    ("F", &[(0, 1.0)]),
    ("P", &[(0, 1.0)]),
    ("I", &[(0, 1.0)]),
    ("Na", &[(0, 1.0)]),
    ("K", &[(0, 0.932581), (2, 0.067302)]),
    ("Si", &SI_PATTERN),
];

/// A pattern of at most five isotope peaks (M .. M+4) on the stack: the values and how many are in use.
type Pat = ([f64; 5], usize);

/// Convolution of two patterns, cut at M+4.
fn conv(a: &Pat, b: &Pat) -> Pat {
    let (a, b) = (&a.0[..a.1], &b.0[..b.1]);
    let n = (a.len() + b.len() - 1).min(5);
    let mut out = [0.0; 5];
    for (k, o) in out.iter_mut().enumerate().take(n) {
        *o = (0..a.len())
            .filter(|&i| k >= i && k - i < b.len())
            .map(|i| a[i] * b[k - i])
            .fold(0.0, |s, v| s + v);
    }
    (out, n)
}

/// (M+1 / M, M+2 / M) of an ion formula at the natural abundances.
/// M is the ion of the most abundant isotopes, as everywhere (80Se, 64Zn).
pub fn isotope_ratios(counts: &[(String, i64)]) -> (f64, f64) {
    if counts.iter().any(|(e, k)| {
        *k > 0 && lookup(&ISO_PATTERN, e).is_none() && isotopes_of(e).is_some_and(|i| i.len() > 1)
    }) {
        return ratios_any(counts).unwrap_or((0.0, 0.0));
    }
    const ONE: Pat = ([1.0, 0.0, 0.0, 0.0, 0.0], 1);
    let mut pat = ONE;
    for (el, k) in counts {
        if *k <= 0 || iso_info(el).is_some() {
            continue;
        }
        let Some(iso) = ISO_PATTERN.iter().find(|(e, _)| e == el).map(|(_, p)| *p) else {
            continue;
        };
        let mut single = [0.0; 5];
        let len = iso.iter().map(|(s, _)| *s).max().unwrap() + 1;
        for (s, a) in iso {
            single[*s] += a;
        }
        let tot: f64 = single[..len].iter().sum();
        single[..len].iter_mut().for_each(|v| *v /= tot);
        let (mut acc, mut base, mut e) = (ONE, (single, len), *k);
        while e > 0 {
            if e & 1 == 1 {
                acc = conv(&acc, &base);
            }
            base = conv(&base, &base);
            e >>= 1;
        }
        pat = conv(&pat, &acc);
    }
    (pat.0[1] / pat.0[0], pat.0[2] / pat.0[0])
}

/// `isotope_ratios` with an element outside `ISO_PATTERN`, from the unit pattern: its lightest isotope need not be the most abundant one.
fn ratios_any(counts: &[(String, i64)]) -> Option<(f64, f64)> {
    // one by one: a `collect` brings the sort of std with it
    let mut n = std::collections::BTreeMap::new();
    for (e, k) in counts {
        n.insert(e.clone(), *k);
    }
    let main: f64 = counts
        .iter()
        .map(|(e, k)| Some((sym_mass(e) - isotopes_of(e)?[0].0).round() * *k as f64))
        .sum::<Option<f64>>()?;
    let pat = crate::ionpattern::unit_pattern(&n, 1).ok()?;
    let at = |d: i32| {
        pat.iter()
            .find(|p| p.off == main as i32 + d)
            .map_or(0.0, |p| p.rel)
    };
    (at(0) > 0.0).then(|| (at(1) / at(0), at(2) / at(0)))
}
