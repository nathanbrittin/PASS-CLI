//! What an instrument of a given peak width shows of a fine isotope structure: the apexes of the sum of the Gaussian lines. Two strong lines further apart
//! than the width stay two peaks also when weak lines lie between them (34S, 13C+15N, 18O and 13C2 at M+2): joining neighbour to neighbour made them one.

use super::Peak;

/// Grid points per peak width; between them the apex comes from the parabola of the logarithms, exact for a Gaussian.
const STEPS: f64 = 8.0;
/// Lines further apart than this many widths do not touch (a Gaussian is 1.5e-5 of its height there).
const APART: f64 = 2.0;

/// The apexes of the profile of `pat` (sorted by m/z) when a line at `mz` is `width(mz)` wide (full width at half height), the highest = 100.
pub fn resolve(pat: &[Peak], width: impl Fn(f64) -> f64) -> Vec<Peak> {
    let mut out: Vec<Peak> = Vec::new();
    let mut i = 0;
    while i < pat.len() {
        let w = width(pat[i].mz);
        let mut j = i + 1;
        while j < pat.len() && pat[j].mz - pat[j - 1].mz <= APART * w {
            j += 1;
        }
        match j - i {
            1 => out.push(pat[i].clone()),
            _ => apexes(&pat[i..j], w, &mut out),
        }
        i = j;
    }
    let top = out.iter().map(|p| p.rel).fold(f64::MIN, f64::max);
    for p in &mut out {
        p.rel *= 100.0 / top;
    }
    out
}

/// The apexes of one group of lines that touch each other.
fn apexes(lines: &[Peak], w: f64, out: &mut Vec<Peak>) {
    let k = 4.0 * std::f64::consts::LN_2 / (w * w);
    let (first, last) = (lines[0].mz, lines[lines.len() - 1].mz);
    let step = w / STEPS;
    let at = |i: usize| first + (i as f64 - 1.0) * step;
    let height = |x: f64| {
        let near = lines.iter().filter(|l| (l.mz - x).abs() <= APART * w);
        near.map(|l| l.rel * libm::exp(-k * (l.mz - x) * (l.mz - x)))
            .fold(0.0, |s, v| s + v)
    };
    let n = ((last - first) / step).ceil() as usize + 3;
    let (mut a, mut b) = (height(at(0)), height(at(1)));
    for i in 2..n {
        let c = height(at(i));
        if b > a && b >= c {
            let (la, lb, lc) = (libm::log(a), libm::log(b), libm::log(c));
            let sh = 0.5 * (la - lc) / (la - 2.0 * lb + lc);
            out.push(Peak {
                mz: at(i - 1) + sh * step,
                rel: libm::exp(lb - 0.25 * (la - lc) * sh),
            });
        }
        (a, b) = (b, c);
    }
}
