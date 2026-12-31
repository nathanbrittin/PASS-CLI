//! The magnitudes of the Fourier transform of a real signal of up to tens of millions of points, in place: the same bits in the site and in the app.

use mzlab_core::error::{Error, Result};

type Complex = [f64; 2];

fn times(a: Complex, b: Complex) -> Complex {
    [a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]]
}

/// exp(-2πi k / n) as the product of two short tables: a whole one would be as large as the signal.
struct Turns {
    coarse: Vec<Complex>,
    fine: Vec<Complex>,
    bits: u32,
}

impl Turns {
    /// `n` is a power of two.
    fn new(n: usize) -> Turns {
        let bits = n.trailing_zeros() / 2;
        let turn = |k: usize| {
            let a = -2.0 * std::f64::consts::PI * (k as f64 / n as f64);
            [libm::cos(a), libm::sin(a)]
        };
        Turns {
            coarse: (0..n >> bits).map(|k| turn(k << bits)).collect(),
            fine: (0..1usize << bits).map(turn).collect(),
            bits,
        }
    }

    fn at(&self, k: usize) -> Complex {
        let low = k & (self.fine.len() - 1);
        let high = self.coarse[k >> self.bits];
        if low == 0 {
            high
        } else {
            times(high, self.fine[low])
        }
    }
}

/// Decimation in frequency, each half finished before the other so that it stays in the cache; the result is left in bit-reversed order.
fn transform(x: &mut [Complex], step: usize, turns: &Turns) {
    let half = x.len() / 2;
    if half == 0 {
        return;
    }
    let (a, b) = x.split_at_mut(half);
    for (k, (a, b)) in a.iter_mut().zip(b.iter_mut()).enumerate() {
        let (p, q) = (*a, *b);
        *a = [p[0] + q[0], p[1] + q[1]];
        *b = times([p[0] - q[0], p[1] - q[1]], turns.at(k * step));
    }
    transform(a, 2 * step, turns);
    transform(b, 2 * step, turns);
}

/// The transform of a signal followed by zeros.
pub struct Spectrum {
    x: Vec<Complex>,
    turns: Turns,
}

impl Spectrum {
    /// `signal` followed by zeros up to `length` points, a power of two not below 4.
    pub fn of(signal: impl Iterator<Item = f64>, length: usize) -> Result<Spectrum> {
        let half = length / 2;
        let mut x: Vec<Complex> = Vec::new();
        x.try_reserve_exact(half)
            .map_err(|_| Error::memory_budget())?;
        x.resize(half, [0.0; 2]);
        for (k, v) in signal.take(length).enumerate() {
            x[k / 2][k % 2] = v;
        }
        let turns = Turns::new(length);
        transform(&mut x, 2, &turns);
        Ok(Spectrum { x, turns })
    }

    /// The magnitude at `k` cycles over the whole length, up to half of it.
    pub fn magnitude(&self, k: usize) -> f64 {
        let n = self.x.len();
        let bits = n.trailing_zeros();
        let at = |k: usize| self.x[(k % n).reverse_bits() >> (usize::BITS - bits)];
        // the even points of the signal are the real parts, the odd ones the imaginary parts: their transforms are taken apart
        let (z, w) = (at(k), at(n - k));
        let even = [(z[0] + w[0]) / 2.0, (z[1] - w[1]) / 2.0];
        let odd = [(z[1] + w[1]) / 2.0, (w[0] - z[0]) / 2.0];
        let odd = if k == n {
            [-odd[0], -odd[1]]
        } else {
            times(odd, self.turns.at(k))
        };
        let (re, im) = (even[0] + odd[0], even[1] + odd[1]);
        (re * re + im * im).sqrt()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_magnitudes_are_those_of_the_definition() {
        let signal: Vec<f64> = (0..11)
            .map(|k| ((k * k * 7 + 3) % 13) as f64 - 6.0)
            .collect();
        for length in [16usize, 32, 256] {
            let s = Spectrum::of(signal.iter().copied(), length).unwrap();
            for k in 0..=length / 2 {
                let turn = |j: usize| -2.0 * std::f64::consts::PI * (j * k) as f64 / length as f64;
                let part = |f: fn(f64) -> f64| -> f64 {
                    let terms = signal.iter().enumerate();
                    terms.map(|(j, v)| v * f(turn(j))).sum()
                };
                let (re, im) = (part(f64::cos), part(f64::sin));
                let expected = (re * re + im * im).sqrt();
                assert!((s.magnitude(k) - expected).abs() < 1e-11, "{length} {k}");
            }
        }
    }
}
