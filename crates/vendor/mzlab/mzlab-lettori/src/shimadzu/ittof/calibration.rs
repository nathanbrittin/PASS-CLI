//! The m/z of a flight time. The file does not keep a curve: it keeps, for each polarity, the ions of the last tuning (clusters of sodium trifluoroacetate) and the flight time of each, in
//! samples. √(m/z) is the least-squares parabola through them: of the curves tried, the one that gives back the peak lists of the maker's software with no trend along the m/z axis.

use mzlab_core::ole::Ole;

/// The current tuning first; the three are equal in every file seen.
pub(super) const STREAMS: [&str; 3] = [
    "TTFL Tuning/Tuning Result 01",
    "TTFL Tuning/Tuning Result 00",
    "TTFL Tuning/Tuning Result 02",
];
/// Where the ions of the positive table are, and how far the negative one is.
const TABLE: usize = 3022;
const POLARITY: usize = 4334;
/// Places of a table: the m/z (u32, x 100,000), then the times (f64).
const PLACES: usize = 32;
const MZ: f64 = 1e5;

#[derive(Debug, Clone, Copy)]
pub(super) struct Calibration {
    /// √m/z = c0 + c1 u + c2 p(u), with u = (t - mean) / width and p(u) = u² - a u - b, orthogonal over the ions.
    mean: f64,
    width: f64,
    a: f64,
    b: f64,
    c: [f64; 3],
    pub ions: usize,
    /// The farthest an ion is from the curve, ppm.
    pub residual: f64,
}

impl Calibration {
    /// The curve through `(m/z, time)`; `None` for fewer than three ions or for times that do not grow with the m/z.
    pub(super) fn through(ions: &[(f64, f64)]) -> Option<Calibration> {
        let grows = ions.windows(2).all(|w| w[0].0 < w[1].0 && w[0].1 < w[1].1);
        if ions.len() < 3 || !grows {
            return None;
        }
        let n = ions.len() as f64;
        let mean = ions.iter().map(|i| i.1).sum::<f64>() / n;
        let width = ions.last()?.1 - ions[0].1;
        let points = || ions.iter().map(|i| ((i.1 - mean) / width, i.0.sqrt()));
        let sum = |f: &dyn Fn(f64, f64) -> f64| points().map(|(u, s)| f(u, s)).sum::<f64>();
        let square = sum(&|u, _| u * u);
        let (a, b) = (sum(&|u, _| u * u * u) / square, square / n);
        let p = |u: f64| u * u - a * u - b;
        let c = [
            sum(&|_, s| s) / n,
            sum(&|u, s| u * s) / square,
            sum(&|u, s| p(u) * s) / sum(&|u, _| p(u) * p(u)),
        ];
        let mut cal = Calibration {
            mean,
            width,
            a,
            b,
            c,
            ions: ions.len(),
            residual: 0.0,
        };
        let ppm = |i: &(f64, f64)| ((cal.mz(i.1) / i.0 - 1.0) * 1e6).abs();
        let residual = ions.iter().map(ppm).fold(0.0, f64::max);
        cal.residual = residual;
        residual.is_finite().then_some(cal)
    }

    /// The m/z of a flight time in samples.
    pub(super) fn mz(&self, t: f64) -> f64 {
        let u = (t - self.mean) / self.width;
        let s = self.c[0] + self.c[1] * u + self.c[2] * (u * u - self.a * u - self.b);
        s * s
    }
}

/// The ions of the table at `at` that have a time.
fn ions(b: &[u8], at: usize) -> Vec<(f64, f64)> {
    let ion = |k: usize| {
        let (m, t) = (at + 4 * k, at + 4 * PLACES + 8 * k);
        let m = u32::from_le_bytes(b.get(m..m + 4)?.try_into().ok()?);
        let t = f64::from_le_bytes(b.get(t..t + 8)?.try_into().ok()?);
        (m > 0 && t.is_finite() && t > 0.0).then_some((f64::from(m) / MZ, t))
    };
    (0..PLACES).map_while(ion).collect()
}

/// The curves of the positive and of the negative scans, from the first tuning that has them. A tuning that a copy cut short holds in part is not used: its table would
/// lack ions, and the curve would be another.
pub(super) fn read(ole: &Ole) -> [Option<Calibration>; 2] {
    let results: Vec<Vec<u8>> = STREAMS
        .iter()
        .filter(|n| !ole.is_lost(n))
        .filter_map(|n| ole.read(n))
        .collect();
    [TABLE, TABLE + POLARITY].map(|at| {
        let mut curves = results.iter().map(|b| Calibration::through(&ions(b, at)));
        curves.find_map(|c| c)
    })
}
