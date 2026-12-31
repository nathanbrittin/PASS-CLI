//! A peak of the automatic integration cut in two at a point, as if its valley there had passed the rule of the depth.

use super::{clamp, measure, End, LrAuto, Split};

impl LrAuto {
    /// Cuts the peak `k` at the point `i` with the split mode of the integration. `ys`: the trace smoothed on a few points. `false`, and nothing changes,
    /// when a part would not pass the S/N and the points that the integration asks.
    pub fn cut(&mut self, rt: &[f64], y: &[f64], ys: &[f64], k: usize, i: usize) -> bool {
        let p = self.peaks[k];
        let points = self.params.min_pts.max(2);
        if i < p.lo + points || p.hi < i + points {
            return false;
        }
        let low = crate::baseline::floor(y);
        let level = match self.params.split {
            Split::Drop => {
                p.base_lo + (p.base_hi - p.base_lo) * (rt[i] - rt[p.lo]) / (rt[p.hi] - rt[p.lo])
            }
            Split::Valley => ys[i],
        };
        let at = clamp(level, y[i], low);
        let top =
            |a: usize, b: usize| (a + 1..b).fold(a + 1, |m, j| if ys[j] > ys[m] { j } else { m });
        let part = |ends, base, apex| {
            let mut q = measure((rt, y), ends, base, apex);
            q.sn = q.height / self.noise;
            q
        };
        let (first, last) = ((p.base_lo, p.clamp_lo), (p.base_hi, p.clamp_hi));
        // the part that holds the apex keeps it
        let own = |a: usize, b: usize| {
            if a < p.apex && p.apex < b {
                p.apex
            } else {
                top(a, b)
            }
        };
        let two = [
            part((p.lo, p.end_lo, i, End::Valley), (first, at), own(p.lo, i)),
            part((i, End::Valley, p.hi, p.end_hi), (at, last), own(i, p.hi)),
        ];
        if two.iter().any(|q| q.sn < self.params.snr) {
            return false;
        }
        self.peaks.splice(k..=k, two);
        true
    }
}
