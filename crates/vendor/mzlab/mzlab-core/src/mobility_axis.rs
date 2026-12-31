//! The mobility axis of a map or a mobilogram (`mobility_map.rs`): one row per step of the ramp the points were measured on. Bins of a fixed width
//! would hold one step more or less than their neighbours and draw a comb.

/// The finest difference kept between two mobilities, in the unit of the file; coarser for values far from 1 (`Rows::quantum`).
const QUANTUM: f64 = 1e-5;
/// The longest table from a rounded mobility to its row.
const TABLE: usize = 400_000;
/// The rows held at most: past them the quantum grows tenfold and the rows that become one are added.
const ROWS: usize = 4096;
const NONE: u32 = u32::MAX;

/// Intensities added by mobility (a row) and column.
pub(crate) struct Rows {
    cols: usize,
    quantum: f64,
    /// Row of each rounded mobility, `NONE` for one not seen.
    table: Vec<u32>,
    /// The first mobility seen of each row, its sums (`cols` each) and the last scan that had it.
    mob: Vec<f64>,
    sums: Vec<f64>,
    stamp: Vec<u32>,
    /// The mobilities of the scan with the most rows so far: its steps are those of the ramp.
    best: Vec<f64>,
}

/// The finished axis: the centre of each group of steps, the sums of the groups (row by row) and the steps in a group.
#[derive(Debug, PartialEq)]
pub(crate) struct Axis {
    pub mob: Vec<f64>,
    pub sums: Vec<f64>,
    pub steps: usize,
}

impl Rows {
    pub fn new(cols: usize) -> Self {
        Rows {
            cols: cols.max(1),
            quantum: QUANTUM,
            table: Vec::new(),
            mob: Vec::new(),
            sums: Vec::new(),
            stamp: Vec::new(),
            best: Vec::new(),
        }
    }

    /// The rounded mobility, `None` for a value that is not one.
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)] // finite, not negative and below `TABLE` where it is used
    fn key(&self, m: f64) -> Option<usize> {
        (m.is_finite() && m >= 0.0).then(|| (m / self.quantum).round() as usize)
    }

    /// The points of scan number `scan`: `(column, mobility, intensity)`, no column for a point outside the window (its mobility still belongs to
    /// the ramp).
    pub fn add_scan(&mut self, scan: u32, points: impl Iterator<Item = (Option<usize>, f64, f64)>) {
        let mut seen = 0;
        for (col, m, y) in points {
            let Some(row) = self.row(m) else { continue };
            if let Some(s) = self.stamp.get_mut(row)
                && *s != scan
            {
                *s = scan;
                seen += 1;
            }
            if let Some(c) = col.filter(|c| *c < self.cols)
                && let Some(v) = self.sums.get_mut(row * self.cols + c)
            {
                *v += y;
            }
        }
        // a coarser quantum met within the scan counts some rows twice: the length is taken from the stamps
        if seen > self.best.len() {
            let of = self.mob.iter().zip(&self.stamp);
            self.best = of.filter(|(_, s)| **s == scan).map(|(m, _)| *m).collect();
        }
    }

    fn row(&mut self, m: f64) -> Option<usize> {
        let mut k = self.key(m)?;
        while k >= TABLE {
            self.coarser();
            k = self.key(m)?;
        }
        if k >= self.table.len() {
            self.table.resize(k + 1, NONE);
        }
        if let Some(r) = self.table.get(k).filter(|r| **r != NONE) {
            return Some(*r as usize);
        }
        if self.mob.len() >= ROWS {
            self.coarser();
            return self.row(m);
        }
        Some(self.push(k, m, NONE))
    }

    fn push(&mut self, k: usize, m: f64, stamp: u32) -> usize {
        let r = self.mob.len();
        if let Some(t) = self.table.get_mut(k) {
            *t = u32::try_from(r).unwrap_or(NONE);
        }
        self.mob.push(m);
        self.stamp.push(stamp);
        self.sums.resize((r + 1) * self.cols, 0.0);
        r
    }

    fn coarser(&mut self) {
        self.quantum *= 10.0;
        let (mob, sums) = (
            std::mem::take(&mut self.mob),
            std::mem::take(&mut self.sums),
        );
        let stamp = std::mem::take(&mut self.stamp);
        self.table.clear();
        for ((m, s), y) in mob.iter().zip(&stamp).zip(sums.chunks_exact(self.cols)) {
            let k = self.key(*m).unwrap_or(0);
            if k >= self.table.len() {
                self.table.resize(k + 1, NONE);
            }
            let r = match self.table.get(k) {
                Some(r) if *r != NONE => *r as usize,
                _ => self.push(k, *m, *s),
            };
            for (a, b) in self.sums.iter_mut().skip(r * self.cols).zip(y) {
                *a += b;
            }
        }
    }

    /// The rows in the order of the mobility, in at most `max` groups of the same number of steps. Rows closer than half a step of the ramp are one:
    /// a calibration that changed a little between two frames moves the whole ramp.
    pub fn finish(mut self, max: usize) -> Axis {
        let half = step(&mut self.best) / 2.0;
        let mut order: Vec<usize> = (0..self.mob.len()).collect();
        let at = |r: usize| self.mob.get(r).copied().unwrap_or(0.0);
        crate::sortc::slice_by(&mut order, |a, b| at(*a).total_cmp(&at(*b)));
        // the first and the last row of each step of the ramp
        let mut ramp: Vec<(f64, Vec<usize>)> = Vec::new();
        for r in order {
            match ramp.last_mut() {
                Some((m, rows)) if at(r) - *m < half => rows.push(r),
                _ => ramp.push((at(r), vec![r])),
            }
        }
        let steps = ramp.len().div_ceil(max.max(1)).max(1);
        let mut out = Axis {
            mob: Vec::new(),
            sums: Vec::with_capacity(ramp.len().div_ceil(steps) * self.cols),
            steps,
        };
        for group in ramp.chunks(steps) {
            let (a, b) = (
                group.first().map_or(0.0, |g| g.0),
                group.last().map_or(0.0, |g| g.0),
            );
            out.mob.push(if steps == 1 { a } else { (a + b) / 2.0 });
            let from = out.sums.len();
            out.sums.resize(from + self.cols, 0.0);
            for r in group.iter().flat_map(|g| &g.1) {
                let y = self.sums.iter().skip(r * self.cols);
                for (s, v) in out.sums.iter_mut().skip(from).zip(y) {
                    *s += v;
                }
            }
        }
        out
    }
}

/// The highest step of a mobilogram. `width` is its full width at half height, `None` when the intensity does not go under the half on both sides.
pub struct Apex {
    pub mob: f64,
    pub y: f64,
    pub width: Option<f64>,
}

pub fn apex(mob: &[f64], y: &[f64]) -> Option<Apex> {
    let (mut at, mut top) = (None, 0.0);
    for (i, v) in y.iter().enumerate() {
        if *v > top {
            (at, top) = (Some(i), *v);
        }
    }
    let at = at?;
    let half = top / 2.0;
    // from the apex outwards: the first step under the half, and the straight line between it and the one before
    let edge = |steps: &mut dyn Iterator<Item = (f64, f64)>| {
        let mut last = steps.next()?;
        for p in steps {
            if p.1 < half {
                return Some(p.0 + (last.0 - p.0) * (half - p.1) / (last.1 - p.1));
            }
            last = p;
        }
        None
    };
    let all = || mob.iter().copied().zip(y.iter().copied());
    let low = edge(&mut all().take(at + 1).rev());
    let high = edge(&mut all().skip(at));
    Some(Apex {
        mob: *mob.get(at)?,
        y: top,
        width: low.zip(high).map(|(a, b)| b - a),
    })
}

/// The median distance between the mobilities of a scan, 0 for a scan with fewer than two.
fn step(mob: &mut [f64]) -> f64 {
    crate::sortc::slice_by(mob, f64::total_cmp);
    let mut d: Vec<f64> = mob
        .iter()
        .zip(mob.iter().skip(1))
        .map(|(a, b)| b - a)
        .collect();
    crate::sortc::slice_by(&mut d, f64::total_cmp);
    d.get(d.len() / 2).copied().unwrap_or(0.0)
}

#[cfg(test)]
#[allow(clippy::indexing_slicing, clippy::unwrap_used)]
mod tests {
    use super::*;

    fn ramp(rows: &mut Rows, scan: u32, shift: f64) {
        rows.add_scan(
            scan,
            (0..100).map(|i| (Some(0), 0.6 + 0.01 * f64::from(i) + shift, 1.0)),
        );
    }

    #[test]
    fn the_width_is_read_at_half_height() {
        let mob = [1.0, 1.1, 1.2, 1.3, 1.4];
        let a = apex(&mob, &[0.0, 2.0, 8.0, 4.0, 0.0]).unwrap();
        assert_eq!((a.mob, a.y), (1.2, 8.0));
        // left: from 2 at 1.1 to 8 at 1.2, the half (4) is a third of the way; right: 4 is at 1.3 itself
        assert!((a.width.unwrap() - (1.3 - (1.1 + 0.1 / 3.0))).abs() < 1e-12);
        assert!(apex(&mob, &[8.0, 2.0, 0.0, 0.0, 0.0])
            .unwrap()
            .width
            .is_none());
        assert!(apex(&mob, &[0.0; 5]).is_none());
    }

    #[test]
    fn a_ramp_that_moved_a_little_keeps_its_steps() {
        let mut r = Rows::new(1);
        ramp(&mut r, 0, 0.0);
        ramp(&mut r, 1, 0.003);
        let a = r.finish(1000);
        assert_eq!((a.mob.len(), a.steps), (100, 1));
        assert!(a.sums.iter().all(|y| *y == 2.0));
    }

    #[test]
    fn groups_hold_the_same_number_of_steps() {
        let mut r = Rows::new(1);
        ramp(&mut r, 0, 0.0);
        let a = r.finish(30);
        assert_eq!((a.mob.len(), a.steps), (25, 4));
        assert!(a.sums.iter().all(|y| *y == 4.0));
        assert!((a.mob[0] - 0.615).abs() < 1e-9);
    }

    #[test]
    fn a_point_outside_the_window_gives_its_step_and_no_intensity() {
        let mut r = Rows::new(1);
        let points = [
            (Some(0), 0.7, 5.0),
            (None, 0.8, 9.0),
            (Some(0), f64::NAN, 1.0),
            (Some(0), 0.9, 2.0),
        ];
        r.add_scan(0, points.into_iter());
        let a = r.finish(10);
        assert_eq!((a.mob, a.sums), (vec![0.7, 0.8, 0.9], vec![5.0, 0.0, 2.0]));
    }

    #[test]
    fn more_values_than_rows_are_added_not_lost() {
        let mut r = Rows::new(2);
        let n = 20_000;
        r.add_scan(0, (0..n).map(|i| (Some(i % 2), i as f64 * 1e-4, 1.0)));
        r.add_scan(1, [(Some(1), 90_000.0, 3.0)].into_iter());
        let a = r.finish(ROWS);
        assert!(a.mob.len() <= ROWS && a.mob.windows(2).all(|w| w[0] < w[1]));
        assert_eq!(a.sums.iter().sum::<f64>(), n as f64 + 3.0);
    }
}
