//! The most intense points of a region for the sticks of the 3D viewer: a region can hold tens of millions of peaks and the page draws at most a few
//! hundred thousand, so only the points that can still be among them are kept in memory.

use std::cmp::Ordering;

/// A point that comes in the order of the table: its intensity, what goes with it, and its place.
type Kept<T> = (f64, T, u64);

/// The `cap` most intense points of a stream, ties in the order they came.
pub(crate) struct Top<T> {
    cap: usize,
    seen: u64,
    /// The intensity a new point must pass, once `cap` points are known.
    floor: Option<f64>,
    kept: Vec<Kept<T>>,
}

/// The order of the answer: the intensity from the highest, then the place in the table.
fn first<T>(a: &Kept<T>, b: &Kept<T>) -> Ordering {
    (-a.0).total_cmp(&-b.0).then(a.2.cmp(&b.2))
}

impl<T> Top<T> {
    pub(crate) fn new(cap: usize) -> Top<T> {
        Top {
            cap,
            seen: 0,
            floor: None,
            kept: Vec::new(),
        }
    }

    #[inline]
    pub(crate) fn push(&mut self, y: f64, with: T) {
        let place = self.seen;
        self.seen += 1;
        // a point as intense as the last one kept comes after it
        if self
            .floor
            .is_some_and(|f| (-y).total_cmp(&-f) != Ordering::Less)
        {
            return;
        }
        self.kept.push((y, with, place));
        if self.cap > 0 && self.kept.len() >= self.cap.saturating_mul(2) {
            self.trim();
        }
    }

    fn trim(&mut self) {
        let (_, last, _) = self.kept.select_nth_unstable_by(self.cap - 1, first);
        self.floor = Some(last.0);
        self.kept.truncate(self.cap);
    }

    /// How many points came, and the most intense ones in order.
    pub(crate) fn done(mut self) -> (usize, Vec<Kept<T>>) {
        crate::sortc::slice_by(&mut self.kept, first);
        self.kept.truncate(self.cap);
        (self.seen as usize, self.kept)
    }
}

#[cfg(test)]
mod tests {
    use super::Top;

    #[test]
    fn the_same_points_as_a_sort_of_them_all() {
        let mut seed = 9u64;
        let mut ys: Vec<f64> = (0..5000)
            .map(|_| {
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
                // few different values, so that ties meet the floor
                ((seed >> 33) % 300) as f64 - 5.0
            })
            .collect();
        ys.extend([0.0, -0.0, 0.0, -0.0]);
        let order = crate::specpeaks::order_by_f64(&ys, true);
        for cap in [1, 7, 200, 2502, 5003, 5004, 9000] {
            let mut top = Top::new(cap);
            ys.iter().enumerate().for_each(|(i, y)| top.push(*y, i));
            let (total, kept) = top.done();
            assert_eq!(total, ys.len());
            let places: Vec<usize> = kept.iter().map(|k| k.1).collect();
            assert_eq!(places, order[..cap.min(ys.len())], "cap {cap}");
        }
    }
}
