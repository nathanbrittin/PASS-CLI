//! The scans of a window against the b and y ions of all its peptides at once: how many of its ions each peptide shows in each scan, and its best scans.

use super::candidates::{Place, Scale};
use super::peaks::Peaks;

/// Peaks used in each 100 m/z of a scan, the tallest.
const DEPTH: usize = 30;
/// Ions a scan must show.
const MET: u8 = 4;
/// Places in time tried for each peptide.
const PLACES: usize = 3;
/// Two places are one when nearer than this, in turns.
const NEAR: u32 = 3;
/// m/z of a step of the table of the ions.
const STEP: f64 = 0.02;

/// The ions of all the forms of a window by m/z. The owner is twice the form, plus one for the decoy.
pub(super) struct Table {
    mz: Vec<f32>,
    owner: Vec<u32>,
    first: Vec<bool>,
    index: Vec<u32>,
}

impl Table {
    pub fn of(mut all: Vec<(f32, u32, bool)>) -> Table {
        #[allow(clippy::disallowed_methods)] // millions of items, sorted in place
        all.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)).then(a.2.cmp(&b.2)));
        let last = all.last().map_or(0.0, |a| f64::from(a.0));
        let mut k = 0;
        let index = (0..(last / STEP) as usize + 3)
            .map(|b| {
                while k < all.len() && f64::from(all[k].0) < b as f64 * STEP {
                    k += 1;
                }
                k as u32
            })
            .collect();
        Table {
            mz: all.iter().map(|a| a.0).collect(),
            owner: all.iter().map(|a| a.1).collect(),
            first: all.iter().map(|a| a.2).collect(),
            index,
        }
    }

    fn near(&self, mz: f64, tolerance: f64) -> std::ops::Range<usize> {
        let b = ((mz - tolerance).max(0.0) / STEP) as usize;
        let Some(from) = self.index.get(b) else {
            return 0..0;
        };
        let mut a = *from as usize;
        while a < self.mz.len() && f64::from(self.mz[a]) < mz - tolerance {
            a += 1;
        }
        let mut z = a;
        while z < self.mz.len() && f64::from(self.mz[z]) <= mz + tolerance {
            z += 1;
        }
        a..z
    }
}

/// The tallest peaks of each turn, with the height as a share of the sum.
fn scans(peaks: &Peaks, turns: usize) -> Vec<Vec<(f32, f32)>> {
    let mut by: Vec<Vec<(f32, f32)>> = vec![vec![]; turns];
    for k in 0..peaks.mz.len() {
        by[peaks.turn[k] as usize].push((peaks.mz[k], peaks.y[k]));
    }
    for s in &mut by {
        let sum: f64 = s.iter().map(|p| f64::from(p.1)).sum();
        let mut kept = vec![];
        for part in s.chunk_by_mut(|a, b| (a.0 / 100.0) as u32 == (b.0 / 100.0) as u32) {
            let mut v = part.to_vec();
            if v.len() > DEPTH {
                crate::sortc::by(&mut v, |a, b| b.1.total_cmp(&a.1).then(a.0.total_cmp(&b.0)));
                v.truncate(DEPTH);
            }
            kept.extend(v);
        }
        for p in &mut kept {
            p.1 = (f64::from(p.1) / sum.max(1e-9)) as f32;
        }
        *s = kept;
    }
    by
}

/// The best places in time of one owner, by score.
#[derive(Clone, Copy, Default)]
pub(super) struct Tops {
    n: u8,
    at: [(f32, u32); PLACES],
}

impl Tops {
    /// Score and turn of each place.
    pub fn places(&self) -> &[(f32, u32)] {
        &self.at[..usize::from(self.n)]
    }

    fn offer(&mut self, score: f32, turn: u32) {
        let n = usize::from(self.n);
        if let Some(k) = (0..n).find(|k| turn - self.at[*k].1 < NEAR) {
            if score > self.at[k].0 {
                self.at[k] = (score, turn);
            }
            return;
        }
        if n < PLACES {
            self.at[n] = (score, turn);
            self.n += 1;
            return;
        }
        let low = (1..n).fold(0, |b, k| if self.at[k].0 < self.at[b].0 { k } else { b });
        if score > self.at[low].0 {
            self.at[low] = (score, turn);
        }
    }
}

/// The pairs worth a closer look, in order. The better side counts, so a peptide and its decoy have the same chance.
pub(super) fn worth(tops: &[Tops], most: usize) -> Vec<usize> {
    let best = |t: &Tops| (0..usize::from(t.n)).fold(0.0f32, |b, k| b.max(t.at[k].0));
    let mut all: Vec<(f32, usize)> = (tops.chunks(2).map(|p| best(&p[0]).max(best(&p[1]))))
        .enumerate()
        .filter_map(|(k, s)| (s > 0.0).then_some((s, k)))
        .collect();
    crate::sortc::by(&mut all, |a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
    all.truncate(most);
    let mut kept: Vec<usize> = all.into_iter().map(|a| a.1).collect();
    crate::sortc::slice_by_key(&mut kept, |k| *k);
    kept
}

/// The best scans of every owner of the table.
pub(super) fn count(
    place: &Place,
    s: &Scale,
    table: &Table,
    owners: usize,
    factorials: &[f64],
) -> Vec<Tops> {
    let mut tops = vec![Tops::default(); owners];
    let mut met: Vec<(u8, u8, f32)> = vec![(0, 0, 0.0); owners];
    let mut touched: Vec<u32> = vec![];
    for (turn, scan) in scans(place.peaks, place.rt.len()).iter().enumerate() {
        for (mz, y) in scan {
            let mz = f64::from(*mz) * (1.0 - s.fragment.1 * 1e-6);
            for k in table.near(mz, mz * s.fragment.0 * 1e-6) {
                let m = &mut met[table.owner[k] as usize];
                if m.0 == 0 && m.1 == 0 {
                    touched.push(table.owner[k]);
                }
                match table.first[k] {
                    true => m.0 = m.0.saturating_add(1),
                    false => m.1 = m.1.saturating_add(1),
                }
                m.2 += y;
            }
        }
        for o in touched.drain(..) {
            let (b, y, sum) = std::mem::take(&mut met[o as usize]);
            if b.saturating_add(y) >= MET {
                let f = |n: u8| factorials[usize::from(n)];
                let score = f(b) + f(y) + libm::log(f64::from(sum) * 1e3 + 1.0);
                tops[o as usize].offer(score as f32, turn as u32);
            }
        }
    }
    tops
}
