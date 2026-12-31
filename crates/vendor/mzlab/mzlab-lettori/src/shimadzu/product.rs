//! The scans that a triple quadrupole writes among its MRM events: records of `TLM Raw Data` of type 10 (scan), 14 (product ion), 16 (precursor ion) and
//! 18 (neutral loss or gain); an MRM record is type 15. Inside the zlib stream: the 44-byte head of every record (event at 8, type `u16` at 20, polarity at
//! 36, sample count at 40), the first and last m/z of Q1, those of Q3 (all `u32`, m/z × 100) and one `u32` intensity per sample over the scanned range:
//! Q3 for a product-ion scan (Q1 parked), Q1 for the others (Q3 parked for precursor ions, the same range shifted by the loss for a neutral loss).

use super::rec::COUNTS;

/// Bytes before the intensities.
const HEAD: usize = 60;
/// The m/z of the head are integers of this fraction.
const SCALE: f64 = 100.0;
/// The step of the samples (m/z × 100) when the range is not a whole number of them.
const STEP: u32 = 10;

/// What a scan record is.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Kind {
    /// A full scan; the file does not say which quadrupole scans.
    Scan,
    /// Q1 parked, Q3 scanned.
    Product,
    /// Q3 parked, Q1 scanned.
    Precursor,
    /// Both scanned, Q3 this much (m/z × 100) below Q1; negative for a gain.
    Neutral(i64),
}

/// What the head of a scan record says.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Product {
    pub kind: Kind,
    /// Event of the method, from 1.
    pub event: u32,
    pub polarity: i8,
    /// The m/z × 100 a quadrupole is parked at (product and precursor ion scans).
    fixed: u32,
    /// The scanned range × 100.
    low: u32,
    high: u32,
    n: usize,
}

fn u32_at(b: &[u8], at: usize) -> Option<u32> {
    Some(u32::from_le_bytes(b.get(at..at + 4)?.try_into().ok()?))
}

impl Product {
    /// The head of a decompressed record; `None` when it is not one of these scans or its length is not the one it declares.
    pub(super) fn of(r: &[u8]) -> Option<Product> {
        let kind = u16::from_le_bytes(r.get(20..22)?.try_into().ok()?);
        let n = usize::try_from(u32_at(r, 40)?).ok()?;
        let q1 = (u32_at(r, 44)?, u32_at(r, 48)?);
        let q3 = (u32_at(r, 52)?, u32_at(r, 56)?);
        let whole = n.checked_mul(4)?.checked_add(HEAD)? == r.len();
        let parked = |q: (u32, u32)| q.0 > 0 && q.0 == q.1;
        let (kind, fixed, (low, high)) = match kind {
            10 if q1 == q3 => (Kind::Scan, 0, q1),
            14 if parked(q1) => (Kind::Product, q1.0, q3),
            16 if parked(q3) => (Kind::Precursor, q3.0, q1),
            18 if q3.1.checked_sub(q3.0) == q1.1.checked_sub(q1.0) && q1 != q3 => {
                (Kind::Neutral(i64::from(q1.0) - i64::from(q3.0)), 0, q1)
            }
            _ => return None,
        };
        // the step used when the range is not a whole number of samples must stay inside it: a record that
        // would put points past its upper limit is damaged
        let span = u64::from(high.saturating_sub(low));
        let fits = n > 0
            && (span % n as u64 == 0
                || kind == Kind::Product
                || (n as u64 - 1).saturating_mul(u64::from(STEP)) <= span);
        (whole && fits && low < high).then_some(Product {
            kind,
            event: u32_at(r, 8)?,
            polarity: match u32_at(r, 36)? {
                0 => 1,
                1 => -1,
                _ => 0,
            },
            fixed,
            low,
            high,
            n,
        })
    }

    pub(super) fn level(&self) -> u8 {
        if self.kind == Kind::Scan {
            1
        } else {
            2
        }
    }

    /// The precursor of the spectrum: the parked Q1 of a product-ion scan; the loss of a neutral loss, as ProteoWizard writes it.
    pub(super) fn precursor(&self) -> Option<f64> {
        match self.kind {
            Kind::Product => Some(f64::from(self.fixed) / SCALE),
            Kind::Neutral(d) => Some(d.unsigned_abs() as f64 / SCALE),
            Kind::Scan | Kind::Precursor => None,
        }
    }

    /// The product ion Q3 is parked at, in a precursor ion scan.
    pub(super) fn product(&self) -> Option<f64> {
        (self.kind == Kind::Precursor).then(|| f64::from(self.fixed) / SCALE)
    }

    /// The CV term of the spectrum type, for the scans that have one.
    pub(super) fn term(&self) -> Option<(&'static str, &'static str)> {
        match self.kind {
            Kind::Precursor => Some(("MS:1000341", "precursor ion spectrum")),
            Kind::Neutral(d) if d < 0 => Some(("MS:1000325", "constant neutral gain spectrum")),
            Kind::Neutral(_) => Some(("MS:1000326", "constant neutral loss spectrum")),
            Kind::Scan | Kind::Product => None,
        }
    }

    /// The scanned range the record declares. It is wider than the range of the method (a margin on each side, which the TIC of the file leaves out).
    pub(super) fn window(&self) -> (f64, f64) {
        (f64::from(self.low) / SCALE, f64::from(self.high) / SCALE)
    }

    pub(super) fn filter(&self) -> String {
        let (e, fixed) = (self.event.max(1), f64::from(self.fixed) / SCALE);
        match self.kind {
            Kind::Scan => format!("MS event {e} scan"),
            Kind::Product => format!("Q3 event {e} product ion {fixed}"),
            Kind::Precursor => format!("Q1 event {e} precursor ion of {fixed}"),
            Kind::Neutral(d) => format!(
                "Q1 event {e} neutral {} {}",
                if d < 0 { "gain" } else { "loss" },
                d.unsigned_abs() as f64 / SCALE
            ),
        }
    }

    /// The samples of the record `r` this head was read from: (m/z, counts).
    pub(super) fn points(&self, r: &[u8]) -> Vec<(f64, u64)> {
        let n = self.n as f64;
        let (low, mut range) = (f64::from(self.low), f64::from(self.high - self.low));
        // evenly spaced over the range; a range that is not a whole number of steps keeps the step
        if u64::from(self.high - self.low) % self.n as u64 != 0 && self.kind != Kind::Product {
            range = f64::from(STEP) * n;
        }
        r.get(HEAD..)
            .unwrap_or(&[])
            .chunks_exact(4)
            .take(self.n)
            .enumerate()
            .map(|(j, b)| {
                let y = u32::from_le_bytes([b[0], b[1], b[2], b[3]]);
                // one division, so that a step of 0.1 gives the m/z nearest to its decimal value
                let mz = (low * n + j as f64 * range) / (n * SCALE);
                (mz, u64::from(y & COUNTS))
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn record(kind: u16, q1: (u32, u32), range: (u32, u32), y: &[u32]) -> Vec<u8> {
        let mut r = vec![0u8; 44];
        r[8] = 3;
        r[20..22].copy_from_slice(&kind.to_le_bytes());
        r[36] = 1;
        r[40..44].copy_from_slice(&(y.len() as u32).to_le_bytes());
        for v in [q1.0, q1.1, range.0, range.1].iter().chain(y) {
            r.extend_from_slice(&v.to_le_bytes());
        }
        r
    }

    #[test]
    fn a_product_ion_record_gives_its_axis_and_its_counts() {
        let r = record(14, (30050, 30050), (4900, 4950), &[0, 5, 9 | !COUNTS, 0, 2]);
        let p = Product::of(&r).expect("product-ion record");
        assert_eq!((p.event, p.polarity, p.precursor()), (3, -1, Some(300.5)));
        assert_eq!(p.window(), (49.0, 49.5));
        let want = vec![(49.0, 0), (49.1, 5), (49.2, 9), (49.3, 0), (49.4, 2)];
        assert_eq!(p.points(&r), want);
    }

    #[test]
    fn the_scans_of_q1_say_their_kind_and_their_fixed_mass() {
        let of = |k, q1, q3, n| Product::of(&record(k, q1, q3, &vec![1u32; n])).expect("scan");
        let full = of(10, (4900, 4950), (4900, 4950), 5);
        assert_eq!(
            (full.kind, full.level(), full.precursor()),
            (Kind::Scan, 1, None)
        );
        let pre = of(16, (34900, 34950), (18400, 18400), 5);
        assert_eq!(
            (pre.product(), pre.precursor(), pre.level()),
            (Some(184.0), None, 2)
        );
        assert_eq!(pre.window(), (349.0, 349.5));
        let nl = of(18, (34900, 34950), (20800, 20850), 5);
        assert_eq!(
            (nl.kind, nl.precursor()),
            (Kind::Neutral(14100), Some(141.0))
        );
        // a range of 9.13 steps: the step stays 0.1
        let odd = of(10, (34114, 34205), (34114, 34205), 9);
        let mz: Vec<f64> = odd
            .points(&record(10, (34114, 34205), (34114, 34205), &[1; 9]))
            .iter()
            .map(|p| p.0)
            .collect();
        assert_eq!((mz[0], mz[1], mz.len()), (341.14, 341.24, 9));
    }

    #[test]
    fn a_record_that_is_not_one_is_left_alone() {
        let good = record(14, (30050, 30050), (4900, 4950), &[1, 2]);
        assert!(Product::of(&good[..good.len() - 1]).is_none());
        assert!(Product::of(&good[..30]).is_none());
        for r in [
            record(15, (30050, 30050), (4900, 4950), &[1, 2]),
            record(14, (30050, 40050), (4900, 4950), &[1, 2]),
            record(14, (30050, 30050), (4950, 4950), &[1, 2]),
            record(14, (30050, 30050), (4900, 4950), &[]),
        ] {
            assert!(Product::of(&r).is_none());
        }
    }

    /// A scan whose limits cannot hold its samples is refused, not read with points outside them.
    #[test]
    fn a_range_too_narrow_for_its_samples_is_refused() {
        assert!(Product::of(&record(10, (4900, 5000), (4900, 5000), &[3, 41, 3])).is_some());
        assert!(Product::of(&record(10, (4900, 4901), (4900, 4901), &[3, 41, 3])).is_none());
    }
}
