//! The fast reader of the point stream against one that takes a nibble at a time, on invented streams (whole, cut and damaged).
#![allow(
    clippy::cast_possible_truncation,
    clippy::indexing_slicing,
    clippy::unwrap_used
)]

use super::{count, walk};

/// As `walk`, in a vector.
fn decode(buf: &[u8], n: usize) -> (Vec<(i64, u32)>, usize) {
    let mut v = vec![(0, 0); 2 * buf.len() + 1];
    let (got, used) = walk(buf, n, |i, bin, count| v[i] = (bin, count));
    v.truncate(got);
    (v, used)
}

/// The nibble stream read a nibble at a time: the bytes taken are told only for a stream that holds its `n` points.
fn plain(buf: &[u8], n: usize) -> (Vec<(i64, u32)>, Option<usize>) {
    let nibble = |at: usize| {
        let b = *buf.get(at / 2)?;
        Some(u32::from(if at.is_multiple_of(2) {
            b >> 4
        } else {
            b & 15
        }))
    };
    let (mut out, mut at, mut pos) = (Vec::new(), 0usize, 0i64);
    while out.len() < n {
        let Some(t) = nibble(at) else {
            return (out, None);
        };
        at += 1;
        let mut v = t & 7;
        if v == 0 {
            let i = at.div_ceil(2);
            let Some(&short) = buf.get(i) else {
                return (out, None);
            };
            (v, at) = (u32::from(short), 2 * i + 2);
            if short == 0 {
                let Some(w) = buf.get(i + 1..i + 5) else {
                    return (out, None);
                };
                (v, at) = (u32::from_le_bytes(w.try_into().unwrap()), at + 8);
            }
        }
        if t < 8 {
            out.push((pos, v));
            pos += 1;
        } else {
            pos += i64::from(v);
        }
    }
    (out, Some(at.div_ceil(2)))
}

/// Invented bytes, the same at every run.
struct Dice(u64);
impl Dice {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }

    fn below(&mut self, n: usize) -> usize {
        (self.next() >> 20) as usize % n
    }
}

#[test]
fn nibble_stream() {
    // a point of 3, a skip of 2, a point of 5, a point with the long count 300 (byte 0, then a u32) after the skipped low nibble
    let buf = [0x3a, 0x50, 0x00, 0x2c, 0x01, 0x00, 0x00];
    assert_eq!(decode(&buf, 3), (vec![(0, 3), (3, 5), (4, 300)], 7));
    // a long skip of 20 bins, then a point of 1
    assert_eq!(decode(&[0x80, 0x14, 0x10], 1), (vec![(20, 1)], 3));
    // a stream that ends early gives the points it has
    assert_eq!(decode(&[0x11], 5).0.len(), 2);
}

#[test]
fn nibble_streams_read_as_one_nibble_at_a_time() {
    let mut d = Dice(0x5eed_1234_9876_4321);
    for round in 0..4000 {
        // long tokens from none to every other nibble, at both halves of a byte
        let rare = [1, 2, 6, 40, usize::MAX][round % 5];
        let len = d.below(90);
        let mut nibble = || match d.below(rare) {
            0 if rare < usize::MAX => 8 * (d.next() as u8 & 1),
            _ => (d.next() as u8 & 8) | (1 + d.below(7) as u8),
        };
        let buf: Vec<u8> = (0..len).map(|_| (nibble() << 4) | nibble()).collect();
        let all = plain(&buf, usize::MAX).0.len();
        for n in [0, 1, all / 2, all.saturating_sub(1), all, all + 1, 500] {
            let (pts, used) = plain(&buf, n);
            let fast = decode(&buf, n);
            assert_eq!(fast.0, pts, "round {round}, {n} points");
            assert_eq!(count(&buf, n), (fast.0.len(), fast.1));
            if let Some(used) = used {
                assert_eq!(fast.1, used, "round {round}, {n} points");
            }
        }
    }
}
