//! The point stream of a scan block of a `.wiff.scan` (`docs/agenti/wiff.md`).
//! Nearly every token is one nibble and stands alone, so eight bytes are read at a time: the open pass only counts the points (no
//! vector at all), and a scan writes its points straight where they stay. A token that needs more bytes ends the run and is read by itself.

/// Bit 0 of each nibble.
const ONES: u64 = 0x1111_1111_1111_1111;
/// Bit 3 of each nibble: set in a skip, clear in a point.
const SKIPS: u64 = ONES << 3;

fn eight(buf: &[u8], at: usize) -> Option<[u8; 8]> {
    buf.get(at..at.checked_add(8)?)?.try_into().ok()
}

/// One token of a stream: a point with its count, or bins with nothing in them.
enum Token {
    Point(u32),
    Skip(u32),
}

struct Nibbles<'a> {
    buf: &'a [u8],
    at: usize,
}

impl Nibbles<'_> {
    fn nib(&mut self) -> Option<u32> {
        let b = *self.buf.get(self.at >> 1)?;
        let v = if self.at & 1 == 0 { b >> 4 } else { b & 15 };
        self.at += 1;
        Some(v as u32)
    }

    /// The next whole byte (the rest of the current one is dropped); 0 means a u32 follows.
    fn long(&mut self) -> Option<u32> {
        self.at += self.at & 1;
        let i = self.at >> 1;
        let v = *self.buf.get(i)? as u32;
        self.at += 2;
        if v != 0 {
            return Some(v);
        }
        let w = self.buf.get(i + 1..i + 5)?.try_into().ok()?;
        self.at += 8;
        Some(u32::from_le_bytes(w))
    }

    /// Nibble 1..7 is a point of that count, 0 a point with a long count, 8 a long skip, 9..15 a skip of nibble - 8.
    fn token(&mut self) -> Option<Token> {
        Some(match self.nib()? {
            0 => Token::Point(self.long()?),
            8 => Token::Skip(self.long()?),
            t @ 1..=7 => Token::Point(t),
            t => Token::Skip(t - 8),
        })
    }

    /// The next nibbles, first one on top, and how many of them (up to 16) stand alone before a long token: the low three bits of a nibble are all zero
    /// only in 0 and 8. An odd start shifts a 0 in at the end, which ends the run by itself. No nibbles near the end of the stream.
    fn run(&self) -> (u64, u32) {
        let Some(b) = eight(self.buf, self.at >> 1) else {
            return (0, 0);
        };
        let w = u64::from_be_bytes(b) << (4 * (self.at & 1));
        let long = !(w | (w >> 1) | (w >> 2)) & ONES;
        (w, long.leading_zeros() / 4)
    }
}

/// How many points the first `n` points of `buf` really are, and the bytes they took (a final half byte counts whole).
pub(super) fn count(buf: &[u8], n: usize) -> (usize, usize) {
    let (mut r, mut got) = (Nibbles { buf, at: 0 }, 0usize);
    while got < n {
        let (w, k) = r.run();
        // the first `k` nibbles only (`k` of 16 keeps them all)
        let kept = !(u64::MAX.checked_shr(4 * k).unwrap_or(0));
        let points = (!w & SKIPS & kept).count_ones() as usize;
        // the stream ends at its last point: the run that holds it is read token by token
        if k > 0 && got + points < n {
            got += points;
            r.at += k as usize;
            if k >= 15 {
                continue;
            }
        }
        match r.token() {
            Some(Token::Point(_)) => got += 1,
            Some(Token::Skip(_)) => {}
            None => break,
        }
    }
    (got, r.at.div_ceil(2))
}

/// Gives `put(place, bin, count)` up to `n` points; returns how many there were and the bytes they took, as `count`. A place may be put more than once,
/// the last time is the point: a skip is put too, where the next point goes (`n` after the last one), so that no branch follows data that has no pattern.
pub(super) fn walk(buf: &[u8], n: usize, mut put: impl FnMut(usize, i64, u32)) -> (usize, usize) {
    let (mut r, mut got, mut pos) = (Nibbles { buf, at: 0 }, 0usize, 0i64);
    while got < n {
        let (mut w, k) = r.run();
        // the stream ends at its last point: the run that may hold it is read token by token
        if k > 0 && got + (k as usize) < n {
            for _ in 0..k {
                let t = (w >> 60) as u32;
                w <<= 4;
                put(got, pos, t);
                let point = t < 8;
                got += usize::from(point);
                pos += if point { 1 } else { i64::from(t & 7) };
            }
            r.at += k as usize;
            if k >= 15 {
                continue;
            }
        }
        match r.token() {
            Some(Token::Point(c)) => {
                put(got, pos, c);
                (got, pos) = (got + 1, pos + 1);
            }
            Some(Token::Skip(s)) => pos += i64::from(s),
            None => break,
        }
    }
    (got, r.at.div_ceil(2))
}

#[cfg(test)]
#[path = "points_tests.rs"]
mod tests;
