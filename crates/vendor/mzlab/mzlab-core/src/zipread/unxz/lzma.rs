//! The LZMA coder inside the chunks of an XZ stream: a range decoder and the odds of each choice, which adapt as the bytes go by.

use super::{broken, Window};
use std::io;

/// The range decoder over one chunk. Past the end it reads zeros: `finished` says so when the chunk is done.
/// The loops work on a copy, which stays in registers.
#[derive(Clone, Copy)]
struct Range<'a> {
    data: &'a [u8],
    at: usize,
    range: u32,
    code: u32,
}

impl Range<'_> {
    fn new(data: &[u8]) -> io::Result<Range<'_>> {
        match data {
            [0, a, b, c, d, ..] => Ok(Range {
                data,
                at: 5,
                range: !0,
                code: u32::from_be_bytes([*a, *b, *c, *d]),
            }),
            _ => Err(broken("a chunk that does not start as one")),
        }
    }

    #[inline(always)]
    fn fill(&mut self) {
        if self.range < 1 << 24 {
            self.range <<= 8;
            let b = self.data.get(self.at).copied().unwrap_or(0);
            self.code = self.code << 8 | u32::from(b);
            self.at += 1;
        }
    }

    #[inline(always)]
    fn bit(&mut self, p: &mut u16) -> usize {
        self.fill();
        let bound = (self.range >> 11) * u32::from(*p);
        if self.code < bound {
            self.range = bound;
            *p += (2048 - *p) >> 5;
            0
        } else {
            self.range -= bound;
            self.code -= bound;
            *p -= *p >> 5;
            1
        }
    }

    /// `bit` out of line: for the choices between kinds of match, which are many places and few bits.
    #[inline(never)]
    fn rare(&mut self, p: &mut u16) -> usize {
        self.bit(p)
    }

    /// `n` bits, the high one first, each with the odds of the ones before it.
    #[inline(never)]
    fn tree(&mut self, p: &mut [u16], n: u32) -> usize {
        let (mut r, mut m) = (*self, 1);
        for _ in 0..n {
            m = m << 1 | r.bit(&mut p[m]);
        }
        *self = r;
        m - (1 << n)
    }

    /// The same with the low bit first.
    #[inline(never)]
    fn low_first(&mut self, p: &mut [u16], n: u32) -> usize {
        let (mut m, mut v) = (1, 0);
        for i in 0..n {
            let b = self.bit(&mut p[m]);
            m = m << 1 | b;
            v |= b << i;
        }
        v
    }

    /// `n` bits of even odds.
    fn even(&mut self, n: u32) -> usize {
        let mut v = 0;
        for _ in 0..n {
            self.fill();
            self.range >>= 1;
            let one = self.code >= self.range;
            if one {
                self.code -= self.range;
            }
            v = v << 1 | usize::from(one);
        }
        v
    }

    fn finished(&mut self) -> bool {
        self.fill();
        self.at == self.data.len() && self.code == 0
    }
}

// where each table of odds starts in `Lzma::odds`; those by state and position have 16 places a state
const MATCH: usize = 0;
const LONG: usize = 192;
const REP: usize = 384;
const REP0: usize = 396;
const REP1: usize = 408;
const REP2: usize = 420;
const SLOT: usize = 432;
const NEAR: usize = 688;
const ALIGN: usize = 804;
const LENGTH: usize = 820;
const REP_LENGTH: usize = 1334;
const LITERAL: usize = 1848;
/// Odds of the literals of one context.
const ONE: usize = 0x300;

/// What an LZMA chunk leaves for the next one.
#[derive(Default)]
pub(super) struct Lzma {
    odds: Vec<u16>,
    lc: u32,
    lp: u32,
    pb: u32,
    state: usize,
    reps: [usize; 4],
}

impl Lzma {
    /// No chunk has brought its properties yet.
    pub(super) fn is_new(&self) -> bool {
        self.odds.is_empty()
    }

    pub(super) fn properties(&mut self, b: u8) -> io::Result<()> {
        let b = u32::from(b);
        (self.lc, self.lp, self.pb) = (b % 9, b / 9 % 5, b / 45);
        if self.pb > 4 || self.lc + self.lp > 4 {
            return Err(broken("properties that do not exist"));
        }
        Ok(())
    }

    pub(super) fn reset(&mut self) {
        self.odds.clear();
        self.odds
            .resize(LITERAL + (ONE << (self.lc + self.lp)), 1024);
        (self.state, self.reps) = (0, [0; 4]);
    }

    #[inline(never)]
    fn length(&mut self, r: &mut Range, table: usize, place: usize) -> usize {
        let t = &mut self.odds[table..];
        if r.rare(&mut t[0]) == 0 {
            2 + r.tree(&mut t[2 + place * 8..], 3)
        } else if r.rare(&mut t[1]) == 0 {
            10 + r.tree(&mut t[130 + place * 8..], 3)
        } else {
            18 + r.tree(&mut t[258..], 8)
        }
    }

    fn distance(&mut self, r: &mut Range, length: usize) -> usize {
        let t = SLOT + (length - 2).min(3) * 64;
        let slot = r.tree(&mut self.odds[t..], 6);
        if slot < 4 {
            return slot;
        }
        let n = slot as u32 / 2 - 1;
        let base = (2 | slot & 1) << n;
        if slot < 14 {
            base + r.low_first(&mut self.odds[NEAR + base - slot..], n)
        } else {
            let high = r.even(n - 4) << 4;
            base + high + r.low_first(&mut self.odds[ALIGN..], 4)
        }
    }

    fn literal(&mut self, r: &mut Range, w: &mut Window) -> io::Result<()> {
        let before = if w.have == 0 { 0 } else { w.last[w.place(1)] };
        let context = (w.total & ((1 << self.lp) - 1)) << self.lc;
        let context = context + (usize::from(before) >> (8 - self.lc));
        let t = &mut self.odds[LITERAL + ONE * context..][..ONE];
        let (mut q, mut m) = (*r, 1);
        if self.state >= 7 {
            // after a match the byte that would have followed it says which odds to use, up to the first bit that differs
            let mut like = usize::from(w.last[w.place(self.reps[0] + 1)]);
            while m < 256 {
                like <<= 1;
                let expected = like >> 8 & 1;
                let b = q.bit(&mut t[(1 + expected) * 256 + m]);
                m = m << 1 | b;
                if b != expected {
                    break;
                }
            }
        }
        while m < 256 {
            m = m << 1 | q.bit(&mut t[m]);
        }
        *r = q;
        self.state = match self.state {
            0..4 => 0,
            s @ 4..10 => s - 3,
            s => s - 6,
        };
        w.push(m as u8)
    }

    /// One chunk: `size` bytes written from the packed bytes `data`.
    pub(super) fn chunk(&mut self, data: &[u8], size: usize, w: &mut Window) -> io::Result<()> {
        let mut r = Range::new(data)?;
        let mut left = size;
        while left > 0 {
            let s = self.state;
            let place = w.total & ((1 << self.pb) - 1);
            if r.bit(&mut self.odds[MATCH + s * 16 + place]) == 0 {
                self.literal(&mut r, w)?;
                left -= 1;
                continue;
            }
            let after_literal = s < 7;
            let mut length = 1;
            if r.rare(&mut self.odds[REP + s]) == 0 {
                length = self.length(&mut r, LENGTH, place);
                self.reps.rotate_right(1);
                self.reps[0] = self.distance(&mut r, length);
                self.state = if after_literal { 7 } else { 10 };
            } else {
                let mut long = true;
                if r.rare(&mut self.odds[REP0 + s]) == 0 {
                    long = r.rare(&mut self.odds[LONG + s * 16 + place]) == 1;
                } else {
                    let k = match r.rare(&mut self.odds[REP1 + s]) {
                        0 => 1,
                        _ => 2 + r.rare(&mut self.odds[REP2 + s]),
                    };
                    self.reps[..=k].rotate_right(1);
                }
                if long {
                    length = self.length(&mut r, REP_LENGTH, place);
                }
                self.state = match (after_literal, long) {
                    (true, true) => 8,
                    (true, false) => 9,
                    _ => 11,
                };
            }
            if self.reps[0] >= w.have {
                return Err(broken("a distance before the start"));
            }
            left = left
                .checked_sub(length)
                .ok_or_else(|| broken("a match longer than its chunk"))?;
            w.copy(self.reps[0] + 1, length)?;
        }
        if !r.finished() {
            return Err(broken("a chunk of another size"));
        }
        Ok(())
    }
}
