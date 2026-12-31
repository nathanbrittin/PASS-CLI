//! A raw LZMA2 stream, as Chromeleon packs the points of a channel: chunks that are stored, or coded by LZMA (a range coder over a sliding window, here the
//! output itself). Written from the published description of the format (public domain).

const STATES: usize = 12;
const POS_STATES: usize = 16;
const TOP: u32 = 1 << 24;
const HALF: u16 = 1 << 10;

/// The first bytes of the stream `b`, `size` at most, and whether they are all of them: a damaged stream gives those before the damage.
pub(super) fn unpack(b: &[u8], size: usize) -> (Vec<u8>, bool) {
    let mut out = Vec::new();
    let whole = chunks(b, size, &mut out).is_some() && out.len() == size;
    out.truncate(size);
    (out, whole)
}

fn chunks(b: &[u8], size: usize, out: &mut Vec<u8>) -> Option<()> {
    let mut coder: Option<Coder> = None;
    // where the window starts
    let mut start = 0;
    let mut b = b;
    while out.len() < size {
        let control = *b.first()?;
        if control == 0 {
            return Some(());
        }
        let len = usize::from(u16::from_be_bytes([*b.get(1)?, *b.get(2)?])) + 1;
        if control == 1 || control >= 0xe0 {
            start = out.len();
        }
        if control < 0x80 {
            let there = &b[3..];
            out.extend(&there[..len.min(there.len())]);
            b = there.get(len..)?;
            continue;
        }
        let len = len + (usize::from(control & 0x1f) << 16);
        let packed = usize::from(u16::from_be_bytes([*b.get(3)?, *b.get(4)?])) + 1;
        b = &b[5..];
        // 0: go on, 1: new state, 2: new properties too, 3: new window too
        let reset = control >> 5 & 3;
        if reset > 1 {
            coder = Some(Coder::new(*b.first()?)?);
            b = &b[1..];
        } else if reset == 1 {
            coder = coder.map(Coder::again);
        }
        let (chunk, rest) = b.split_at(packed.min(b.len()));
        coder.as_mut()?.chunk(chunk, len, start, out)?;
        b = rest;
    }
    Some(())
}

/// The range coder of a chunk.
struct Range<'a> {
    b: &'a [u8],
    range: u32,
    code: u32,
}

impl<'a> Range<'a> {
    fn new(b: &'a [u8]) -> Option<Range<'a>> {
        let code = u32::from_be_bytes(b.get(1..5)?.try_into().ok()?);
        Some(Range {
            b: &b[5..],
            range: u32::MAX,
            code,
        })
    }

    fn fill(&mut self) -> Option<()> {
        if self.range < TOP {
            let (&next, rest) = self.b.split_first()?;
            self.b = rest;
            self.range <<= 8;
            self.code = self.code << 8 | u32::from(next);
        }
        Some(())
    }

    fn bit(&mut self, p: &mut u16) -> Option<usize> {
        self.fill()?;
        let bound = (self.range >> 11) * u32::from(*p);
        if self.code < bound {
            self.range = bound;
            *p += ((1 << 11) - *p) >> 5;
            Some(0)
        } else {
            self.range -= bound;
            self.code -= bound;
            *p -= *p >> 5;
            Some(1)
        }
    }

    /// `n` bits of even odds, the highest first.
    fn direct(&mut self, n: u32) -> Option<usize> {
        let mut v = 0;
        for _ in 0..n {
            self.fill()?;
            self.range >>= 1;
            let one = self.code >= self.range;
            if one {
                self.code -= self.range;
            }
            v = v << 1 | usize::from(one);
        }
        Some(v)
    }

    /// A number of `n` bits, the highest first.
    fn tree(&mut self, p: &mut [u16], n: u32) -> Option<usize> {
        let mut m = 1;
        for _ in 0..n {
            m = m << 1 | self.bit(p.get_mut(m)?)?;
        }
        Some(m - (1 << n))
    }

    /// The same, the lowest bit first.
    fn reverse(&mut self, p: &mut [u16], n: u32) -> Option<usize> {
        let (mut m, mut v) = (1, 0);
        for k in 0..n {
            let one = self.bit(p.get_mut(m)?)?;
            m = m << 1 | one;
            v |= one << k;
        }
        Some(v)
    }
}

/// The length of a match less 2.
struct Lengths {
    choice: [u16; 2],
    low: [[u16; 8]; POS_STATES],
    mid: [[u16; 8]; POS_STATES],
    high: [u16; 256],
}

impl Lengths {
    fn new() -> Lengths {
        Lengths {
            choice: [HALF; 2],
            low: [[HALF; 8]; POS_STATES],
            mid: [[HALF; 8]; POS_STATES],
            high: [HALF; 256],
        }
    }

    fn read(&mut self, r: &mut Range, pos: usize) -> Option<usize> {
        if r.bit(&mut self.choice[0])? == 0 {
            return r.tree(&mut self.low[pos], 3);
        }
        if r.bit(&mut self.choice[1])? == 0 {
            return Some(8 + r.tree(&mut self.mid[pos], 3)?);
        }
        Some(16 + r.tree(&mut self.high, 8)?)
    }
}

struct Coder {
    props: u8,
    /// Bits of the literal before, of the position for a literal and for a match.
    lc: u32,
    lp: u32,
    pb: u32,
    state: usize,
    /// The last four distances, less 1.
    reps: [usize; 4],
    literals: Vec<[u16; 0x300]>,
    is_match: [[u16; POS_STATES]; STATES],
    is_rep: [u16; STATES],
    is_rep0: [u16; STATES],
    is_rep1: [u16; STATES],
    is_rep2: [u16; STATES],
    is_long: [[u16; POS_STATES]; STATES],
    slots: [[u16; 64]; 4],
    special: [u16; 128],
    align: [u16; 16],
    len: Lengths,
    rep_len: Lengths,
}

impl Coder {
    fn new(props: u8) -> Option<Coder> {
        let p = u32::from(props);
        let (lc, lp, pb) = (p % 9, p / 9 % 5, p / 45);
        if pb > 4 || lc + lp > 4 {
            return None;
        }
        Some(Coder {
            props,
            lc,
            lp,
            pb,
            state: 0,
            reps: [0; 4],
            literals: vec![[HALF; 0x300]; 1 << (lc + lp)],
            is_match: [[HALF; POS_STATES]; STATES],
            is_rep: [HALF; STATES],
            is_rep0: [HALF; STATES],
            is_rep1: [HALF; STATES],
            is_rep2: [HALF; STATES],
            is_long: [[HALF; POS_STATES]; STATES],
            slots: [[HALF; 64]; 4],
            special: [HALF; 128],
            align: [HALF; 16],
            len: Lengths::new(),
            rep_len: Lengths::new(),
        })
    }

    /// The coder as it starts, with the same properties.
    fn again(self) -> Coder {
        Coder::new(self.props).unwrap_or(self)
    }

    /// Adds the `len` bytes of a chunk to `out`, whose window starts at `start`.
    fn chunk(&mut self, b: &[u8], len: usize, start: usize, out: &mut Vec<u8>) -> Option<()> {
        let end = out.len() + len;
        let mut r = Range::new(b)?;
        while out.len() < end {
            let pos = (out.len() - start) & ((1 << self.pb) - 1);
            let s = self.state;
            if r.bit(&mut self.is_match[s][pos])? == 0 {
                self.literal(&mut r, start, out)?;
                continue;
            }
            let len = if r.bit(&mut self.is_rep[s])? == 0 {
                self.new_match(&mut r, pos)?
            } else if r.bit(&mut self.is_rep0[s])? == 0 {
                if r.bit(&mut self.is_long[s][pos])? == 0 {
                    self.state = if s < 7 { 9 } else { 11 };
                    copy(out, self.reps[0], 1)?;
                    continue;
                }
                self.repeated(&mut r, pos)?
            } else {
                let k = match r.bit(&mut self.is_rep1[s])? {
                    0 => 1,
                    _ => 2 + r.bit(&mut self.is_rep2[s])?,
                };
                self.reps[..=k].rotate_right(1);
                self.repeated(&mut r, pos)?
            };
            copy(out, self.reps[0], len.min(end - out.len()))?;
        }
        Some(())
    }

    fn literal(&mut self, r: &mut Range, start: usize, out: &mut Vec<u8>) -> Option<()> {
        let before = out[start..].last().map_or(0, |b| u32::from(*b));
        let low = (out.len() - start) & ((1 << self.lp) - 1);
        let k = low << self.lc | (before >> (8 - self.lc)) as usize;
        let p = self.literals.get_mut(k)?;
        let mut m = 1;
        if self.state >= 7 {
            // after a match the byte it would have gone on with guides the bits
            let mut like = usize::from(*out.get(out.len().checked_sub(self.reps[0] + 1)?)?);
            while m < 0x100 {
                let said = like >> 7 & 1;
                like <<= 1;
                let bit = r.bit(&mut p[(1 + said) << 8 | m])?;
                m = m << 1 | bit;
                if bit != said {
                    break;
                }
            }
        }
        while m < 0x100 {
            m = m << 1 | r.bit(&mut p[m])?;
        }
        out.push(m as u8);
        self.state = match self.state {
            0..4 => 0,
            s @ 4..10 => s - 3,
            s => s - 6,
        };
        Some(())
    }

    /// A match at a distance of its own.
    fn new_match(&mut self, r: &mut Range, pos: usize) -> Option<usize> {
        self.state = if self.state < 7 { 7 } else { 10 };
        let len = self.len.read(r, pos)?;
        let slot = r.tree(&mut self.slots[len.min(3)], 6)?;
        let distance = if slot < 4 {
            slot
        } else {
            let bits = slot as u32 / 2 - 1;
            let base = (2 | slot & 1) << bits;
            if slot < 14 {
                base + r.reverse(self.special.get_mut(base - slot..)?, bits)?
            } else {
                base + (r.direct(bits - 4)? << 4) + r.reverse(&mut self.align, 4)?
            }
        };
        self.reps.rotate_right(1);
        self.reps[0] = distance;
        Some(len + 2)
    }

    /// A match at one of the last distances.
    fn repeated(&mut self, r: &mut Range, pos: usize) -> Option<usize> {
        self.state = if self.state < 7 { 8 } else { 11 };
        Some(self.rep_len.read(r, pos)? + 2)
    }
}

/// Copies `len` bytes from `distance` + 1 before the end.
fn copy(out: &mut Vec<u8>, distance: usize, len: usize) -> Option<()> {
    let from = out.len().checked_sub(distance.checked_add(1)?)?;
    for k in from..from + len {
        out.push(out[k]);
    }
    Some(())
}

#[cfg(test)]
#[path = "lzma2_tests.rs"]
mod tests;
