//! LZRW3, the compression of the `.cdt` blocks of a Waters ion-mobility function (Ross Williams, 1991, public domain; written here from its description).
//! A 4-byte header (first byte 1: stored as it is), then groups of 16 items led by a control word, the first item in the lowest bit: a literal byte, or a
//! copy of 2 bytes (slot of the phrase table, 12 bits, and length less 3). The table is not in the stream: both sides build it from the same bytes.

const SLOTS: usize = 4096;
/// What every slot points at before the stream fills it.
const START: &[u8] = b"123456789012345678";

/// The slot of the three bytes at `p`.
fn slot(o: &[u8], p: usize) -> usize {
    let h = (u32::from(o[p]) << 8) ^ (u32::from(o[p + 1]) << 4) ^ u32::from(o[p + 2]);
    (h.wrapping_mul(40543) >> 4) as usize & (SLOTS - 1)
}

/// The `want` bytes packed in `s`; `None` when it does not hold exactly that many.
pub(super) fn unpack(s: &[u8], want: usize) -> Option<Vec<u8>> {
    if want == 0 {
        return Some(Vec::new());
    }
    let (head, mut s) = s.split_at_checked(4)?;
    if head[0] == 1 {
        return (s.len() == want).then(|| s.to_vec());
    }
    let end = START.len() + want;
    let mut o = Vec::with_capacity(end);
    o.extend_from_slice(START);
    let mut table = vec![0usize; SLOTS];
    // the literals since the last copy whose phrases are not in the table yet, 2 at most
    let mut fresh = 0;
    while o.len() < end {
        let (word, rest) = s.split_at_checked(2)?;
        let word = u16::from_le_bytes([word[0], word[1]]);
        s = rest;
        for k in 0..16 {
            if o.len() == end {
                break;
            }
            if word >> k & 1 == 0 {
                let (b, rest) = s.split_first()?;
                s = rest;
                o.push(*b);
                fresh += 1;
                if fresh == 3 {
                    let p = o.len() - 3;
                    table[slot(&o, p)] = p;
                    fresh = 2;
                }
                continue;
            }
            let (c, rest) = s.split_at_checked(2)?;
            s = rest;
            let at = usize::from(c[0] & 0xF0) << 4 | usize::from(c[1]);
            let n = usize::from(c[0] & 0x0F) + 3;
            let (from, to) = (table[at], o.len());
            if to + n > end {
                return None;
            }
            // byte by byte: a copy can run into itself
            for j in from..from + n {
                o.push(o[j]);
            }
            for p in to - fresh..to {
                table[slot(&o, p)] = p;
            }
            fresh = 0;
            table[at] = to;
        }
    }
    s.is_empty().then(|| o.split_off(START.len()))
}

#[cfg(test)]
#[path = "lzrw3_tests.rs"]
mod tests;
