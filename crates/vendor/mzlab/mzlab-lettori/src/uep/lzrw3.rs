//! LZRW3 of Ross Williams (1991, public domain), the packing of every block of points: literals and copies of 3 to 18 bytes, the copies named by the place
//! of a table of 4096 that the decoder fills as the packer did. Four bytes of flag come first: 0 packed, 1 stored as it is.

const FLAG: usize = 4;
/// What the table points to before anything was written.
const START: &[u8; 18] = b"123456789012345678";
const EMPTY: u32 = u32::MAX;
const LEAST: usize = 3;

fn hash(b: &[u8]) -> usize {
    let mixed = (u32::from(b[0]) << 8) ^ (u32::from(b[1]) << 4) ^ u32::from(b[2]);
    ((40543u32.wrapping_mul(mixed) >> 4) & 0xFFF) as usize
}

/// The first `want` bytes that `b` holds packed, and where the packed part ends; `None` when it ends before them.
pub(super) fn unpack(b: &[u8], want: usize) -> Option<(Vec<u8>, usize)> {
    // a scan without points has an empty block
    if want == 0 && b.is_empty() {
        return Some((Vec::new(), 0));
    }
    match *b.first()? {
        0 => {}
        1 => {
            let end = FLAG.checked_add(want)?;
            return Some((b.get(FLAG..end)?.to_vec(), end));
        }
        _ => return None,
    }
    let mut table = [EMPTY; 4096];
    // 9 bytes of output for each byte of input is the most this packing reaches: a false size asks for no more room than that
    let mut out: Vec<u8> = Vec::with_capacity(want.min(b.len().saturating_mul(9)));
    let (mut at, mut control, mut literals) = (FLAG, 1u32, 0usize);
    while out.len() < want {
        if control == 1 {
            let pair = b.get(at..at + 2)?;
            control = 0x1_0000 | u32::from(u16::from_le_bytes([pair[0], pair[1]]));
            at += 2;
        }
        if control & 1 == 1 {
            let pair = b.get(at..at + 2)?;
            at += 2;
            let slot = (usize::from(pair[0] & 0xF0) << 4) | usize::from(pair[1]);
            let from = table[slot];
            let start = out.len();
            for i in 0..usize::from(pair[0] & 0x0F) + LEAST {
                let byte = match from {
                    EMPTY => START[i],
                    p => out[p as usize + i],
                };
                out.push(byte);
            }
            // the literals before the copy enter the table only now that the bytes after them are known
            for p in start - literals..start {
                table[hash(&out[p..])] = p as u32;
            }
            literals = 0;
            table[slot] = start as u32;
        } else {
            out.push(*b.get(at)?);
            at += 1;
            literals += 1;
            if literals == LEAST {
                let p = out.len() - LEAST;
                table[hash(&out[p..])] = p as u32;
                literals = LEAST - 1;
            }
        }
        control >>= 1;
    }
    (out.len() == want).then_some((out, at))
}
