//! The names in the directory of an OLE2 container, read from a few sectors of the file (never the whole of it): what `riconosci` looks at, so that a Shimadzu file is told by its storages
//! (`GCMS Raw Data`, `Mass Raw Data`, `TLM Raw Data`, `QTFL RawData`) and not by its extension.

use mzlab_core::ole::written;
use mzlab_core::readers::Member;

const MAGIC: [u8; 8] = [0xD0, 0xCF, 0x11, 0xE0, 0xA1, 0xB1, 0x1A, 0xE1];
/// The most directory sectors followed (each holds 4 or 32 entries).
const MAX_SECTORS: usize = 256;
/// The first FAT sectors the header lists.
const DIFAT: usize = 109;

fn u32_at(b: &[u8], at: usize) -> Option<u32> {
    Some(u32::from_le_bytes(b.get(at..at + 4)?.try_into().ok()?))
}

/// Sector `id` of a file that holds `len` bytes.
fn sector(m: &mut Member, len: u64, ss: usize, id: u32) -> Option<Vec<u8>> {
    let off = (u64::from(id) + 1).checked_mul(ss as u64)?;
    if off + ss as u64 > len {
        return None;
    }
    let mut b = vec![0u8; ss];
    m.data.read_at(off, &mut b).ok()?;
    Some(b)
}

/// Whether the member starts as an OLE2 container.
pub(super) fn ole(m: &mut Member) -> bool {
    let mut h = [0u8; 8];
    m.dim >= 8 && m.data.read_at(0, &mut h).is_ok() && h == MAGIC
}

/// The names of the entries (storages and streams) of the file, `None` when it is not an OLE2 container or its directory cannot be followed.
pub(super) fn names(m: &mut Member) -> Option<Vec<String>> {
    listed(m).map(|l| l.0)
}

/// `names`, and the bytes the file needs to hold the sectors of the directory that are past its end (0 when they are all there): the names of a copy cut short are
/// the ones of the sectors it holds.
pub(super) fn listed(m: &mut Member) -> Option<(Vec<String>, u64)> {
    let mut h = [0u8; 512];
    if m.dim < 512 || m.data.read_at(0, &mut h).is_err() || h[..8] != MAGIC {
        return None;
    }
    let ss = match u16::from_le_bytes([h[0x1E], h[0x1F]]) {
        9 => 512,
        12 => 4096,
        _ => return None,
    };
    let per = ss / 4;
    // the zeros of a copy that was not written to its end are no sectors
    let len = written(&mut m.data, m.dim).next_multiple_of(ss as u64);
    let len = len.min(m.dim);
    let mut dir = u32_at(&h, 0x30)?;
    let mut fat: Vec<Option<Vec<u8>>> = vec![None; DIFAT];
    let (mut out, mut need) = (Vec::new(), 0);
    let end = |id: u32| (u64::from(id) + 2) * ss as u64;
    for _ in 0..MAX_SECTORS {
        if dir >= 0xFFFF_FFFA {
            break;
        }
        let s = sector(m, len, ss, dir);
        if s.is_none() {
            need = end(dir).max(need);
        }
        for e in s.iter().flat_map(|s| s.chunks_exact(128)) {
            let len = usize::from(u16::from_le_bytes([e[64], e[65]])).min(64);
            if len >= 2 && matches!(e[66], 1 | 2 | 5) {
                let u: Vec<u16> = e[..len - 2]
                    .chunks_exact(2)
                    .map(|c| u16::from_le_bytes([c[0], c[1]]))
                    .collect();
                out.push(String::from_utf16_lossy(&u));
            }
        }
        let (fi, at) = ((dir as usize) / per, (dir as usize) % per);
        if fi >= DIFAT {
            break;
        }
        if fat[fi].is_none() {
            let sid = u32_at(&h, 0x4C + 4 * fi)?;
            fat[fi] = sector(m, len, ss, sid);
            if fat[fi].is_none() {
                need = end(sid).max(need);
                break;
            }
        }
        dir = u32_at(fat[fi].as_ref()?, 4 * at)?;
    }
    (!out.is_empty()).then_some((out, need))
}
