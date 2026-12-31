//! The peaks of scans held in memory as the arrays an index has, with nothing written or read back: no scan rows, no metadata, no rounds. The arrays, their
//! places and their sums are those `build` gives a file of the same scans. One copy of the code for both widths of the numbers: it is in the `.wasm` that
//! finds the features, where every kB counts.

use std::io::Cursor;

use flate2::Crc;

use super::peaks::{Info, Totals};
use super::{own_table, scan_arrays, sections, Group, Offsets, ScanTable, BLOCK};
use crate::error::{Error, Result};
use crate::idxread::Section;
use crate::mzml::Spectrum;
use crate::sortc;

/// The peaks are put in parts of this fraction of a Da before each part is sorted.
const PART: f64 = 16.0;
const PARTS: usize = 32000; // up to 2000 Da

/// The part of `mz`, in the order of m/z; the last one has what is beyond the others, and NaN.
#[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)] // a cast stays inside the range of the integer, and NaN is told apart
fn part(mz: f64) -> usize {
    if mz.is_nan() {
        return PARTS - 1;
    }
    ((mz * PART) as usize).min(PARTS - 1)
}

/// What `Index` reads of a file, and how the sections that take their peaks from another one do it: `(section, table, place of the counts)`.
pub(crate) struct Memory {
    pub(crate) bytes: Vec<u8>,
    pub(crate) sections: Vec<Section>,
    pub(crate) keys: Vec<(String, usize)>,
    pub(crate) shared: Vec<(usize, usize, u64)>,
    /// The sums of the ten arrays of each section in turn: what a section holds, for `Index::whole_sums`.
    pub(crate) crcs: Vec<f64>,
}

/// The index arrays of `spectra`, one for each scan of `table` (its JSON texts are not read).
pub(crate) fn in_memory(table: &ScanTable, spectra: &[Spectrum]) -> Result<Memory> {
    let mut groups: Vec<Group> = Vec::new();
    for ((&level, &polarity), sp) in table.level.iter().zip(&table.polarity).zip(spectra) {
        let n = sp.mz.len() as u64;
        match (groups.iter_mut()).find(|g| g.level == level && g.polarity == polarity) {
            Some(g) => g.n += n,
            None => {
                let mut g = Group::nuovo(level, polarity, false);
                g.n = n;
                // the arrays in memory are never narrowed: they are written and read in the width of the section
                g.exact = [false; 2];
                groups.push(g);
            }
        }
    }
    let (mut infos, keys) = sections::sections(table, &groups);
    let size = usize::try_from(sections::layout(&mut infos)).map_err(|_| Error::memory_budget())?;
    let mut out = Cursor::new(room(size, 0u8)?);
    scan_arrays(table, &infos, &mut out)?;
    let mut bytes = out.into_inner();
    for (si, s) in infos.iter().enumerate().filter(|x| own_table(x.1)) {
        let takers = infos.iter().filter(|x| x.table == Some(si));
        peaks(s, takers, spectra, &mut bytes)?;
    }
    let shared = (0..).zip(&infos);
    Ok(Memory {
        shared: shared
            .filter_map(|(si, s)| Some((si, s.table?, s.off.before)))
            .collect(),
        crcs: infos.iter().flat_map(|s| sums(s, &infos, &bytes)).collect(),
        sections: infos.iter().map(section).collect(),
        bytes,
        keys,
    })
}

/// `n` times `v`, when there is room.
fn room<T: Clone>(n: usize, v: T) -> Result<Vec<T>> {
    let mut out = Vec::new();
    out.try_reserve_exact(n)
        .map_err(|_| Error::memory_budget())?;
    out.resize(n, v);
    Ok(out)
}

/// `v` as the element `i` of the array at `off`, of 4 or 8 bytes.
#[allow(clippy::indexing_slicing, clippy::cast_possible_truncation)] // the layout has room for every element; `f32` is what the section holds
fn put(bytes: &mut [u8], off: u64, i: usize, v: f64, f4: bool) {
    if f4 {
        let at = off as usize + i * 4;
        bytes[at..at + 4].copy_from_slice(&(v as f32).to_le_bytes());
    } else {
        let at = off as usize + i * 8;
        bytes[at..at + 8].copy_from_slice(&v.to_le_bytes());
    }
}

/// A section that takes its peaks from the table being written (`share.rs`).
struct Taker<'a> {
    off: &'a Offsets,
    /// Whether it holds each scan of the table.
    own: Vec<bool>,
    n: usize,
}

/// The peaks of section `s` by m/z, those of one m/z by scan, and what the sections `takers` need of them.
#[allow(clippy::indexing_slicing, clippy::cast_possible_truncation)] // the scans of a section are among those of the table; a part is below `PARTS`
fn peaks<'a>(
    s: &Info,
    takers: impl Iterator<Item = &'a Info>,
    spectra: &[Spectrum],
    bytes: &mut [u8],
) -> Result<()> {
    let block = BLOCK as usize;
    let (f4, off) = (s.f32, &s.off);
    let round = |v: f64| if f4 { f64::from(v as f32) } else { v };
    let mut takers: Vec<Taker> = takers
        .map(|t| Taker {
            off: &t.off,
            own: s
                .ids
                .iter()
                .map(|i| t.ids.binary_search(i).is_ok())
                .collect(),
            n: 0,
        })
        .collect();
    // where the peaks of each part start; then every peak in its part, in scan order, and each part in order of m/z
    let mut at = vec![0usize; PARTS + 1];
    for mz in s.ids.iter().flat_map(|&i| &spectra[i].mz) {
        at[part(round(*mz)) + 1] += 1;
    }
    for b in 0..PARTS {
        at[b + 1] += at[b];
    }
    let mut all = room(s.n_peaks as usize, (0f64, 0u32, 0u32))?;
    let mut next = at.clone();
    for (pos, &i) in (0u32..).zip(&s.ids) {
        for (j, &mz) in (0u32..).zip(&spectra[i].mz) {
            let mz = round(mz);
            let to = &mut next[part(mz)];
            all[*to] = (mz, pos, j);
            *to += 1;
        }
    }
    let mut totals = Totals::new(s.ids.len());
    for b in 0..PARTS {
        let one = &mut all[at[b]..at[b + 1]];
        sortc::by(one, |x, y| sortc::asc_nan_last(x.0, y.0));
        for (k, &(mz, pos, j)) in (at[b]..).zip(one.iter()) {
            let place = pos as usize;
            let y = round(spectra[s.ids[place]].intensity_f64(j as usize));
            put(bytes, off.mz, k, mz, f4);
            put(bytes, off.inten, k, y, f4);
            let p = off.pos as usize + k * 4;
            bytes[p..p + 4].copy_from_slice(&pos.to_le_bytes());
            totals.add(place, mz, y);
            if k % block == 0 {
                put(bytes, off.fence, k / block, mz, f4);
            }
            for t in &mut takers {
                if k % block == 0 {
                    let p = t.off.before as usize + k / block * 8;
                    bytes[p..p + 8].copy_from_slice(&(t.n as u64).to_le_bytes());
                }
                if t.own[place] {
                    if t.n % block == 0 {
                        put(bytes, t.off.fence, t.n / block, mz, f4);
                    }
                    t.n += 1;
                }
            }
        }
    }
    let whole = Taker {
        off,
        own: vec![true; s.ids.len()],
        n: 0,
    };
    for t in takers.iter().chain([&whole]) {
        let own = (0..t.own.len()).filter(|&k| t.own[k]);
        for (i, k) in own.enumerate() {
            put(bytes, t.off.sumint, i, totals.acc[k], false);
            put(bytes, t.off.bp_mz, i, totals.bpm[k], false);
            put(bytes, t.off.bp_inten, i, totals.bpy[k], false);
        }
    }
    Ok(())
}

/// The places of the ten arrays of a section, in the order of `Section::off`.
fn places(o: &Offsets) -> [u64; 10] {
    [
        o.rt, o.tic, o.scan_ids, o.sumint, o.bp_mz, o.bp_inten, o.fence, o.mz, o.inten, o.pos,
    ]
}

/// The CRC-32 of the ten arrays of a section, of `infos`: the peaks are those of the table they are in.
#[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)] // places and lengths in `bytes`
fn sums(s: &Info, infos: &[Info], bytes: &[u8]) -> [f64; 10] {
    let (n, w) = (s.ids.len() as u64 * 8, if s.f32 { 4 } else { 8 });
    let f = s.n_peaks.div_ceil(BLOCK) * w;
    let p = s.table.and_then(|t| infos.get(t)).unwrap_or(s).n_peaks;
    let long = [n, n, n, n, n, n, f, p * w, p * w, p * 4];
    let mut out = places(&s.off).map(|at| at as f64);
    for (sum, len) in out.iter_mut().zip(long) {
        let from = bytes.get(*sum as usize..).unwrap_or_default();
        let mut crc = Crc::new();
        crc.update(from.get(..len as usize).unwrap_or_default());
        *sum = f64::from(crc.sum());
    }
    out
}

#[allow(clippy::cast_possible_truncation)] // the fence is in memory
fn section(s: &Info) -> Section {
    Section {
        level: s.level,
        f4: s.f32,
        n_scans: s.ids.len(),
        n_peaks: s.n_peaks,
        n_fence: s.n_peaks.div_ceil(BLOCK) as usize,
        off: places(&s.off),
        view: None,
        joined: false,
    }
}
