//! Minimal reader of OLE2 compound files (the container of Analyst `.wiff` and `.dam` files): `mzlab/reader/ole.py`.
//! Only what is needed to list and read streams; the file is held in memory (`open`) or read by sector on demand (`open_at`: a `.wiff` of hundreds of MB
//! whose streams are mostly a detector trace nobody asked for; only the FAT, directory and mini stream are held). Every chain and walk is bounded by the bytes
//! present and by `Limits` (bytes, directory entries, storage depth), so a damaged or hostile header costs at most a linear pass over the file.

use crate::error::{Error, Result};
use crate::idxread::ReadAt;
use crate::readers::Limits;

use chain::Src;

const END: u32 = 0xFFFF_FFFE;
const FREE: u32 = 0xFFFF_FFFF;

impl Ole {
    /// `name` is the file name, only for the error of a file that is not OLE2. `limits`: the bytes of the file, the directory entries and the
    /// nesting of storages it may ask for (`error.fixedLimit`, `err.dam.unreadable` past them).
    pub fn open(data: Vec<u8>, name: &str, limits: &Limits) -> Result<Ole> {
        if data.len() as u64 > limits.byte {
            return Err(Error::fixed_limit("OLE file", limits.byte));
        }
        let len = data.len() as u64;
        Self::build(
            Src(std::cell::RefCell::new(Box::new(data)), len),
            name,
            limits,
            false,
        )
    }

    /// `open` of a copy that may be cut short: a FAT sector past the end leaves its chains open instead of refusing the file, and `cut_short` counts it.
    /// A copy of the right length whose end was never written (zeros where the FAT has sectors in use) ends where its zeros start.
    pub fn open_cut(mut data: Vec<u8>, name: &str, limits: &Limits) -> Result<Ole> {
        if data.len() as u64 > limits.byte {
            return Err(Error::fixed_limit("OLE file", limits.byte));
        }
        let len = data.len() as u64;
        let end = blank::written(&mut data, len);
        let build = |src: Box<dyn ReadAt>, len: u64| {
            Self::build(Src(std::cell::RefCell::new(src), len), name, limits, true)
        };
        if end == len {
            return build(Box::new(data), len);
        }
        // up to the end of the last sector with something in it first: a whole file whose last sectors are free ones is not a cut copy
        let o = build(Box::new(data), end.next_multiple_of(blank::STEP).min(len))?;
        let (cut, src) = (o.cut_short().is_some(), o.src.0.into_inner());
        let mut o = build(src, if cut { end } else { len })?;
        o.blank = len - o.src.len();
        Ok(o)
    }

    /// `open` over `len` bytes read at offsets: only the FAT, the directory, the mini FAT and the mini stream are held (bounded by `limits.byte`), a stream is
    /// read when it is asked for. The same errors and the same stream bytes as `open` of the whole file.
    pub fn open_at(src: Box<dyn ReadAt>, len: u64, name: &str, limits: &Limits) -> Result<Ole> {
        Self::build(Src(std::cell::RefCell::new(src), len), name, limits, false)
    }

    fn build(src: Src, name: &str, limits: &Limits, cut: bool) -> Result<Ole> {
        let data = src.read(0, 512);
        if !matches!(
            data.get(..8),
            Some([0xD0, 0xCF, 0x11, 0xE0, 0xA1, 0xB1, 0x1A, 0xE1])
        ) {
            return Err(Error::new("err.file.notDam").with("name", name));
        }
        // the standard allows sectors of 512 or 4096 bytes and mini sectors of 64: anything else is a damaged or hostile header
        let (ss_shift, mss_shift) = (u16_at(&data, 0x1E)?, u16_at(&data, 0x20)?);
        if !matches!(ss_shift, 9 | 12) || mss_shift != 6 {
            return Err(Error::new("err.file.notDam").with("name", name));
        }
        let (ss, mss) = (1usize << ss_shift, 1usize << mss_shift);
        let (n_fat, dir0, cutoff) = (
            u32_at(&data, 0x2C)?,
            u32_at(&data, 0x30)?,
            u32_at(&data, 0x38)?,
        );
        let (mfat0, dif0, n_dif) = (
            u32_at(&data, 0x3C)?,
            u32_at(&data, 0x44)?,
            u32_at(&data, 0x48)?,
        );
        let mut o = Ole {
            src,
            sha1: Default::default(),
            last_big: Default::default(),
            ss,
            mss,
            cutoff,
            fat: vec![],
            dir: vec![],
            ministream: vec![],
            mini_holes: vec![],
            minifat: vec![],
            streams: vec![],
            long_heads: false,
            added: None,
            hole: 0,
            unlisted: false,
            blank: 0,
        };
        let mut difat: Vec<u32> = (0..109)
            .map(|i| u32_at(&data, 0x4C + 4 * i))
            .collect::<Result<_>>()?;
        let mut s = dif0;
        // a chain of DIFAT sectors is at most as long as the file has sectors, and never visits a sector twice (a loop would grow `difat` for ever)
        let mut visited = std::collections::HashSet::new();
        for _ in 0..(n_dif as usize).min(o.len() / ss) {
            if s >= END || !visited.insert(s) {
                break;
            }
            let sec = o.table_sector(s, cut);
            for i in 0..ss / 4 - 1 {
                difat.push(u32_at(&sec, 4 * i)?);
            }
            s = u32_at(&sec, ss - 4)?;
        }
        // a FAT sector is listed once: listing one again would make the FAT as large as the DIFAT, which the file does not bound
        let mut fat_sectors = std::collections::HashSet::new();
        for &sid in difat.iter().take(n_fat as usize) {
            if sid == END || sid == FREE || !fat_sectors.insert(sid) {
                continue;
            }
            let sec = o.table_sector(sid, cut);
            for i in 0..ss / 4 {
                o.fat.push(u32_at(&sec, 4 * i)?);
            }
        }
        let held = usize::try_from(limits.byte).unwrap_or(usize::MAX);
        o.dir = o.parse_dir(dir0, limits, cut)?;
        o.unlisted = o.hole > 0;
        let root = o.dir.first().cloned().ok_or_else(bad)?;
        o.load_mini(&root, mfat0, held)?;
        o.streams = o.paths(limits)?;
        o.as_usual_files();
        Ok(o)
    }

    fn parse_dir(&mut self, start: u32, limits: &Limits, cut: bool) -> Result<Vec<Entry>> {
        let raw = self.dir_bytes(
            start,
            usize::try_from(limits.byte).unwrap_or(usize::MAX),
            cut,
        );
        limits.ok_entries((raw.len() / 128) as u64)?;
        Ok(raw
            .chunks_exact(128)
            .map(|e| {
                let b = |a: usize| e.get(a).copied().unwrap_or(0);
                // up to the zero that ends the name, not by the length at 0x40, which only repeats it: a damaged length would hide the entry and all under it
                let units: Vec<u16> = (0..32)
                    .map(|i| u16::from_le_bytes([b(2 * i), b(2 * i + 1)]))
                    .take_while(|&u| u != 0)
                    .collect();
                let w = |a: usize| u32::from_le_bytes([b(a), b(a + 1), b(a + 2), b(a + 3)]);
                Entry {
                    name: String::from_utf16_lossy(&units),
                    typ: b(0x42),
                    left: w(0x44),
                    right: w(0x48),
                    child: w(0x4C),
                    start: w(0x74),
                    size: w(0x78),
                }
            })
            .collect())
    }

    /// `(path, directory index)` of every stream, in the order of an in-order walk of the directory tree (left, entry, children, right). Iterative, with
    /// each entry visited once: a directory that loops, or a chain of 131 000 entries, costs neither stack nor quadratic time. Storages nested deeper
    /// than `limits.profondita` are refused: each level copies the path above it, so an unbounded nesting would cost the square of the entries.
    fn paths(&self, limits: &Limits) -> Result<Vec<(String, usize)>> {
        enum Todo {
            Visit(u32, Vec<String>),
            Emit(u32, Vec<String>),
            Right(u32, Vec<String>),
        }
        let mut seen = vec![false; self.dir.len()];
        let mut out = Vec::new();
        let mut stack = vec![Todo::Visit(
            self.dir.first().map_or(END, |e| e.child),
            Vec::new(),
        )];
        while let Some(t) = stack.pop() {
            match t {
                Todo::Visit(idx, prefix) => {
                    let (Some(e), Some(done)) =
                        (self.dir.get(idx as usize), seen.get_mut(idx as usize))
                    else {
                        continue;
                    };
                    if std::mem::replace(done, true) {
                        continue;
                    }
                    // pushed in reverse: left first, then the entry, then its right sibling
                    stack.push(Todo::Right(e.right, prefix.clone()));
                    stack.push(Todo::Emit(idx, prefix.clone()));
                    stack.push(Todo::Visit(e.left, prefix));
                }
                Todo::Emit(idx, prefix) => {
                    let Some(e) = self.dir.get(idx as usize) else {
                        continue;
                    };
                    let mut p = prefix;
                    if !e.name.is_empty() {
                        p.push(e.name.clone());
                    }
                    if e.typ == 2 {
                        out.push((p.join("/"), idx as usize));
                    } else if e.typ == 1 {
                        limits.profondita_ok(p.len())?;
                        stack.push(Todo::Visit(e.child, p));
                    }
                }
                Todo::Right(idx, prefix) => stack.push(Todo::Visit(idx, prefix)),
            }
        }
        Ok(out)
    }

    /// Paths of all the streams.
    pub fn paths_list(&self) -> impl Iterator<Item = &str> {
        self.streams.iter().map(|(p, _)| p.as_str())
    }

    /// The bytes the file needs to hold every sector its FAT marks as used, when it is shorter (a copy cut short): the streams of the missing
    /// sectors would read empty, so a container that lists no sample is told as cut, not as empty.
    pub fn cut_short(&self) -> Option<u64> {
        let used = self.fat.iter().rposition(|&v| v != FREE)?;
        let need = (used as u64 + 2).saturating_mul(self.ss as u64);
        let len = self.src.len();
        (self.hole > len || need > len + self.ss as u64 - 1).then_some(need.max(self.hole))
    }

    /// The entries of the directory that damage puts out of reach: no other entry leads to them, their type does not exist or their name has a character no
    /// instrument program writes. 0 for every sound file.
    pub fn damaged_entries(&self) -> usize {
        let mut seen = vec![false; self.dir.len()];
        let mut stack: Vec<u32> = self.dir.first().map(|r| r.child).into_iter().collect();
        while let Some(i) = stack.pop().map(|i| i as usize) {
            if let (Some(e), Some(done @ false)) = (self.dir.get(i), seen.get_mut(i)) {
                *done = true;
                stack.extend([e.left, e.right]);
                stack.extend((e.typ == 1).then_some(e.child));
            }
        }
        let lost = |&(e, &seen): &(&Entry, &bool)| match e.typ {
            0 => seen,
            1 | 2 => !seen || !e.name.is_ascii(),
            _ => true,
        };
        self.dir.iter().zip(&seen).skip(1).filter(lost).count()
    }

    /// How many streams of a copy cut short lose bytes: a stream whose chain runs past the end of the file, or whose mini sectors lie past the end of the mini
    /// stream. The chains are walked in the FAT, no stream is read, so the pass costs one step per sector. 0 for a whole file.
    pub fn lost_streams(&self) -> usize {
        self.streams
            .iter()
            .filter(|(_, i)| self.lost_at(*i))
            .count()
    }

    /// True when the stream at `path` of a copy cut short loses bytes (`lost_streams` for one stream); false for a path that is not a stream.
    pub fn is_lost(&self, path: &str) -> bool {
        self.streams
            .iter()
            .rev()
            .find(|(p, _)| p == path)
            .is_some_and(|(_, i)| self.lost_at(*i))
    }

    /// True when the copy does not hold the stream at `path` whole: it loses bytes, or the directory no longer lists it.
    pub fn is_gone(&self, path: &str) -> bool {
        self.size_of(path).is_none() || self.is_lost(path)
    }

    /// The bytes the directory gives for the stream at `path`; `read` gives fewer of a copy cut short.
    pub fn size_of(&self, path: &str) -> Option<u64> {
        let (_, i) = self.streams.iter().rev().find(|(p, _)| p == path)?;
        Some(u64::from(self.dir.get(*i)?.size))
    }

    fn lost_at(&self, i: usize) -> bool {
        let Some(e) = self.dir.get(i).filter(|e| e.size > 0) else {
            return false;
        };
        // a chain that ends before the bytes of its stream: in a copy cut short its next sectors were in a table that is past the end
        let early = |sectors: usize, unit: usize| {
            sectors.saturating_mul(unit) < e.size as usize && self.cut_short().is_some()
        };
        if e.size < self.cutoff {
            let mut sid = e.start;
            for n in 0..=self.minifat.len() {
                if sid >= END {
                    return early(n, self.mss);
                }
                // the padding after the last bytes of the stream may be missing
                let used = (e.size as usize).saturating_sub(n.saturating_mul(self.mss));
                if self.mini_sector(sid).0.len() < used.min(self.mss) {
                    return true;
                }
                sid = self.minifat.get(sid as usize).copied().unwrap_or(END);
            }
            return false;
        }
        let file = self.src.len();
        let bound = self.fat.len().min(self.len() / self.ss) + 1;
        let (mut sid, mut n) = (e.start, 0);
        while sid < END && n <= bound {
            if (u64::from(sid) + 2).saturating_mul(self.ss as u64) > file {
                return true;
            }
            sid = self.fat.get(sid as usize).copied().unwrap_or(END);
            n += 1;
        }
        early(n, self.ss)
    }

    /// Takes the SHA-1 of the whole file (lower-case hex) from the caller, who already has it, instead of reading the file for it.
    pub fn with_sha1(self, sha1: Option<String>) -> Ole {
        *self.sha1.borrow_mut() = sha1;
        self
    }

    /// Bytes of the container file.
    pub fn byte_len(&self) -> u64 {
        self.src.len() + self.blank
    }

    /// Bytes of the container file before the end that was never written: all of them for every other file.
    pub fn held_len(&self) -> u64 {
        self.src.len()
    }

    /// True when a part of the FAT or of the directory is past the end of the copy: a stream that is not listed may have been there.
    pub fn tables_lost(&self) -> bool {
        self.unlisted
    }

    /// The zeros at the end of a copy that was not written to its end, 0 for every other file.
    pub fn blank_end(&self) -> u64 {
        self.blank
    }

    /// SHA-1 (lower-case hex) of the whole container file.
    pub fn sha1_hex(&self) -> String {
        if let Some(h) = self.sha1.borrow().as_ref() {
            return h.clone();
        }
        let h = crate::method::sha1_dyn(&mut **self.src.0.borrow_mut(), self.byte_len())
            .unwrap_or_default();
        *self.sha1.borrow_mut() = Some(h.clone());
        h
    }

    pub fn has(&self, path: &str) -> bool {
        self.streams.iter().any(|(p, _)| p == path) || self.added.iter().any(|(p, _)| p == path)
    }

    /// The bytes of a stream (`None` when the path is not one). A later stream of the same path wins, as in a Python dict.
    pub fn read(&self, path: &str) -> Option<Vec<u8>> {
        if let Some((p, b)) = self.last_big.borrow().as_ref()
            && p == path
        {
            return Some(b.clone());
        }
        if let Some((_, b)) = self.added.as_ref().filter(|(p, _)| p == path) {
            return Some(b.clone());
        }
        let mut b = self.read_stream(path)?;
        self.trim_head(path, &mut b);
        if b.len() >= 1 << 20 {
            *self.last_big.borrow_mut() = Some((path.to_string(), b.clone()));
        }
        Some(b)
    }

    /// The bytes of mini sector `sid` the file holds, and whether some are missing.
    fn mini_sector(&self, sid: u32) -> (&[u8], bool) {
        let a = (sid as usize).saturating_mul(self.mss);
        let whole = a.saturating_add(self.mss);
        let held = self
            .mini_holes
            .iter()
            .find(|h| h.start < whole && a < h.end)
            .map_or(whole, |h| h.start.max(a))
            .min(self.ministream.len());
        let part = self.ministream.get(a..held).unwrap_or_default();
        (part, held < whole)
    }

    fn read_stream(&self, path: &str) -> Option<Vec<u8>> {
        let e = self
            .dir
            .get(self.streams.iter().rev().find(|(p, _)| p == path)?.1)?;
        let size = e.size as usize;
        if e.size < self.cutoff {
            // the chain stops at the size of the stream: a mini FAT that loops would otherwise copy 64 bytes per entry, 16 times the file
            let (mut out, mut sid, mut n) = (Vec::new(), e.start, 0);
            while sid < END && out.len() < size && n < self.minifat.len() + 1 {
                let (part, short) = self.mini_sector(sid);
                out.extend_from_slice(part);
                if short {
                    break; // the sectors after it would take its place
                }
                sid = self.minifat.get(sid as usize).copied().unwrap_or(END);
                n += 1;
            }
            out.truncate(size);
            return Some(out);
        }
        let mut b = self.chain_bytes(e.start, size);
        b.truncate(size);
        Some(b)
    }
}

mod blank;
mod chain;
mod cut;
mod heads;
#[cfg(feature = "wiffwrite")]
mod inventory;
#[cfg(feature = "wiffwrite")]
pub use inventory::{DirMeta, Info};

pub use blank::written;

#[cfg(test)]
mod mini_tests;
#[cfg(test)]
mod tests;

#[derive(Debug, Clone)]
struct Entry {
    name: String,
    typ: u8,
    left: u32,
    right: u32,
    child: u32,
    start: u32,
    size: u32,
}

pub struct Ole {
    src: Src,
    sha1: std::cell::RefCell<Option<String>>,
    /// The last stream of a megabyte or more that `read` gave: the DAD is asked for by the identity, the losses and the chromatograms of one injection.
    last_big: std::cell::RefCell<Option<(String, Vec<u8>)>>,
    ss: usize,
    mss: usize,
    cutoff: u32,
    fat: Vec<u32>,
    dir: Vec<Entry>,
    ministream: Vec<u8>,
    /// The ranges of `ministream` that lie past the end of a copy cut short.
    mini_holes: Vec<std::ops::Range<usize>>,
    minifat: Vec<u32>,
    /// Path of every stream (`Dir/Sub/Name`) with its directory entry, in the order of the tree walk.
    streams: Vec<(String, usize)>,
    long_heads: bool,
    /// A stream added by the reader (`add_stream`).
    added: Option<(String, Vec<u8>)>,
    /// The bytes the file needs to hold the farthest sector of its tables (DIFAT, FAT, directory) that is past its end; 0 when they are all there.
    hole: u64,
    /// A part of the FAT or of the directory is not in the copy.
    unlisted: bool,
    /// Bytes of zeros after the end of a copy that was not written to its end (`open_cut`).
    blank: u64,
}

fn u16_at(d: &[u8], at: usize) -> Result<u16> {
    d.get(at..at + 2)
        .and_then(|b| b.try_into().ok())
        .map(u16::from_le_bytes)
        .ok_or_else(bad)
}

fn u32_at(d: &[u8], at: usize) -> Result<u32> {
    d.get(at..at + 4)
        .and_then(|b| b.try_into().ok())
        .map(u32::from_le_bytes)
        .ok_or_else(bad)
}

fn bad() -> Error {
    Error::new("err.dam.unreadable").with("message", "truncated or damaged OLE2 file")
}
