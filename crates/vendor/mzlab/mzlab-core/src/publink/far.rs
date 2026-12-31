//! An archive that stays where it is (a public record, docs/agenti/public-link.md): what its directory says, which bytes hold the entries asked for, and the small archive those
//! bytes make with a directory of their own, which opens like any other `.zip`. No network here: the caller reads the bytes.

use crate::error::Result;
use crate::idxread::ReadAt;
use crate::zipread::Entry;

/// Bytes between two entries that are read and thrown away rather than asked for in a second request.
const GAP: u64 = 1 << 20;

#[derive(Clone, Debug)]
pub struct Far {
    pub len: u64,
    /// The files of the archive under the names mzLab gives them (`bare.rs`).
    pub entries: Vec<Entry>,
    /// Where the bytes of each entry end at the latest: the next entry, or the directory.
    ends: Vec<u64>,
}

/// The bytes of the archive to copy one after the other, as (from, to), and what follows them to make an archive.
#[derive(Debug, PartialEq)]
pub struct Cut {
    pub spans: Vec<(u64, u64)>,
    pub tail: Vec<u8>,
}

impl Far {
    /// `archive` is the name of the file, `len` its size.
    pub fn read(src: &mut dyn ReadAt, len: u64, archive: &str) -> Result<Far> {
        let (entries, dir) = Entry::all(src, len, archive)?;
        let mut at: Vec<u64> = entries.iter().map(|e| e.offset).collect();
        crate::sortc::slice_ord(&mut at);
        let end = |e: &Entry| {
            let next = at.get(at.partition_point(|&o| o <= e.offset));
            next.copied()
                .unwrap_or(dir)
                .max(e.offset.saturating_add(30 + e.csize))
                .min(len)
        };
        let ends = entries.iter().map(end).collect();
        Ok(Far { len, entries, ends })
    }

    /// The entries `picks` as an archive of their own.
    pub fn cut(&self, picks: &[usize]) -> Cut {
        let mut picks: Vec<usize> = picks.to_vec();
        crate::sortc::slice_by_key(&mut picks, |&i| self.entries[i].offset);
        let (mut spans, mut dir) = (Vec::<(u64, u64)>::new(), Vec::new());
        // bytes copied before the span under way
        let mut before = 0;
        for &i in &picks {
            let (e, end) = (&self.entries[i], self.ends[i]);
            match spans.last_mut() {
                Some(s) if e.offset <= s.1.saturating_add(GAP) => s.1 = s.1.max(end),
                last => {
                    before += last.map_or(0, |s| s.1 - s.0);
                    spans.push((e.offset, end));
                }
            }
            let from = spans.last().map_or(0, |s| s.0);
            header(&mut dir, e, before + e.offset - from);
        }
        let bytes = spans.iter().map(|s| s.1 - s.0).sum();
        end_record(&mut dir, picks.len() as u64, bytes);
        Cut { spans, tail: dir }
    }
}

fn put(o: &mut Vec<u8>, v: u64, n: usize) {
    o.extend_from_slice(&v.to_le_bytes()[..n]);
}

/// The directory entry of `e`, its bytes at `offset`; always in the ZIP64 form, which has no limit of size.
fn header(o: &mut Vec<u8>, e: &Entry, offset: u64) {
    put(o, 0x0201_4B50, 4);
    // written by and needed: 4.5 (ZIP64); the name is UTF-8
    for v in [45, 45, 0x800, u64::from(e.method), 0, 0x21] {
        put(o, v, 2);
    }
    put(o, u64::from(e.crc), 4);
    put(o, u64::from(u32::MAX), 4);
    put(o, u64::from(u32::MAX), 4);
    for v in [e.name.len() as u64, 28, 0, 0, 0] {
        put(o, v, 2);
    }
    put(o, 0, 4);
    put(o, u64::from(u32::MAX), 4);
    o.extend_from_slice(e.name.as_bytes());
    put(o, 1, 2);
    put(o, 24, 2);
    for v in [e.size, e.csize, offset] {
        put(o, v, 8);
    }
}

/// The ZIP64 end of an archive whose directory `o`, of `n` entries, starts at `at`.
fn end_record(o: &mut Vec<u8>, n: u64, at: u64) {
    let size = o.len() as u64;
    put(o, 0x0606_4B50, 4);
    put(o, 44, 8);
    put(o, 45, 2);
    put(o, 45, 2);
    put(o, 0, 8);
    for v in [n, n, size, at] {
        put(o, v, 8);
    }
    put(o, 0x0706_4B50, 4);
    put(o, 0, 4);
    put(o, at + size, 8);
    put(o, 1, 4);
    put(o, 0x0605_4B50, 4);
    put(o, 0, 4);
    put(o, 0xFFFF_FFFF, 4);
    put(o, u64::MAX, 8);
    put(o, 0, 2);
}
