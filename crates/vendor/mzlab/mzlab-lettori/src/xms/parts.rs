//! The directory of a `.xms` file, 50 bytes an entry (start, end, number, two times, name), and the head of the part `MSData`: how many scans, when, the name of
//! the sample, and where the segments of the method, the records of the scans and the peaks are.

use super::{broken, u16_at, u32_at};
use mzlab_core::error::Result;
use mzlab_core::readers::{Limits, Member};

/// The first bytes of a file: where its directory is, and the size of a page of the container.
pub const MAGIC: [u8; 4] = [0x1c, 0x00, 0xb0, 0x04];
/// The first entry, and the bytes of one and of the name in it.
const ENTRIES: usize = 38;
const ENTRY: usize = 50;
const NAME: std::ops::Range<usize> = 18..50;
const DIRECTORY: usize = 3238;
/// The bytes of the head of `MSData`.
const HEAD: usize = 0xA26;
/// The name of the sample in the head, two bytes a character.
const SAMPLE: std::ops::Range<usize> = 0x39E..0x59E;

pub struct Parts {
    /// The segments of the method, the records of the scans, the peaks: where each starts, and where the last ends.
    pub segments: u64,
    pub scans: u64,
    pub peaks: u64,
    pub end: u64,
    pub segment_count: u16,
    pub scan_count: u32,
    /// Start of the acquisition, in seconds from 1970, UTC.
    pub started: u32,
    pub sample: String,
    /// The text of `LogFile`, empty when it is not there.
    pub log: Vec<u8>,
}

/// The directory of a file: the name of a part gives where it starts and ends.
pub struct Directory(Vec<u8>);

impl Directory {
    pub fn read(m: &mut Member, limits: &Limits) -> Result<Directory> {
        Ok(Directory(bytes(m, 0, DIRECTORY as u64, limits)?))
    }

    /// The first part with something in it whose name, without its end marks, is `own`.
    pub fn find(&self, own: impl Fn(&[u8]) -> bool) -> Option<(u64, u64)> {
        let entries = self.0.get(ENTRIES..)?.chunks_exact(ENTRY);
        let name = |e: &[u8]| e[NAME].split(|&c| c == 0).next().is_some_and(&own);
        let place = |e: &[u8]| (u64::from(u32_at(e, 0)), u64::from(u32_at(e, 4)));
        entries.filter(|e| name(e)).map(place).find(|p| p.0 < p.1)
    }
}

/// The bytes of the file from `from` to `to`, fewer when it ends before.
pub fn bytes(m: &mut Member, from: u64, to: u64, limits: &Limits) -> Result<Vec<u8>> {
    let n = to.min(m.dim).saturating_sub(from);
    limits.fits(n)?;
    let mut out = vec![0; n as usize];
    if n > 0 {
        m.data.read_at(from, &mut out)?;
    }
    Ok(out)
}

/// Text of two bytes a character, up to its end mark.
pub fn wide(b: &[u8]) -> String {
    let units = b.chunks_exact(2).map(|c| u16::from_le_bytes([c[0], c[1]]));
    let text: Vec<u16> = units.take_while(|&u| u != 0).collect();
    String::from_utf16_lossy(&text).trim().to_string()
}

impl Parts {
    pub fn read(m: &mut Member, limits: &Limits) -> Result<Parts> {
        let directory = Directory::read(m, limits)?;
        let find = |name: &[u8]| directory.find(|n| n == name);
        let (from, end) = find(b"MSData").ok_or_else(|| broken("no part MSData"))?;
        let head = bytes(m, from, from + HEAD as u64, limits)?;
        if head.len() < HEAD {
            return Err(broken("the file ends before its scans"));
        }
        let place = |at: usize| from + u64::from(u32_at(&head, at));
        let (segments, scans, peaks) = (place(0xA0E), place(0xA16), place(0xA1E));
        if !(from < segments && segments <= scans && scans <= peaks && peaks <= end) {
            return Err(broken("the parts of MSData do not follow one another"));
        }
        let log = match find(b"LogFile") {
            Some((from, to)) => bytes(m, from, to, limits)?,
            None => Vec::new(),
        };
        Ok(Parts {
            segments,
            scans,
            peaks,
            end,
            segment_count: u16_at(&head, 0x28),
            scan_count: u32_at(&head, 0x2E),
            started: u32_at(&head, 0x20),
            sample: wide(&head[SAMPLE]),
            log,
        })
    }
}
