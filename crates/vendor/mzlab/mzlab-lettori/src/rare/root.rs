//! The container of `.RHIT`: a ROOT file (CERN), whose layout is published. Big-endian records, each one a key (class, name, sizes) and the bytes of its object, deflated or not.

use super::broken;
use super::plain::File;
use mzlab_core::error::Result;
use mzlab_core::readers::Limits;
use std::io::Read;

pub const MAGIC: &[u8] = b"root";
const FORMAT: &str = "ROOT";
/// The longest header of a key this program takes: its three texts are short.
const KEY_MAX: u64 = 4096;
/// A version above it has places of 8 bytes, in a file and in a key.
const LONG_FILE: u32 = 1_000_000;
const LONG_KEY: u16 = 1000;

/// A reader of the numbers of a record, `None` past its end.
pub struct Cursor<'a>(pub &'a [u8]);

impl<'a> Cursor<'a> {
    pub fn take(&mut self, n: usize) -> Option<&'a [u8]> {
        let (a, b) = self.0.split_at_checked(n)?;
        self.0 = b;
        Some(a)
    }

    fn array<const N: usize>(&mut self) -> Option<[u8; N]> {
        self.take(N)?.try_into().ok()
    }

    pub fn u16(&mut self) -> Option<u16> {
        self.array().map(u16::from_be_bytes)
    }

    pub fn u32(&mut self) -> Option<u32> {
        self.array().map(u32::from_be_bytes)
    }

    pub fn f64(&mut self) -> Option<f64> {
        self.array().map(f64::from_be_bytes)
    }

    fn place(&mut self, long: bool) -> Option<u64> {
        match long {
            true => self.array().map(u64::from_be_bytes),
            false => self.u32().map(u64::from),
        }
    }

    pub fn text(&mut self) -> Option<&'a [u8]> {
        let n = match self.take(1)?[0] {
            255 => self.u32()? as usize,
            n => usize::from(n),
        };
        self.take(n)
    }

    /// The bytes of a base class or of a member that says its size, after its version.
    pub fn object(&mut self) -> Option<Cursor<'a>> {
        let size = self.u32()? & !0x4000_0000;
        let mut inner = Cursor(self.take(size as usize)?);
        inner.u16()?;
        Some(inner)
    }
}

struct Key {
    /// Bytes of the record, key and object; negative: a free stretch.
    record: i32,
    /// Bytes of the object once inflated.
    object: u32,
    /// Bytes of the key.
    head: u16,
    place: u64,
    found: bool,
}

/// The key at `at`; `found` when it is the object `name` of `class`.
fn key(file: &mut File, at: u64, class: &[u8], name: &[u8]) -> Result<Option<Key>> {
    let n = KEY_MAX.min(file.len.saturating_sub(at)) as usize;
    let Some(b) = file.bytes(at, n)? else {
        return Ok(None);
    };
    Ok(parse(&mut Cursor(b), class, name))
}

fn parse(c: &mut Cursor, class: &[u8], name: &[u8]) -> Option<Key> {
    let record = c.u32()? as i32;
    if record < 0 {
        return Some(Key {
            record,
            object: 0,
            head: 0,
            place: 0,
            found: false,
        });
    }
    let long = c.u16()? > LONG_KEY;
    let object = c.u32()?;
    c.u32()?; // the date
    let head = c.u16()?;
    c.u16()?; // which writing of the object it is
    let place = c.place(long)?;
    c.place(long)?;
    let found = c.text()? == class && c.text()? == name;
    Some(Key {
        record,
        object,
        head,
        place,
        found,
    })
}

/// The first record, and the list of the keys of the outer folder when the file was closed.
fn places(file: &mut File) -> Result<Option<(u64, Option<u64>)>> {
    let Some(b) = file.bytes(0, 64)? else {
        return Ok(None);
    };
    let int = |o: usize| u32::from_be_bytes(b[o..o + 4].try_into().unwrap_or_default());
    let first = u64::from(int(8));
    let folder = first + u64::from(int(if int(4) >= LONG_FILE { 36 } else { 28 }));
    let mut list = None;
    if let Some(d) = file.bytes(folder, 42)? {
        let mut c = Cursor(d);
        let long = c.u16().is_some_and(|v| v > LONG_KEY);
        c.take(16 + if long { 16 } else { 8 });
        list = c.place(long).filter(|p| *p > first);
    }
    Ok(Some((first, list)))
}

/// The object `name` of `class`, inflated: by the list of the folder, or record after record in a file that was never closed.
pub fn object(
    file: &mut File,
    class: &str,
    name: &str,
    limits: &Limits,
) -> Result<Option<Vec<u8>>> {
    let (class, name) = (class.as_bytes(), name.as_bytes());
    let Some((first, list)) = places(file)? else {
        return Ok(None);
    };
    if let Some(k) = listed(file, list, class, name)? {
        let own = key(file, k.place, class, name)?.filter(|o| o.found);
        if let Some(o) = own {
            return inflate(file, k.place, &o, limits).map(Some);
        }
    }
    let (mut at, mut last) = (first, None);
    while let Some(k) = key(file, at, class, name)? {
        let step = u64::from(k.record.unsigned_abs());
        if step < 4 {
            break;
        }
        if k.found && at + step <= file.len {
            last = Some((at, k));
        }
        at += step;
    }
    match last {
        Some((at, k)) => inflate(file, at, &k, limits).map(Some),
        None => Ok(None),
    }
}

fn listed(file: &mut File, list: Option<u64>, class: &[u8], name: &[u8]) -> Result<Option<Key>> {
    let Some(at) = list else {
        return Ok(None);
    };
    let Some(own) = key(file, at, class, name)? else {
        return Ok(None);
    };
    let mut at = at + u64::from(own.head);
    let Some(n) = file.bytes(at, 4)?.and_then(|b| Cursor(b).u32()) else {
        return Ok(None);
    };
    at += 4;
    for _ in 0..n {
        match key(file, at, class, name)? {
            Some(k) if k.found => return Ok(Some(k)),
            Some(k) if k.head > 0 => at += u64::from(k.head),
            _ => break,
        }
    }
    Ok(None)
}

fn inflate(file: &mut File, at: u64, k: &Key, limits: &Limits) -> Result<Vec<u8>> {
    let size = k.object as usize;
    limits.fits(u64::from(k.object))?;
    let packed = i64::from(k.record) - i64::from(k.head);
    let packed =
        usize::try_from(packed).map_err(|_| broken(FORMAT, "a key longer than its record"))?;
    limits.fits(packed as u64)?;
    let b = file
        .bytes(at + u64::from(k.head), packed)?
        .ok_or_else(|| broken(FORMAT, "an object is cut"))?;
    if packed >= size {
        return Ok(b[..size].to_vec());
    }
    let (mut c, mut out) = (Cursor(b), Vec::new());
    while out.len() < size {
        // the kind, a byte of its version, the bytes of the block packed and not, little-endian
        let h = c
            .take(9)
            .ok_or_else(|| broken(FORMAT, "an object is cut"))?;
        if &h[..2] != b"ZL" {
            return Err(broken(FORMAT, "a compression this program does not read"));
        }
        let n = u32::from_le_bytes([h[3], h[4], h[5], 0]) as usize;
        let block = c
            .take(n)
            .ok_or_else(|| broken(FORMAT, "an object is cut"))?;
        let before = out.len();
        flate2::read::ZlibDecoder::new(block)
            .take((size - before) as u64)
            .read_to_end(&mut out)
            .map_err(|e| broken(FORMAT, e))?;
        if out.len() == before {
            return Err(broken(FORMAT, "an empty block"));
        }
    }
    Ok(out)
}
