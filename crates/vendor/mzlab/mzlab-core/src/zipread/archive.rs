//! A zip that is itself the file of a run (`.cmbx`, `.dx`): its files are read one at a time, and a copy cut short gives those before the cut, the last one as far
//! as it goes. The list of the files is at the end of a zip, so a cut copy has lost it: they are then found by the header each one has before it.

pub mod seek;

use std::cell::RefCell;
use std::rc::Rc;

use super::{bad, entry::data_start, Entry, DEFLATE};
use crate::error::Result;
use crate::idxread::ReadAt;
use crate::pack_read::FileSink;
use crate::readers::Limits;

mod random;
use random::{Packed, Stored};

/// What starts each file, and the bytes before its name.
const LOCAL: [u8; 4] = *b"PK\x03\x04";
const LOCAL_HEAD: usize = 30;

/// The bytes of an archive, also held by its files read at any offset.
type Shared = Rc<RefCell<Box<dyn ReadAt>>>;

/// A file of an archive read at any offset.
pub struct Opened {
    pub data: Box<dyn ReadAt>,
    pub len: u64,
    /// It has the bytes and the checksum its archive declares. A stored file is not summed.
    pub whole: bool,
}

/// An archive and the files in it.
pub struct Archive {
    data: Shared,
    len: u64,
    limits: Limits,
    pub entries: Vec<Entry>,
    /// Its list of the files was read: without it (a cut copy) there are only those before the cut.
    pub listed: bool,
}

/// The bytes of an entry, kept also when its end is damaged.
#[derive(Default)]
struct Held(Vec<u8>);

impl FileSink for Held {
    fn exists(&mut self, _path: &str) -> Result<bool> {
        Ok(false)
    }
    fn begin(&mut self, _path: &str) -> Result<()> {
        Ok(())
    }
    fn write(&mut self, bytes: &[u8]) -> Result<()> {
        self.0.extend_from_slice(bytes);
        Ok(())
    }
    fn end(&mut self, _keep: bool) -> Result<()> {
        Ok(())
    }
}

impl Archive {
    pub fn open(mut data: Box<dyn ReadAt>, len: u64, limits: &Limits) -> Result<Archive> {
        let (entries, listed) = entries(&mut *data, len, limits)?;
        Ok(Archive {
            data: Rc::new(RefCell::new(data)),
            len,
            limits: *limits,
            entries,
            listed,
        })
    }

    /// The bytes of `e` and whether they are whole.
    pub fn read(&mut self, e: &Entry) -> Result<(Vec<u8>, bool)> {
        self.limits.fits(e.size)?;
        let mut held = Held::default();
        let data = &mut **self.data.borrow_mut();
        // the last file of a cut copy ends with the copy
        let there = self.len.saturating_sub(e.offset);
        let whole = super::extract(data, self.len, e, &e.name, &mut held);
        if whole.is_err() && held.0.is_empty() && there > 0 {
            let packed = there.saturating_sub((LOCAL_HEAD + e.name.len()) as u64);
            let cut = Entry {
                csize: e.csize.min(packed),
                ..e.clone()
            };
            let _ = super::extract(data, self.len, &cut, &e.name, &mut held);
        }
        Ok((held.0, whole.is_ok()))
    }

    /// `e` read at any offset, for a file too big to hold. The last file of a cut copy ends with the copy.
    pub fn open_file(&self, e: &Entry) -> Result<Opened> {
        // its bytes may end with the copy: only its header must be there
        let head = Entry {
            csize: 0,
            ..e.clone()
        };
        let start = data_start(&mut **self.data.borrow_mut(), self.len, &head)?;
        let there = e.csize.min(self.len.saturating_sub(start));
        let src = Stored {
            src: Rc::clone(&self.data),
            start,
            len: there,
        };
        let (data, len, whole): (Box<dyn ReadAt>, u64, bool) = match e.method {
            0 => (Box::new(src), there, true),
            DEFLATE => {
                let (file, whole) = Packed::open(src, e.size, e.crc)?;
                let len = file.size;
                (Box::new(file), len, whole)
            }
            m => return Err(bad(&format!("method {m}"))),
        };
        Ok(Opened {
            data,
            len,
            whole: whole && there == e.csize,
        })
    }
}

/// The files of a zip, and whether they come from its list: a cut copy has lost it, and gives those before the cut.
pub fn entries(data: &mut dyn ReadAt, len: u64, limits: &Limits) -> Result<(Vec<Entry>, bool)> {
    match super::list(data, len) {
        Ok(all) => Ok((all, true)),
        Err(e) => {
            let found = walk(data, len, limits);
            if found.is_empty() {
                return Err(e);
            }
            Ok((found, false))
        }
    }
}

/// The files of a zip without its list, from the header each one has before it.
fn walk(data: &mut dyn ReadAt, len: u64, limits: &Limits) -> Vec<Entry> {
    let mut out = Vec::new();
    let mut at = 0u64;
    while out.len() < limits.entries && at + LOCAL_HEAD as u64 <= len {
        let mut h = [0; LOCAL_HEAD];
        if data.read_at(at, &mut h).is_err() || h[..4] != LOCAL {
            break;
        }
        let two = |k: usize| u16::from_le_bytes([h[k], h[k + 1]]);
        let four = |k: usize| u32::from_le_bytes([h[k], h[k + 1], h[k + 2], h[k + 3]]);
        let (packed, size) = (u64::from(four(18)), u64::from(four(22)));
        let mut name = vec![0; usize::from(two(26))];
        // the packed size is after the data: where the next file starts is not known, and this one is the last if its own size is here
        let last = two(6) & 8 != 0;
        if last && size == 0 {
            break;
        }
        let packed = if last { len - at } else { packed };
        if data.read_at(at + LOCAL_HEAD as u64, &mut name).is_err() {
            break;
        }
        out.push(Entry {
            name: String::from_utf8_lossy(&name).replace('\\', "/"),
            method: two(8),
            csize: packed,
            size,
            crc: four(14),
            offset: at,
        });
        if last {
            break;
        }
        at += (LOCAL_HEAD + name.len()) as u64 + u64::from(two(28)) + packed;
    }
    out
}
