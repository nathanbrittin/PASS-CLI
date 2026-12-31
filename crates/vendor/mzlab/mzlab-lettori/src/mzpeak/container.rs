//! The members of an mzPeak archive: an uncompressed ZIP (read by its central directory) or an unpacked folder (each member a file of the set).
//! A member is a `Part`, a byte range that the Parquet reader reads through `mzlab_parquet::Source`.
use std::cell::RefCell;
use std::rc::Rc;

use mzlab_core::idxread::ReadAt;
use mzlab_core::readers::FileSet;
use mzlab_core::zip::Crc32;
use mzlab_core::zipread;

use super::bad;
use mzlab_core::error::Result;

type Shared = Rc<RefCell<Box<dyn ReadAt>>>;

/// A byte range of a shared file.
pub struct Part {
    file: Shared,
    off: u64,
    len: u64,
}

impl mzlab_parquet::Source for Part {
    fn len(&self) -> u64 {
        self.len
    }
    fn read_at(&mut self, off: u64, buf: &mut [u8]) -> mzlab_parquet::Result<()> {
        if off
            .checked_add(buf.len() as u64)
            .is_none_or(|e| e > self.len)
        {
            return Err(mzlab_parquet::Error::damaged(
                "read past the end of the member",
            ));
        }
        self.file
            .borrow_mut()
            .read_at(self.off + off, buf)
            .map_err(|e| mzlab_parquet::Error::Io(e.key.to_string()))
    }
}

impl Part {
    /// The bytes of the whole member.
    pub fn bytes(&mut self, limit: u64) -> Result<Vec<u8>> {
        if self.len > limit {
            return Err(mzlab_core::error::Error::memory_budget());
        }
        let mut b = vec![0u8; self.len as usize];
        self.file.borrow_mut().read_at(self.off, &mut b)?;
        Ok(b)
    }
}

/// The named members of the archive.
pub struct Archive {
    members: Vec<(String, Shared, u64, u64)>,
    /// The members whose bytes do not match the CRC-32 of the ZIP.
    pub damaged: Vec<String>,
}

/// The CRC-32 of a byte range, read piece by piece.
fn crc_of(file: &Shared, off: u64, len: u64) -> Result<u32> {
    let mut crc = Crc32::new();
    let mut buf = vec![0u8; len.min(1 << 20) as usize];
    let mut at = 0;
    while at < len {
        let n = (len - at).min(1 << 20) as usize;
        file.borrow_mut().read_at(off + at, &mut buf[..n])?;
        crc.update(&buf[..n]);
        at += n as u64;
    }
    Ok(crc.value())
}

impl Archive {
    /// A ZIP file that stores its members without compression.
    pub fn from_zip(mut data: Box<dyn ReadAt>, size: u64) -> Result<Archive> {
        let entries = zipread::list(&mut data, size)?;
        let shared: Shared = Rc::new(RefCell::new(data));
        let (mut members, mut damaged) = (Vec::new(), Vec::new());
        for e in entries {
            if e.method != 0 {
                return Err(bad(format!(
                    "{} is compressed in the ZIP (mzPeak stores its members without compression)",
                    e.name
                )));
            }
            let mut h = [0u8; 30];
            shared.borrow_mut().read_at(e.offset, &mut h)?;
            if h[..4] != [0x50, 0x4B, 3, 4] {
                return Err(bad("a ZIP member without its local header"));
            }
            let skip = 30
                + u64::from(u16::from_le_bytes([h[26], h[27]]))
                + u64::from(u16::from_le_bytes([h[28], h[29]]));
            if e.offset.saturating_add(skip).saturating_add(e.size) > size {
                return Err(bad("a ZIP member past the end of the file"));
            }
            if crc_of(&shared, e.offset + skip, e.size)? != e.crc {
                damaged.push(e.name.clone());
            }
            members.push((e.name, shared.clone(), e.offset + skip, e.size));
        }
        Ok(Archive { members, damaged })
    }

    /// The files of an unpacked archive: names are relative to the folder, whatever the folder is called.
    pub fn from_set(fs: FileSet) -> Archive {
        let members = fs
            .members
            .into_iter()
            .map(|m| {
                let name = m.name.rsplit(['/', '\\']).next().unwrap_or("").to_string();
                (name, Rc::new(RefCell::new(m.data)), 0, m.dim)
            })
            .collect();
        Archive {
            members,
            damaged: Vec::new(),
        }
    }

    /// The member called `name` (matched on the last path component, case as written).
    pub fn part(&self, name: &str) -> Option<Part> {
        let (_, f, off, len) = self
            .members
            .iter()
            .find(|(n, ..)| n == name || n.rsplit('/').next() == Some(name))?;
        Some(Part {
            file: f.clone(),
            off: *off,
            len: *len,
        })
    }
}
