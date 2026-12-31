//! The files inside a `.zip` of a record, without the whole archive: only its directory is read, in one or two small requests, and later the bytes of the files chosen
//! (`Far`). The result is a `Record` like the one of the archive, so picks, runs and the document are the same.

use super::{opens, Cut, Far, Record, Remote, Run};
use crate::error::{Error, Result};
use crate::idxread::ReadAt;

/// The bytes read so far; a read outside them is kept as what to ask next.
#[derive(Default)]
struct Got {
    parts: Vec<(u64, Vec<u8>)>,
    miss: Option<(u64, u64)>,
}

impl ReadAt for Got {
    fn read_at(&mut self, off: u64, buf: &mut [u8]) -> Result<()> {
        let n = buf.len() as u64;
        let has = |p: &&(u64, Vec<u8>)| off >= p.0 && off + n <= p.0 + p.1.len() as u64;
        match self.parts.iter().find(has) {
            Some((at, b)) => {
                let i = (off - at) as usize;
                buf.copy_from_slice(&b[i..i + buf.len()]);
                Ok(())
            }
            None => {
                self.miss = Some((off, n));
                Err(Error::new("err.zip.bad").with("detail", "not read yet"))
            }
        }
    }
}

/// The directory of one `.zip` while it is read: ask for the bytes of `ask`, give them to `take`, until there are none to ask.
pub struct Look {
    record: Record,
    file: Remote,
    len: u64,
    got: Got,
}

impl Look {
    /// `name` as in the list of `r`; `len` is the size its server tells, for an archive that lists none.
    pub fn new(r: &Record, name: &str, len: Option<u64>) -> Result<Look> {
        let run = r.pick(&[name.to_string()])?.remove(0);
        let file = run.files[0].clone();
        if !file.path.to_ascii_lowercase().ends_with(".zip") || file.entry.is_some() {
            return Err(Error::new("err.publink.notZip").with("name", &file.path));
        }
        let mut record = Record::new(r.link.clone());
        record.title.clone_from(&r.title);
        record.license.clone_from(&r.license);
        record.done = true;
        Ok(Look {
            len: file.bytes.or(len).unwrap_or(0),
            record,
            file,
            got: Got::default(),
        })
    }

    pub fn url(&self) -> &str {
        &self.file.url
    }

    /// The next bytes to ask, as (from, how many), or `None` when the directory is read.
    pub fn ask(&mut self) -> Result<Option<(u64, u64)>> {
        self.got.miss = None;
        match Far::read(&mut self.got, self.len, &self.file.path) {
            Ok(far) => {
                self.fill(far);
                Ok(None)
            }
            Err(e) => self.got.miss.map(Some).ok_or(e),
        }
    }

    /// The answer to the last `ask`.
    pub fn take(&mut self, body: Vec<u8>) -> Result<()> {
        match self.got.miss {
            Some((at, n)) if body.len() as u64 == n => {
                self.got.parts.push((at, body));
                Ok(())
            }
            _ => Err(Error::new("err.publink.damaged").with("name", &self.file.path)),
        }
    }

    fn fill(&mut self, far: Far) {
        let one = |(i, e): (usize, &crate::zipread::Entry)| Remote {
            path: e.name.clone(),
            url: self.file.url.clone(),
            bytes: Some(e.size),
            md5: None,
            entry: Some(i),
        };
        // the copies of a Mac's own data beside each file are never a measurement
        let real = |e: &crate::zipread::Entry| {
            super::safe(&e.name)
                && !e
                    .name
                    .split('/')
                    .any(|p| p == "__MACOSX" || p.starts_with("._"))
        };
        let list = far.entries.iter().enumerate();
        self.record.files = list.filter(|(_, e)| real(e)).map(one).collect();
        self.record.inside = Some((self.file.path.clone(), far));
    }

    /// The record of what is inside, once `ask` gave `None`.
    pub fn record(self) -> Record {
        self.record
    }
}

impl Record {
    /// What the directory of the archive says, when the record is the inside of one.
    pub fn far(&self) -> Option<&Far> {
        self.inside.as_ref().map(|i| &i.1)
    }

    /// The path of the archive the files lie in.
    pub fn zip(&self) -> Option<&str> {
        self.inside.as_ref().map(|i| i.0.as_str())
    }

    /// `run` as an archive of its own (the page, which unpacks it like a dropped `.zip`).
    pub fn cut(&self, run: &Run) -> Option<Cut> {
        let picks: Vec<usize> = run.files.iter().filter_map(|f| f.entry).collect();
        self.far().map(|far| far.cut(&picks))
    }
}

/// A `.zip` inside a `.zip` cannot be read from afar, and is not opened by a drop either.
pub(super) fn known(f: &Remote) -> bool {
    opens(&f.path) && (f.entry.is_none() || !f.path.to_ascii_lowercase().ends_with(".zip"))
}
