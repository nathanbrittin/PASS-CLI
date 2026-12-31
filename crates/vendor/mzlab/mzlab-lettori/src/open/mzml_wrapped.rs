//! An mzML inside a wrapper repositories serve: `x.mzML.bz2`, `x.mzML.zip` (one entry), `x.mzML.gz.gz` and the mixes of those (MZML-WRAPPED), as a `Lettore`.
//! App and CLI only for now: the layers are peeled to a temp file (`mzml_gz_spill`) and read by `mzml_numpress`, like a `.mzML.gz`. A plain `.mzML.gz` keeps its own entry.

use std::io::{BufRead, BufReader, Read};

use mzlab_core::error::{Error, Result};
use mzlab_core::gunzip::Members;
use mzlab_core::idxread::ReadAt;
use mzlab_core::pack_read::FileSink;
use mzlab_core::readers::{Fiducia, FileSet, Limits, Member, Reader, ReaderEntry, CONTRATTO};
use mzlab_core::zipread;

use super::mzml_gz::Stream;
use super::mzml_gz_spill as spill;

/// Layers peeled at most: a deeper stack is a bomb or a mistake.
const DEPTH: usize = 4;
/// The bytes of the inflated start that `riconosci` reads to see the root element.
const HEAD: usize = 4096;
const WRAPPERS: [&str; 3] = [".gz", ".bz2", ".zip"];

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "mzml-wrapped",
    contratto: CONTRATTO,
    estensioni: &[".mzml.bz2", ".mzml.zip", ".mzml.gz.gz"],
    riconosci: recognize,
    open,
};

/// Wrappers at the end of `name` (lower case) and the name without them.
fn layers(name: &str) -> (usize, &str) {
    let mut n = 0;
    let mut rest = name;
    'more: while n < DEPTH {
        for w in WRAPPERS {
            if let Some(r) = rest.strip_suffix(w) {
                rest = r;
                n += 1;
                continue 'more;
            }
        }
        break;
    }
    (n, rest)
}

/// Whether the name is `x.mzml` plus wrappers that `mzml_gz` does not take alone (a lone `.gz` is its business).
fn wrapped_name(name: &str) -> bool {
    let low = name.to_ascii_lowercase();
    let (n, base) = layers(&low);
    base.ends_with(".mzml") && n > 0 && !(n == 1 && low.ends_with(".gz"))
}

fn index(fs: &FileSet) -> Option<usize> {
    fs.members.iter().position(|m| wrapped_name(&m.name))
}

/// The one file entry of a zip, `None` for none or several (the listing of archives is another route).
fn single_entry(m: &mut Member) -> Option<zipread::Entry> {
    let mut all = zipread::list(&mut *m.data, m.dim).ok()?;
    all.retain(|e| !e.name.ends_with('/'));
    (all.len() == 1).then(|| all.remove(0))
}

fn is_zip(head: &[u8]) -> bool {
    head.starts_with(b"PK\x03\x04")
}

/// A member read from the start without taking it from its set (`riconosci` only borrows the set).
struct Borrowed<'a> {
    data: &'a mut dyn ReadAt,
    pos: u64,
    dim: u64,
}

impl Read for Borrowed<'_> {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        let n = buf.len().min((self.dim - self.pos).min(1 << 20) as usize);
        if n == 0 {
            return Ok(0);
        }
        self.data
            .read_at(self.pos, &mut buf[..n])
            .map_err(|e| std::io::Error::other(e.to_string()))?;
        self.pos += n as u64;
        Ok(n)
    }
}

/// `r` with every gzip and bzip2 layer on top of it peeled, by magic bytes.
fn peel<'a>(r: Box<dyn Read + 'a>) -> std::io::Result<Box<dyn Read + 'a>> {
    let mut cur: Box<dyn Read + 'a> = r;
    for _ in 0..DEPTH {
        let mut br = BufReader::with_capacity(1 << 16, cur);
        let head = br.fill_buf()?;
        if head.starts_with(&[0x1f, 0x8b]) {
            cur = Box::new(Members::new(br));
        } else if head.starts_with(b"BZh") {
            cur = Box::new(bzip2_rs::DecoderReader::new(br));
        } else {
            return Ok(Box::new(br));
        }
    }
    Ok(cur)
}

fn recognize(fs: &mut FileSet) -> Fiducia {
    let Some(i) = index(fs) else {
        return Fiducia::No;
    };
    let head = fs.testa(i, 4);
    if is_zip(&head) {
        let m = &mut fs.members[i];
        return match single_entry(m) {
            Some(e) => {
                let n = e.name.to_ascii_lowercase();
                if layers(&n).1.ends_with(".mzml") {
                    Fiducia::Si
                } else {
                    Fiducia::No
                }
            }
            None => Fiducia::No,
        };
    }
    let m = &mut fs.members[i];
    let mut text = Vec::new();
    let read = peel(Box::new(Borrowed {
        dim: m.dim,
        data: &mut *m.data,
        pos: 0,
    }))
    .and_then(|r| r.take(HEAD as u64).read_to_end(&mut text));
    let text = String::from_utf8_lossy(&text);
    if text.contains("<mzML") || text.contains("<indexedmzML") {
        Fiducia::Si
    } else if text.is_empty() && read.is_err() {
        // a wrapper of this name that does not inflate: damaged, and `open` says so
        Fiducia::Forse
    } else {
        Fiducia::No
    }
}

/// A `FileSink` that writes the one entry into a temp file.
struct Into {
    spill: Option<spill::Spill>,
    dir: std::path::PathBuf,
    need: u64,
}

impl FileSink for Into {
    fn exists(&mut self, _: &str) -> Result<bool> {
        Ok(false)
    }
    fn begin(&mut self, _: &str) -> Result<()> {
        self.spill = Some(spill::create(self.need, &self.dir)?);
        Ok(())
    }
    fn write(&mut self, bytes: &[u8]) -> Result<()> {
        use std::io::Write;
        let s = self.spill.as_mut().ok_or_else(|| Error::new("error.io"))?;
        s.file
            .write_all(bytes)
            .map_err(|e| Error::new("err.file.diskFull").with("detail", e))
    }
    fn end(&mut self, keep: bool) -> Result<()> {
        if !keep {
            self.spill = None;
        }
        Ok(())
    }
}

/// The member with its zip entry taken out, when it is a zip.
fn unzip(mut m: Member) -> Result<Member> {
    let Some(e) = single_entry(&mut m) else {
        return Err(Error::new("err.zip.bad").with("detail", "not one entry"));
    };
    if zipread::too_dense(e.csize.min(m.dim), e.size) {
        return Err(Error::new("err.zip.dense")
            .with("need", e.size)
            .with("packed", e.csize.min(m.dim)));
    }
    let mut sink = Into {
        spill: None,
        dir: spill::dir(),
        need: e.size,
    };
    zipread::extract(&mut *m.data, m.dim, &e, &e.name, &mut sink)?;
    let s = sink
        .spill
        .ok_or_else(|| Error::new("err.zip.bad").with("detail", "empty"))?;
    Ok(Member {
        name: m.name,
        dim: e.size,
        data: Box::new(s),
        sha1: None,
    })
}

fn open(mut fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    let i = index(&fs).ok_or_else(|| fs.not_accepted())?;
    let mut m = fs.members.swap_remove(i);
    let name = {
        let low = m.name.to_ascii_lowercase();
        let (_, base) = layers(&low);
        m.name[..base.len()].to_string()
    };
    let mut head = [0u8; 4];
    let _ = m.data.read_at(0, &mut head[..4.min(m.dim as usize)]);
    if is_zip(&head) {
        m = unzip(m)?;
        let mut h = [0u8; 4];
        let _ = m.data.read_at(0, &mut h[..4.min(m.dim as usize)]);
        // a plain mzML in the entry is read as it is
        if !(h.starts_with(&[0x1f, 0x8b]) || h.starts_with(b"BZh")) {
            let set = FileSet {
                members: vec![Member {
                    name,
                    dim: m.dim,
                    data: m.data,
                    sha1: None,
                }],
            };
            return super::mzml_numpress::open(set, limits);
        }
    }
    let (need, cap) = (m.dim.saturating_mul(8), mzlab_core::gunzip::most(m.dim));
    let r = peel(Box::new(Stream::new(m)))
        .map_err(|e| Error::new("err.file.zlib").with("detail", e))?;
    let (data, dim) = spill::spill_in(&mut Box::new(r), need, cap, &spill::dir())?;
    let set = FileSet {
        members: vec![Member {
            name,
            dim,
            data,
            sha1: None,
        }],
    };
    super::mzml_numpress::open(set, limits)
}

#[cfg(test)]
#[path = "mzml_wrapped_tests.rs"]
mod tests;
