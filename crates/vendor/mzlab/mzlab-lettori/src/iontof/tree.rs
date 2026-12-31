//! The blocks of the file. After the eight letters of `MAGIC` comes the first folder. A block is one byte of kind, six `u32` (25, length of the name, id, children, length of the value
//! twice), the name and the value. A folder lists its children as rows of 33 bytes, and goes on in another block when they are many.

use super::{broken, u32_at, u64_at};
use mzlab_core::error::Result;
use mzlab_core::idxread::ReadAt;
use mzlab_core::readers::Limits;
use std::io::Read;

pub const MAGIC: &[u8; 8] = b"ITStrF01";
/// Where the first folder is.
pub const ROOT: u64 = 8;
const HEAD: usize = 25;
/// In a folder: the place of its next block, and of its first row.
const NEXT: usize = 33;
const ROWS: usize = 41;
const ROW: usize = 33;
/// A longer name is not one of these files.
const NAME_MAX: u32 = 4096;

/// A child of a folder: its name, its number among the ones of the same name, its place.
#[derive(Debug, Clone, PartialEq)]
pub struct Node {
    pub name: String,
    pub id: u32,
    pub at: u64,
}

struct Block {
    kind: u8,
    children: u32,
    value: u64,
    len: u64,
}

impl Block {
    /// Kind 3 is the block where a folder goes on.
    fn is_folder(&self) -> bool {
        matches!(self.kind, 1 | 3)
    }
    fn is_packed(&self) -> bool {
        self.kind & 0x80 != 0
    }
}

pub struct Tree {
    data: Box<dyn ReadAt>,
    dim: u64,
    limits: Limits,
}

impl Tree {
    pub fn new(data: Box<dyn ReadAt>, dim: u64, limits: &Limits) -> Tree {
        Tree {
            data,
            dim,
            limits: *limits,
        }
    }

    pub fn sha1(&mut self) -> Option<String> {
        mzlab_core::method::sha1_dyn(&mut *self.data, self.dim).ok()
    }

    /// `len` bytes at `at`, which must be inside the file.
    fn read(&mut self, at: u64, len: u64) -> Result<Vec<u8>> {
        if at.checked_add(len).is_none_or(|end| end > self.dim) {
            return Err(broken("cut short"));
        }
        self.limits.fits(len)?;
        let mut b = vec![0u8; len as usize];
        self.data.read_at(at, &mut b)?;
        Ok(b)
    }

    fn block(&mut self, at: u64) -> Result<Block> {
        let b = self.read(at, HEAD as u64)?;
        let word = |i: usize| u32_at(&b, 1 + 4 * i).unwrap_or(0);
        let (head, name) = (word(0), word(1));
        if head as usize != HEAD || name > NAME_MAX {
            return Err(broken("no block where one is expected"));
        }
        Ok(Block {
            kind: b[0],
            children: word(3),
            value: at + HEAD as u64 + u64::from(name),
            len: u64::from(word(4)),
        })
    }

    /// The children of the folder at `at`, in the order of the file. The ones after a damaged block are lost; the ones before stay.
    pub fn children(&mut self, at: u64) -> Result<Vec<Node>> {
        let mut out = Vec::new();
        let mut next = at;
        // every block of a folder has rows: one that has none ends a loop too
        while next != 0 {
            match self.rows(next, &mut out) {
                Ok(n) => next = n,
                Err(_) if !out.is_empty() => break,
                Err(e) => return Err(e),
            }
            self.limits.ok_entries(out.len() as u64)?;
        }
        Ok(out)
    }

    /// The rows of one block of a folder; the place of the next block, 0 for the last.
    fn rows(&mut self, at: u64, out: &mut Vec<Node>) -> Result<u64> {
        let block = self.block(at)?;
        if !block.is_folder() {
            return Err(broken("a value where a folder is expected"));
        }
        let v = self.read(block.value, block.len)?;
        for r in 0..block.children as usize {
            let row = ROWS + r * ROW + 1;
            let (Some(name), Some(len), Some(id), Some(place)) = (
                u32_at(&v, row),
                u32_at(&v, row + 4),
                u32_at(&v, row + 8),
                u64_at(&v, row + 24),
            ) else {
                return Err(broken("a folder shorter than its rows"));
            };
            let name = name as usize;
            let text = v.get(name..name.saturating_add(len as usize));
            out.push(Node {
                name: String::from_utf8_lossy(text.unwrap_or_default())
                    .trim()
                    .to_string(),
                id,
                at: place,
            });
        }
        match block.children {
            0 => Ok(0),
            _ => Ok(u64_at(&v, NEXT).unwrap_or(0)),
        }
    }

    /// The first child of `at` with this name.
    pub fn child(&mut self, at: u64, name: &str) -> Option<u64> {
        let list = self.children(at).ok()?;
        list.into_iter().find(|n| n.name == name).map(|n| n.at)
    }

    /// The block under `at` at `path`, names separated by `/`.
    pub fn find(&mut self, at: u64, path: &str) -> Option<u64> {
        path.split('/')
            .try_fold(at, |at, name| self.child(at, name))
    }

    /// Where the bytes of the value at `at` are, and how many.
    pub fn place(&mut self, at: u64) -> Result<(u64, u64)> {
        let b = self.block(at)?;
        if b.is_folder() || b.is_packed() {
            return Err(broken("a value in an unknown layout"));
        }
        Ok((b.value, b.len))
    }

    /// The bytes at `at` + `from` of the file, as they are.
    pub fn bytes(&mut self, at: u64, len: u64) -> Result<Vec<u8>> {
        self.read(at, len)
    }

    /// The value at `at`, unpacked.
    pub fn value(&mut self, at: u64) -> Result<Vec<u8>> {
        let block = self.block(at)?;
        if block.is_folder() {
            return Err(broken("a folder where a value is expected"));
        }
        let raw = self.read(block.value, block.len)?;
        if !block.is_packed() {
            return Ok(raw);
        }
        let mut out = Vec::new();
        flate2::read::ZlibDecoder::new(&raw[..])
            .take(self.limits.byte.saturating_add(1))
            .read_to_end(&mut out)
            .map_err(broken)?;
        self.limits.fits(out.len() as u64)?;
        Ok(out)
    }

    /// The value at `path` under `at`, `None` when there is none or it is damaged.
    pub fn get(&mut self, at: u64, path: &str) -> Option<Vec<u8>> {
        let at = self.find(at, path)?;
        self.value(at).ok()
    }

    pub fn f64(&mut self, at: u64, name: &str) -> Option<f64> {
        let v = super::f64_at(&self.get(at, name)?, 0);
        v.filter(|x| x.is_finite())
    }

    pub fn u32(&mut self, at: u64, name: &str) -> Option<u32> {
        u32_at(&self.get(at, name)?, 0)
    }
}
