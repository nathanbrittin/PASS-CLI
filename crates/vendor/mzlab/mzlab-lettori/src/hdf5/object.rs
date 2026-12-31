//! Object headers (versions 1 and 2) and the messages this reader understands: dataspace, datatype, layout, filter pipeline, symbol table and link.
use super::{bad, Cur, File};
use mzlab_core::error::{Error, Result};

pub(crate) struct Msg {
    pub kind: u16,
    pub data: Vec<u8>,
}

pub(crate) const DATASPACE: u16 = 0x01;
pub(crate) const LINK_INFO: u16 = 0x02;
pub(crate) const DATATYPE: u16 = 0x03;
pub(crate) const LINK: u16 = 0x06;
pub(crate) const LAYOUT: u16 = 0x08;
pub(crate) const PIPELINE: u16 = 0x0B;
pub(crate) const ATTRIBUTE: u16 = 0x0C;
const CONTINUATION: u16 = 0x10;
pub(crate) const SYMBOL_TABLE: u16 = 0x11;
pub(crate) const ATTRIBUTE_INFO: u16 = 0x15;

impl File {
    /// Every message of the object header at `addr`, continuations followed.
    pub(crate) fn messages(&mut self, addr: u64) -> Result<Vec<Msg>> {
        let mut lost = None;
        let out = self.messages_held(addr, &mut lost)?;
        lost.map_or(Ok(out), Err)
    }

    /// The same of a file that may have been cut: a continuation past its end goes to `lost`, and the messages are those of the other blocks.
    pub(super) fn messages_held(
        &mut self,
        addr: u64,
        lost: &mut Option<Error>,
    ) -> Result<Vec<Msg>> {
        let probe = self.read(addr, 8.min(self.size_left(addr)))?;
        let mut out = Vec::new();
        // blocks still to read: (address, length)
        let mut todo: Vec<(u64, u64)> = Vec::new();
        let v2 = probe.get(..4) == Some(b"OHDR");
        let mut order = false;
        if v2 {
            let flags = *probe.get(5).ok_or_else(|| bad("object header cut short"))?;
            let width = 1usize << (flags & 3);
            let prefix =
                6 + if flags & 0x20 != 0 { 16 } else { 0 } + if flags & 0x10 != 0 { 4 } else { 0 };
            let head = self.read(addr, (prefix + width) as u64)?;
            let mut c = Cur::new(&head);
            c.skip(prefix)?;
            let n = c.uint(width)?;
            order = flags & 4 != 0;
            todo.push((addr + (prefix + width) as u64, n));
        } else {
            if probe.first() != Some(&1) {
                return Err(bad("object header version"));
            }
            let head = self.read(addr, 16)?;
            let mut c = Cur::new(&head);
            c.skip(8)?;
            let n = u64::from(c.u32()?);
            todo.push((addr + 16, n));
        }
        let mut blocks = 0usize;
        while let Some((at, len)) = todo.pop() {
            blocks += 1;
            if blocks > 4096 {
                return Err(bad("too many header continuation blocks"));
            }
            let block = match self.read(at, len) {
                Err(e) if blocks > 1 => {
                    *lost = Some(e);
                    continue;
                }
                b => b?,
            };
            let mut c = Cur::new(&block);
            if v2 && block.get(..4) == Some(b"OCHK") {
                c.skip(4)?;
            }
            let end = if v2 && block.get(..4) == Some(b"OCHK") {
                block.len().saturating_sub(4)
            } else {
                block.len()
            };
            while c.p + if v2 { 4 } else { 8 } <= end {
                let (kind, size) = if v2 {
                    let k = u16::from(c.u8()?);
                    let s = c.u16()?;
                    c.skip(1)?;
                    if order {
                        c.skip(2)?;
                    }
                    (k, s as usize)
                } else {
                    let k = c.u16()?;
                    let s = c.u16()? as usize;
                    c.skip(4)?;
                    (k, s)
                };
                let data = c.take(size)?.to_vec();
                if kind == CONTINUATION {
                    let mut d = Cur::new(&data);
                    let (a, l) = (d.uint(self.osz)?, d.uint(self.lsz)?);
                    todo.push((a, l));
                } else if kind != 0 {
                    out.push(Msg { kind, data });
                }
                self.limits.ok_entries(out.len() as u64)?;
            }
        }
        Ok(out)
    }

    fn size_left(&self, addr: u64) -> u64 {
        self.size.saturating_sub(self.base).saturating_sub(addr)
    }
}

/// The class of a datatype and what the readers of this crate need to turn the bytes into numbers.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Dtype {
    /// 0 integer, 1 float, 3 fixed string, 6 compound, 9 variable length, others as the format numbers them.
    pub class: u8,
    pub size: usize,
    pub big_endian: bool,
    pub signed: bool,
}

pub(crate) fn datatype(m: &[u8]) -> Result<Dtype> {
    let mut c = Cur::new(m);
    let first = c.u8()?;
    let bits = c.take(3)?;
    let size = c.u32()? as usize;
    let class = first & 0x0F;
    if size == 0 || size > 1 << 20 {
        return Err(bad("datatype size"));
    }
    if class == 1 && bits[0] & 0x40 != 0 {
        return Err(bad("VAX floating point"));
    }
    Ok(Dtype {
        class,
        size,
        big_endian: matches!(class, 0 | 1) && bits[0] & 1 != 0,
        signed: class == 0 && bits[0] & 8 != 0,
    })
}

/// The dimensions of a dataspace message (version 1 or 2); a null dataspace has none.
pub(crate) fn dataspace(m: &[u8], lsz: usize) -> Result<Vec<u64>> {
    let mut c = Cur::new(m);
    let version = c.u8()?;
    let rank = c.u8()? as usize;
    let flags = c.u8()?;
    match version {
        1 => c.skip(5)?,
        2 => {
            let kind = c.u8()?;
            if kind == 2 {
                return Ok(vec![0]);
            }
        }
        v => return Err(bad(format!("dataspace version {v}"))),
    }
    let _ = flags;
    if rank > 32 {
        return Err(bad("dataspace rank"));
    }
    (0..rank).map(|_| c.uint(lsz)).collect()
}

/// A filter of the pipeline: its id and client values.
pub(crate) struct Filter {
    pub id: u16,
    pub values: Vec<u32>,
    pub optional: bool,
}

pub(crate) fn pipeline(m: &[u8]) -> Result<Vec<Filter>> {
    let mut c = Cur::new(m);
    let version = c.u8()?;
    let n = c.u8()? as usize;
    if version == 1 {
        c.skip(6)?;
    } else if version != 2 {
        return Err(bad(format!("filter pipeline version {version}")));
    }
    let mut out = Vec::new();
    for _ in 0..n {
        let id = c.u16()?;
        let name_len = if version == 1 || id >= 256 {
            c.u16()? as usize
        } else {
            0
        };
        let flags = c.u16()?;
        let count = c.u16()? as usize;
        c.skip(if version == 1 {
            name_len.div_ceil(8) * 8
        } else {
            name_len
        })?;
        let values = (0..count).map(|_| c.u32()).collect::<Result<Vec<_>>>()?;
        if version == 1 && count % 2 == 1 {
            c.skip(4)?;
        }
        out.push(Filter {
            id,
            values,
            optional: flags & 1 != 0,
        });
    }
    Ok(out)
}

/// Where the data of a dataset lives.
pub(crate) enum Layout {
    Compact(Vec<u8>),
    Contiguous {
        addr: u64,
        size: u64,
    },
    /// B-tree address and the elements of a chunk along each dimension.
    Chunked {
        tree: u64,
        chunk: Vec<u64>,
    },
}

/// The rest of a layout message of version 1 or 2, which HDF5 wrote up to 1.6.2 and tools of that time still do.
fn old_layout(mut c: Cur, osz: usize) -> Result<Layout> {
    let dims = c.u8()? as usize;
    let class = c.u8()?;
    c.skip(5)?;
    let addr = if class == 0 { 0 } else { c.uint(osz)? };
    let sizes: Vec<u64> = (0..dims)
        .map(|_| c.u32().map(u64::from))
        .collect::<Result<_>>()?;
    match class {
        0 => {
            let n = c.u32()? as usize;
            Ok(Layout::Compact(c.take(n)?.to_vec()))
        }
        // the sizes may be cut to 32 bits: the range read is checked against the file
        1 => Ok(Layout::Contiguous {
            addr,
            size: u64::MAX,
        }),
        // the last is the size of an element
        2 if dims > 1 => Ok(Layout::Chunked {
            tree: addr,
            chunk: sizes[..dims - 1].to_vec(),
        }),
        k => Err(bad(format!("data layout class {k}"))),
    }
}

pub(crate) fn layout(m: &[u8], osz: usize, lsz: usize) -> Result<Layout> {
    let mut c = Cur::new(m);
    let version = c.u8()?;
    match version {
        1 | 2 => return old_layout(c, osz),
        3 => {}
        v => return Err(bad(format!("data layout version {v}"))),
    }
    match c.u8()? {
        0 => {
            let n = c.u16()? as usize;
            Ok(Layout::Compact(c.take(n)?.to_vec()))
        }
        1 => Ok(Layout::Contiguous {
            addr: c.uint(osz)?,
            size: c.uint(lsz)?,
        }),
        2 => {
            let dims = c.u8()? as usize;
            let tree = c.uint(osz)?;
            if !(2..=33).contains(&dims) {
                return Err(bad("chunks without dimensions"));
            }
            // the last is the size of an element
            let chunk = (1..dims).map(|_| c.u32().map(u64::from));
            Ok(Layout::Chunked {
                tree,
                chunk: chunk.collect::<Result<_>>()?,
            })
        }
        k => Err(bad(format!("data layout class {k}"))),
    }
}
