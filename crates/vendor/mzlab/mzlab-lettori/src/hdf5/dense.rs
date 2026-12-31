//! The members and attributes of a group that has many: they are kept in a fractal heap, and a B-tree of version 2 lists their places in it.
use super::{bad, Cur, File};
use mzlab_core::error::Result;

/// The fields of the heap header that a managed object needs.
struct Heap {
    /// Blocks in a row of the table, the size of the first ones and the largest that holds data.
    width: u64,
    start: u64,
    direct: u64,
    root: u64,
    /// Place and length of the objects too long for a block, by their number.
    huge: std::collections::HashMap<u64, (u64, u64)>,
    /// Rows of the root when it lists other blocks, 0 when it holds the data.
    rows: u64,
    /// Bytes of an offset and of a length in the name of an object.
    offset: usize,
    length: usize,
    /// Bytes of a header field of a block before its data or its list.
    head: usize,
}

/// Bytes that hold a number up to `limit`.
fn bytes_for(limit: u64) -> usize {
    limit.max(1).ilog2() as usize / 8 + 1
}

impl File {
    /// The objects of the heap at `heap` that the B-tree at `tree` lists.
    pub(crate) fn dense(&mut self, heap: u64, tree: u64) -> Result<Vec<Vec<u8>>> {
        let h = self.heap(heap)?;
        let names = self.records(tree)?;
        self.limits.ok_entries(names.len() as u64)?;
        names.iter().map(|n| self.object(&h, n)).collect()
    }

    fn heap(&mut self, at: u64) -> Result<Heap> {
        let (o, l) = (self.osz, self.lsz);
        let b = self.read(at, (4 + 1 + 2 + 2 + 1 + 4 + 12 + 3 * o + 12 * l) as u64)?;
        let mut c = Cur::new(&b);
        if c.take(4)? != b"FRHP" {
            return Err(bad("fractal heap signature"));
        }
        c.skip(1 + 2)?;
        if c.u16()? != 0 {
            return Err(bad("packed fractal heap"));
        }
        c.skip(1)?;
        let largest = u64::from(c.u32()?);
        c.skip(l)?;
        let long = c.uint(o)?;
        // free space and counts
        c.skip(l + o + 8 * l)?;
        let width = u64::from(c.u16()?);
        let (start, direct) = (c.uint(l)?, c.uint(l)?);
        let bits = usize::from(c.u16()?);
        c.skip(2)?;
        let (root, rows) = (c.uint(o)?, u64::from(c.u16()?));
        if width == 0 || !start.is_power_of_two() || !direct.is_power_of_two() || direct < start {
            return Err(bad("table of the fractal heap"));
        }
        let offset = bits.div_ceil(8);
        if !(1..=8).contains(&offset) {
            return Err(bad("size of the fractal heap"));
        }
        let mut huge = std::collections::HashMap::new();
        if long != self.undefined() {
            for r in self.records(long)? {
                let mut c = Cur::new(&r);
                let (at, n) = (c.uint(o)?, c.uint(l)?);
                huge.insert(c.uint(l)?, (at, n));
            }
        }
        Ok(Heap {
            huge,
            width,
            start,
            direct,
            root,
            rows,
            offset,
            length: bytes_for(direct.min(largest)),
            head: 5 + o + offset,
        })
    }

    /// The bytes of the object called `name`.
    fn object(&mut self, h: &Heap, name: &[u8]) -> Result<Vec<u8>> {
        let mut c = Cur::new(name);
        let kind = c.u8()?;
        match kind >> 4 & 3 {
            0 => {
                let (offset, n) = (c.uint(h.offset)?, c.uint(h.length)?);
                if n > h.direct {
                    return Err(bad("object longer than its block"));
                }
                let at = self.place(h, offset)?;
                self.read(at, n)
            }
            // so long that it has a place of its own, in the name itself when that has room
            1 => {
                let direct = name.len() > self.osz + self.lsz;
                let (at, n) = match direct {
                    true => (c.uint(self.osz)?, c.uint(self.lsz)?),
                    false => {
                        let key = c.uint((name.len() - 1).min(8))?;
                        *(h.huge.get(&key)).ok_or_else(|| bad("object outside the fractal heap"))?
                    }
                };
                self.limits.ok_entries(n)?;
                self.read(at, n)
            }
            // so short that the name holds it
            2 => c.take(usize::from(kind & 15) + 1).map(<[u8]>::to_vec),
            _ => Err(bad("object outside the fractal heap")),
        }
    }

    /// Where the byte `offset` of the heap is in the file.
    fn place(&mut self, h: &Heap, mut offset: u64) -> Result<u64> {
        let (mut block, mut rows) = (h.root, h.rows);
        // a block lists blocks smaller than itself
        while rows > 0 {
            // rows 0 and 1 have blocks of the first size, the size doubles from there on
            let row = match offset / (h.start * h.width) {
                0 => 0,
                n => u64::from(n.ilog2()) + 1,
            };
            if row >= rows {
                return Err(bad("place outside the fractal heap"));
            }
            let size = h.start << row.saturating_sub(1).min(62);
            let before = if row == 0 { 0 } else { size * h.width };
            let column = (offset - before) / size;
            offset -= before + column * size;
            let slot = (row * h.width + column) * self.osz as u64;
            let head = self.read(block, 4)?;
            if head != b"FHIB" {
                return Err(bad("indirect block signature"));
            }
            let b = self.read(block + h.head as u64 + slot, self.osz as u64)?;
            let next = Cur::new(&b).uint(self.osz)?;
            rows = match size > h.direct {
                true => u64::from((size / (h.start * h.width)).max(1).ilog2()) + 1,
                false => 0,
            };
            block = next;
        }
        if self.read(block, 4)? != b"FHDB" {
            return Err(bad("direct block signature"));
        }
        block
            .checked_add(offset)
            .ok_or_else(|| bad("address overflow"))
    }

    /// What a B-tree of version 2 lists: the names in the heap of links and attributes, or the whole record of the long objects of a heap.
    fn records(&mut self, tree: u64) -> Result<Vec<Vec<u8>>> {
        let b = self.read(tree, (4 + 1 + 1 + 4 + 2 + 2 + 2 + self.osz + 2) as u64)?;
        let mut c = Cur::new(&b);
        if c.take(4)? != b"BTHD" {
            return Err(bad("B-tree header signature"));
        }
        c.skip(1)?;
        // where the name of the object is in a record
        let (from, to) = match c.u8()? {
            1 => (0, self.osz + 2 * self.lsz),
            5 => (4, 11),
            8 => (0, 8),
            k => return Err(bad(format!("B-tree of kind {k}"))),
        };
        let (node, record) = (u64::from(c.u32()?), u64::from(c.u16()?));
        let depth = usize::from(c.u16()?);
        c.skip(2)?;
        let (root, count) = (c.uint(self.osz)?, u64::from(c.u16()?));
        self.limits.profondita_ok(depth)?;
        // a node starts with 6 bytes and ends with a checksum of 4
        if record < to as u64 || node < 10 + record {
            return Err(bad("B-tree node size"));
        }
        // the size of a pointer depends on the most records there can be below it
        let leaf = (node - 10) / record;
        let own = bytes_for(leaf);
        let (mut below, mut totals) = (leaf, vec![0usize]);
        for level in 1..=depth {
            let pointer = (self.osz + own + totals[level - 1]) as u64;
            let most = node.saturating_sub(10 + pointer) / (record + pointer);
            below = below.saturating_mul(most + 1).saturating_add(most);
            totals.push(bytes_for(below));
        }
        let mut out = Vec::new();
        if count == 0 {
            return Ok(out);
        }
        let mut stack = vec![(root, count, depth)];
        while let Some((at, n, level)) = stack.pop() {
            let b = self.read(at, node)?;
            let mut c = Cur::new(&b);
            let mark: &[u8] = if level > 0 { b"BTIN" } else { b"BTLF" };
            if c.take(4)? != mark {
                return Err(bad("B-tree node signature"));
            }
            c.skip(2)?;
            for _ in 0..n {
                out.push(c.take(record as usize)?[from..to].to_vec());
            }
            if level > 0 {
                for _ in 0..=n {
                    let child = c.uint(self.osz)?;
                    let held = c.uint(own)?;
                    if level > 1 {
                        c.skip(totals[level - 1])?;
                    }
                    stack.push((child, held, level - 1));
                }
            }
            self.limits.ok_entries((out.len() + stack.len()) as u64)?;
        }
        Ok(out)
    }
}
