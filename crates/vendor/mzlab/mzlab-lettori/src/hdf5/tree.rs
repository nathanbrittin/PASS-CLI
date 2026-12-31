//! Groups (symbol table with a B-tree v1 and a local heap, or link messages) and the B-tree v1 that indexes the chunks of a dataset.
use super::object::{self, Msg};
use super::{bad, Cur, File};
use mzlab_core::error::Result;

/// One chunk of a chunked dataset: where it starts (its first row, counted over every dimension but the last, and its first column, in the last; a dataset of one dimension
/// is a column of rows), its stored size, the filters it skipped and its address.
pub(crate) struct ChunkRef {
    pub start: u64,
    pub column: u64,
    pub size: u32,
    pub mask: u32,
    pub addr: u64,
}

impl File {
    /// The object header address of the dataset or group at `path` ("a/b"), or `None` when a name is missing.
    pub(crate) fn lookup(&mut self, path: &str) -> Result<Option<u64>> {
        let mut at = self.root;
        for name in path.split('/').filter(|n| !n.is_empty()) {
            let msgs = self.messages(at)?;
            match self.child(&msgs, name)? {
                Some(a) => at = a,
                None => return Ok(None),
            }
        }
        Ok(Some(at))
    }

    fn child(&mut self, msgs: &[Msg], name: &str) -> Result<Option<u64>> {
        Ok(self.links(msgs, Some(name))?.pop().map(|(_, a)| a))
    }

    /// The name and header address of every member of the group whose header is at `addr`. A node of its index that does not read is passed over.
    pub(crate) fn members(&mut self, addr: u64) -> Result<Vec<(String, u64)>> {
        let msgs = self.messages(addr)?;
        self.links(&msgs, None)
    }

    /// The members of a group from the messages of its header: the one named `only`, or all of them.
    fn links(&mut self, msgs: &[Msg], only: Option<&str>) -> Result<Vec<(String, u64)>> {
        let mut out = Vec::new();
        for m in msgs.iter().filter(|m| m.kind == object::LINK) {
            if let Some(l) = self
                .link(&m.data)?
                .filter(|(n, _)| only.is_none_or(|o| o == n))
            {
                out.push(l);
                if only.is_some() {
                    return Ok(out);
                }
            }
        }
        if let Some(m) = msgs.iter().find(|m| m.kind == object::SYMBOL_TABLE) {
            let mut c = Cur::new(&m.data);
            let (tree, heap) = (c.uint(self.osz)?, c.uint(self.osz)?);
            return self.symbols(tree, heap, only);
        }
        // a group of many members keeps its links in a heap
        if let Some(m) = msgs.iter().find(|m| m.kind == object::LINK_INFO) {
            let mut c = Cur::new(&m.data);
            c.skip(1)?;
            let flags = c.u8()?;
            if flags & 1 != 0 {
                c.skip(8)?;
            }
            let (heap, tree) = (c.uint(self.osz)?, c.uint(self.osz)?);
            if heap != self.undefined() {
                for m in self.dense(heap, tree)? {
                    let l = self.link(&m)?;
                    out.extend(l.filter(|(n, _)| only.is_none_or(|o| o == n)));
                }
            }
        }
        Ok(out)
    }

    /// A hard link message: its name and the header address it points to (soft and external links give `None`).
    fn link(&self, m: &[u8]) -> Result<Option<(String, u64)>> {
        let mut c = Cur::new(m);
        c.skip(1)?;
        let flags = c.u8()?;
        let kind = if flags & 8 != 0 { c.u8()? } else { 0 };
        if flags & 4 != 0 {
            c.skip(8)?;
        }
        if flags & 16 != 0 {
            c.skip(1)?;
        }
        let n = c.uint(1 << (flags & 3))? as usize;
        let name = String::from_utf8_lossy(c.take(n)?).into_owned();
        Ok((kind == 0)
            .then(|| c.uint(self.osz))
            .transpose()?
            .map(|a| (name, a)))
    }

    fn symbols(&mut self, tree: u64, heap: u64, only: Option<&str>) -> Result<Vec<(String, u64)>> {
        let h = self.read(heap, (8 + 2 * self.lsz + self.osz) as u64)?;
        if h.get(..4) != Some(b"HEAP") {
            return Err(bad("local heap signature"));
        }
        let mut c = Cur::new(&h);
        c.skip(8)?;
        let size = c.uint(self.lsz)?;
        c.skip(self.lsz)?;
        let data_at = c.uint(self.osz)?;
        let names = self.read(data_at, size)?;
        let mut out = Vec::new();
        let mut stack = vec![(tree, 0usize)];
        while let Some((node, depth)) = stack.pop() {
            self.limits.profondita_ok(depth)?;
            match self.group_node(node, depth, &names, only, &mut stack, &mut out) {
                Err(_) if only.is_none() => {}
                r => r?,
            }
            if only.is_some() && !out.is_empty() {
                break;
            }
            self.limits.ok_entries((out.len() + stack.len()) as u64)?;
        }
        Ok(out)
    }

    /// One node of the B-tree of a group: its lower nodes go to `stack`, the members it names to `out`.
    fn group_node(
        &mut self,
        node: u64,
        depth: usize,
        names: &[u8],
        only: Option<&str>,
        stack: &mut Vec<(u64, usize)>,
        out: &mut Vec<(String, u64)>,
    ) -> Result<()> {
        let head = self.read(node, (8 + 2 * self.osz) as u64)?;
        if head.get(..4) != Some(b"TREE") || head.get(4) != Some(&0) {
            return Err(bad("group B-tree node"));
        }
        let (level, used) = (head[5], u16::from_le_bytes([head[6], head[7]]) as usize);
        let body = self.read(
            node + head.len() as u64,
            (used * (self.lsz + self.osz) + self.lsz) as u64,
        )?;
        let mut b = Cur::new(&body);
        for _ in 0..used {
            b.skip(self.lsz)?;
            let child = b.uint(self.osz)?;
            if level > 0 {
                stack.push((child, depth + 1));
                continue;
            }
            match self.symbol_node(child, names, only, out) {
                Err(_) if only.is_none() => {}
                r => r?,
            }
            if only.is_some() && !out.is_empty() {
                break;
            }
        }
        Ok(())
    }

    fn symbol_node(
        &mut self,
        node: u64,
        names: &[u8],
        only: Option<&str>,
        out: &mut Vec<(String, u64)>,
    ) -> Result<()> {
        let head = self.read(node, 8)?;
        if head.get(..4) != Some(b"SNOD") {
            return Err(bad("symbol node signature"));
        }
        let n = u16::from_le_bytes([head[6], head[7]]) as usize;
        let entry = 2 * self.osz + 24;
        let body = self.read(node + 8, (n * entry) as u64)?;
        let mut c = Cur::new(&body);
        for _ in 0..n {
            let off = c.uint(self.osz)? as usize;
            let addr = c.uint(self.osz)?;
            c.skip(24)?;
            if addr == 0 {
                // no object is where the file begins: this entry was never written
                self.cut = true;
                continue;
            }
            let tail = names
                .get(off..)
                .ok_or_else(|| bad("name outside the heap"))?;
            let end = tail.iter().position(|&x| x == 0).unwrap_or(tail.len());
            if only.is_none_or(|o| tail[..end] == *o.as_bytes()) {
                out.push((String::from_utf8_lossy(&tail[..end]).into_owned(), addr));
                if only.is_some() {
                    break;
                }
            }
        }
        Ok(())
    }

    /// Every chunk of a chunked dataset of dimensions `dims`, ordered by its first row and column.
    pub(crate) fn chunks(&mut self, tree: u64, dims: &[u64]) -> Result<Vec<ChunkRef>> {
        let mut out = Vec::new();
        if tree == self.undefined() {
            return Ok(out);
        }
        let key = 8 + 8 * (dims.len() + 1);
        let rows = dims.len().saturating_sub(1).max(1);
        let mut stack = vec![(tree, 0usize)];
        while let Some((node, depth)) = stack.pop() {
            self.limits.profondita_ok(depth)?;
            let head = self.read(node, (8 + 2 * self.osz) as u64)?;
            if head.get(..4) != Some(b"TREE") || head.get(4) != Some(&1) {
                return Err(bad("chunk B-tree node"));
            }
            let (level, used) = (head[5], u16::from_le_bytes([head[6], head[7]]) as usize);
            let body = self.read(
                node + head.len() as u64,
                (used * (key + self.osz) + key) as u64,
            )?;
            let mut b = Cur::new(&body);
            for _ in 0..used {
                let (size, mask) = (b.u32()?, b.u32()?);
                let mut start = 0u64;
                for (i, d) in dims[..rows].iter().enumerate() {
                    let at = b.uint(8)?;
                    let before = if i > 0 {
                        start.checked_mul(*d)
                    } else {
                        Some(0)
                    };
                    start = before
                        .and_then(|s| s.checked_add(at))
                        .ok_or_else(|| bad("chunk position"))?;
                }
                let column = if dims.len() > 1 { b.uint(8)? } else { 0 };
                b.skip(8)?; // the offset in the element-size dimension
                let child = b.uint(self.osz)?;
                if level > 0 {
                    stack.push((child, depth + 1));
                } else {
                    out.push(ChunkRef {
                        start,
                        column,
                        size,
                        mask,
                        addr: child,
                    });
                    self.limits.ok_entries(out.len() as u64)?;
                }
            }
        }
        mzlab_core::sortc::slice_by_key(&mut out, |c| (c.start, c.column));
        Ok(out)
    }
}
