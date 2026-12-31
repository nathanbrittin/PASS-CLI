//! The header of a netCDF file read through a window: names, counts, offsets and attributes, each checked against the size of the file.

use super::*;

/// The header read through a window over the file.
pub(super) struct Cur<'a> {
    pub(super) data: &'a mut dyn ReadAt,
    pub(super) dim: u64,
    pub(super) pos: u64,
    pub(super) buf: Vec<u8>,
    pub(super) base: u64,
    pub(super) limits: Limits,
    /// The 64-bit data format: counts and sizes are 64 bits.
    pub(super) wide: bool,
}

impl Cur<'_> {
    pub(super) fn bytes(&mut self, n: u64) -> Result<Vec<u8>> {
        if n > self.limits.byte || self.pos.checked_add(n).is_none_or(|f| f > self.dim) {
            return Err(broken("header runs past the end of the file"));
        }
        let (a, f) = (self.pos, self.pos + n);
        if a < self.base || f > self.base + self.buf.len() as u64 {
            let l = n.max(WINDOW).min(self.dim - a);
            self.buf = vec![0u8; usize::try_from(l).map_err(|_| Error::memory_budget())?];
            self.data.read_at(a, &mut self.buf)?;
            self.base = a;
        }
        self.pos = f;
        let i = (a - self.base) as usize;
        Ok(self.buf[i..i + n as usize].to_vec())
    }
    pub(super) fn u32(&mut self) -> Result<u32> {
        let b = self.bytes(4)?;
        Ok(u32::from_be_bytes([b[0], b[1], b[2], b[3]]))
    }
    pub(super) fn u64(&mut self) -> Result<u64> {
        let b = self.bytes(8)?;
        Ok(u64::from_be_bytes([
            b[0], b[1], b[2], b[3], b[4], b[5], b[6], b[7],
        ]))
    }
    /// A count, length or size: 64 bits in the 64-bit data format, 32 in the others.
    pub(super) fn count(&mut self) -> Result<u64> {
        if self.wide {
            self.u64()
        } else {
            self.u32().map(u64::from)
        }
    }
    /// An offset: 32 bits in the classic format, 64 in the others.
    pub(super) fn offset(&mut self, v64: bool) -> Result<u64> {
        if v64 {
            self.u64()
        } else {
            self.u32().map(u64::from)
        }
    }
    pub(super) fn fill(&mut self, n: u64) -> Result<()> {
        self.bytes((4 - n % 4) % 4).map(drop)
    }
    pub(super) fn name(&mut self) -> Result<String> {
        let n = self.count()?;
        if n > NAME_MAX {
            return Err(broken("name too long"));
        }
        let b = self.bytes(n)?;
        self.fill(n)?;
        Ok(String::from_utf8_lossy(&b).into_owned())
    }
    /// The tag and the count of a list (`ABSENT` is two zeros).
    pub(super) fn list(&mut self, tag: u32) -> Result<usize> {
        let (t, n) = (self.u32()?, self.count()?);
        if t == 0 && n == 0 {
            return Ok(0);
        }
        if t != tag {
            return Err(broken("unexpected tag in the header"));
        }
        // every entry of a list takes at least four bytes: a count past that is damage, not a file too big for memory
        if n > (self.dim - self.pos.min(self.dim)) / 4 {
            return Err(broken(
                "a list of the header counts more entries than the file holds",
            ));
        }
        self.limits.ok_entries(n)
    }
    pub(super) fn attributes(&mut self) -> Result<Vec<Attr>> {
        let n = self.list(TAG_ATT)?;
        let mut out = Vec::new();
        for _ in 0..n {
            let name = self.name()?;
            let kind = Kind::da(self.u32()?, self.wide)?;
            let c = self.count()?;
            let byte = c
                .checked_mul(kind.width())
                .ok_or_else(|| broken("header runs past the end of the file"))?;
            let b = self.bytes(byte)?;
            self.fill(byte)?;
            let val = if kind == Kind::Char {
                Val::Testo(text_of(&b).trim_end_matches('\0').to_string())
            } else {
                let w = kind.width() as usize;
                Val::Num(b.chunks_exact(w).map(|x| kind.value(x)).collect())
            };
            out.push(Attr { name, val });
        }
        Ok(out)
    }
}
