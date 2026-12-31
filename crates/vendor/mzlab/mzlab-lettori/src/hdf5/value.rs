//! Typed rows: the datatype of a dataset (integers, floats, fixed and variable strings, variable-length sequences and compounds) and the values of its elements.
//! mz5 keeps its tables as compounds with variable-length strings and lists (global heap), so a dataset of that kind is read row by row into `Val`.
use super::{bad, Cur, Dataset, File};
use mzlab_core::error::Result;

#[derive(Clone, Debug)]
pub enum Ty {
    Int {
        size: usize,
        signed: bool,
        big: bool,
    },
    Float {
        size: usize,
        big: bool,
    },
    Str {
        size: usize,
    },
    VStr,
    VSeq(Box<Ty>),
    Rec {
        size: usize,
        members: Vec<(String, usize, Ty)>,
    },
}

impl Ty {
    /// The bytes one element takes in the file (a variable-length value is a descriptor: length, heap address, index).
    pub fn size(&self, osz: usize) -> usize {
        match self {
            Ty::Int { size, .. }
            | Ty::Float { size, .. }
            | Ty::Str { size }
            | Ty::Rec { size, .. } => *size,
            Ty::VStr | Ty::VSeq(_) => 8 + osz,
        }
    }
}

#[derive(Clone, Debug)]
pub enum Val {
    U(u64),
    I(i64),
    F(f64),
    S(String),
    L(Vec<Val>),
    R(Vec<(String, Val)>),
}

impl Val {
    pub fn get(&self, name: &str) -> Option<&Val> {
        match self {
            Val::R(m) => m.iter().find(|(n, _)| n == name).map(|(_, v)| v),
            _ => None,
        }
    }
    pub fn u(&self) -> u64 {
        match self {
            Val::U(u) => *u,
            Val::I(i) => *i as u64,
            _ => 0,
        }
    }
    pub fn s(&self) -> &str {
        match self {
            Val::S(s) => s,
            _ => "",
        }
    }
    pub fn list(&self) -> &[Val] {
        match self {
            Val::L(l) => l,
            _ => &[],
        }
    }
    /// The unsigned field `name` of a record (0 when missing).
    pub fn num(&self, name: &str) -> u64 {
        self.get(name).map_or(0, Val::u)
    }
    pub fn text(&self, name: &str) -> &str {
        self.get(name).map_or("", Val::s)
    }
}

/// The datatype message `m` as a `Ty`, and how many bytes it took.
pub(crate) fn parse_type(m: &[u8], osz: usize, depth: usize) -> Result<(Ty, usize)> {
    if depth > 8 {
        return Err(bad("datatype nesting"));
    }
    let mut c = Cur::new(m);
    let first = c.u8()?;
    let (class, version) = (first & 0x0F, first >> 4);
    let bits = c.take(3)?.to_vec();
    let size = c.u32()? as usize;
    // no HDF5 type is empty: the rows of a table and the sign bit of an integer are found from the size
    if size == 0 {
        return Err(bad("datatype of size 0"));
    }
    let ty = match class {
        0 => {
            c.skip(4)?;
            Ty::Int {
                size,
                signed: bits[0] & 8 != 0,
                big: bits[0] & 1 != 0,
            }
        }
        1 => {
            c.skip(12)?;
            Ty::Float {
                size,
                big: bits[0] & 1 != 0,
            }
        }
        3 => Ty::Str { size },
        6 => {
            let n = u16::from_le_bytes([bits[0], bits[1]]) as usize;
            let members = compound_members(m, &mut c, n, (size, version), osz, depth)?;
            Ty::Rec { size, members }
        }
        9 => {
            let rest = m.get(c.p..).ok_or_else(|| bad("vlen cut short"))?;
            if bits[0] & 0x0F == 1 {
                // a string: the base type is the character type, which says nothing more
                let (_, used) = parse_type(rest, osz, depth + 1)?;
                c.skip(used)?;
                Ty::VStr
            } else {
                let (t, used) = parse_type(rest, osz, depth + 1)?;
                c.skip(used)?;
                Ty::VSeq(Box::new(t))
            }
        }
        k => return Err(bad(format!("datatype class {k}"))),
    };
    Ok((ty, c.p))
}

/// The `n` members of a compound datatype (`size` bytes, message `version`), read from `c`.
fn compound_members(
    m: &[u8],
    c: &mut Cur,
    n: usize,
    (size, version): (usize, u8),
    osz: usize,
    depth: usize,
) -> Result<Vec<(String, usize, Ty)>> {
    let mut members = Vec::new();
    for _ in 0..n {
        let name = {
            let rest = m.get(c.p..).ok_or_else(|| bad("compound cut short"))?;
            let end = rest
                .iter()
                .position(|&b| b == 0)
                .ok_or_else(|| bad("member name"))?;
            let s = String::from_utf8_lossy(&rest[..end]).into_owned();
            c.skip(if version >= 3 {
                end + 1
            } else {
                (end + 1).div_ceil(8) * 8
            })?;
            s
        };
        let off = if version >= 3 {
            c.uint(if size < 256 {
                1
            } else if size < 65536 {
                2
            } else {
                4
            })?
        } else {
            c.uint(4)?
        } as usize;
        if version == 1 {
            c.skip(4 + 4 + 4 + 16)?; // dimensionality, permutation, reserved, sizes
        }
        let rest = m.get(c.p..).ok_or_else(|| bad("compound cut short"))?;
        let (t, used) = parse_type(rest, osz, depth + 1)?;
        c.skip(used)?;
        if off.checked_add(t.size(osz)).is_none_or(|e| e > size) {
            return Err(bad("compound member outside its record"));
        }
        members.push((name, off, t));
    }
    Ok(members)
}

impl File {
    /// One object of the global heap collection at `addr`.
    fn heap_object(&mut self, addr: u64, index: u32) -> Result<Vec<u8>> {
        if !self.heaps.contains_key(&addr) {
            let head = self.read(addr, (8 + self.lsz) as u64)?;
            if head.get(..4) != Some(b"GCOL") {
                return Err(bad("global heap signature"));
            }
            let total = Cur::new(&head[8..]).uint(self.lsz)?;
            let body = self.read(addr, total.max(head.len() as u64))?;
            self.heaps.insert(addr, body);
        }
        let body = &self.heaps[&addr];
        let mut c = Cur::new(body);
        c.skip(8 + self.lsz)?;
        while c.p + 8 + self.lsz <= body.len() {
            let (i, _, _) = (c.u16()?, c.u16()?, c.u32()?);
            let n = c.uint(self.lsz)? as usize;
            if i == 0 {
                break;
            }
            let data = c.take(n)?;
            if u32::from(i) == index {
                return Ok(data.to_vec());
            }
            c.skip(n.div_ceil(8) * 8 - n)?;
        }
        Err(bad("global heap object missing"))
    }

    pub(super) fn value(&mut self, t: &Ty, b: &[u8], depth: usize) -> Result<Val> {
        self.limits.profondita_ok(depth)?;
        let mut c = Cur::new(b);
        Ok(match t {
            Ty::Int { size, signed, big } => {
                let mut raw = c.take(*size)?.to_vec();
                if *big {
                    raw.reverse();
                }
                let u = Cur::new(&raw).uint((*size).min(8))?;
                if *signed && *size < 8 && u >> (size * 8 - 1) & 1 == 1 {
                    Val::I((u as i64) - (1i64 << (size * 8)))
                } else if *signed {
                    Val::I(u as i64)
                } else {
                    Val::U(u)
                }
            }
            Ty::Float { size, big } => {
                let mut raw = c.take(*size)?.to_vec();
                if *big {
                    raw.reverse();
                }
                Val::F(match size {
                    4 => f64::from(f32::from_le_bytes([raw[0], raw[1], raw[2], raw[3]])),
                    8 => f64::from_le_bytes(raw[..8].try_into().map_err(|_| bad("float size"))?),
                    _ => return Err(bad("float size")),
                })
            }
            Ty::Str { size } => {
                let raw = c.take(*size)?;
                let end = raw.iter().position(|&x| x == 0).unwrap_or(raw.len());
                Val::S(String::from_utf8_lossy(&raw[..end]).into_owned())
            }
            Ty::VStr | Ty::VSeq(_) => {
                let n = c.u32()? as usize;
                let (addr, index) = (c.uint(self.osz)?, c.u32()?);
                let elem = if let Ty::VSeq(e) = t {
                    e.size(self.osz)
                } else {
                    1
                };
                self.limits.fits((n as u64).saturating_mul(elem as u64))?;
                let data = if n == 0 {
                    Vec::new()
                } else {
                    self.heap_object(addr, index)?
                };
                match t {
                    Ty::VSeq(e) => Val::L(
                        (0..n)
                            .map(|i| {
                                let at = i * elem;
                                let piece = data
                                    .get(at..at + elem)
                                    .ok_or_else(|| bad("sequence shorter than its length"))?;
                                self.value(e, piece, depth + 1)
                            })
                            .collect::<Result<Vec<_>>>()?,
                    ),
                    _ => Val::S(
                        String::from_utf8_lossy(
                            data.get(..n)
                                .ok_or_else(|| bad("string shorter than its length"))?,
                        )
                        .into_owned(),
                    ),
                }
            }
            Ty::Rec { members, .. } => Val::R(
                members
                    .iter()
                    .map(|(name, off, t)| {
                        let piece = b
                            .get(*off..*off + t.size(self.osz))
                            .ok_or_else(|| bad("record cut short"))?;
                        Ok((name.clone(), self.value(t, piece, depth + 1)?))
                    })
                    .collect::<Result<Vec<_>>>()?,
            ),
        })
    }

    /// Every element of a dataset of integers, strings and compounds, decoded.
    pub fn table(&mut self, ds: &mut Dataset) -> Result<Vec<Val>> {
        let (ty, _) = parse_type(&ds.type_msg, self.osz, 0)?;
        let size = ty.size(self.osz);
        if size != ds.dtype.size {
            return Err(bad("datatype size differs from its message"));
        }
        self.limits.ok_entries(ds.len)?;
        let raw = self.read_raw(ds, 0, ds.len)?;
        raw.chunks_exact(size)
            .map(|row| self.value(&ty, row, 0))
            .collect()
    }
}
