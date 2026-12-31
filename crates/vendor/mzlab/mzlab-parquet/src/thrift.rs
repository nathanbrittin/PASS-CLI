//! Thrift compact protocol, decoded into a small tree: the footer and the page headers of Parquet are Thrift structs, read here without generated code.
//! Every length is checked against the bytes left and the nesting is limited, so a damaged footer is an `Error`, never a panic or a huge allocation.
use crate::{Error, Result};

const MAX_DEPTH: u32 = 24;

#[derive(Debug, Clone)]
pub enum Value {
    Bool(bool),
    Int(i64),
    Double,
    Bin(Vec<u8>),
    List(Vec<Value>),
    Struct(Vec<(i16, Value)>),
}

impl Value {
    pub fn field(&self, id: i16) -> Option<&Value> {
        match self {
            Value::Struct(f) => f.iter().find(|(i, _)| *i == id).map(|(_, v)| v),
            _ => None,
        }
    }
    pub fn int(&self, id: i16) -> Option<i64> {
        match self.field(id)? {
            Value::Int(v) => Some(*v),
            _ => None,
        }
    }
    pub fn bool(&self, id: i16) -> Option<bool> {
        match self.field(id)? {
            Value::Bool(v) => Some(*v),
            _ => None,
        }
    }
    pub fn bin(&self, id: i16) -> Option<&[u8]> {
        match self.field(id)? {
            Value::Bin(v) => Some(v),
            _ => None,
        }
    }
    pub fn text(&self, id: i16) -> Option<String> {
        self.bin(id)
            .map(|b| String::from_utf8_lossy(b).into_owned())
    }
    pub fn list(&self, id: i16) -> &[Value] {
        match self.field(id) {
            Some(Value::List(v)) => v,
            _ => &[],
        }
    }
}

struct Cursor<'a> {
    b: &'a [u8],
    at: usize,
}

impl Cursor<'_> {
    fn byte(&mut self) -> Result<u8> {
        let v = *self
            .b
            .get(self.at)
            .ok_or_else(|| Error::damaged("thrift: cut"))?;
        self.at += 1;
        Ok(v)
    }
    fn varint(&mut self) -> Result<u64> {
        let (mut v, mut shift) = (0u64, 0u32);
        loop {
            let b = self.byte()?;
            if shift > 63 {
                return Err(Error::damaged("thrift: varint too long"));
            }
            v |= u64::from(b & 0x7f) << shift;
            if b & 0x80 == 0 {
                return Ok(v);
            }
            shift += 7;
        }
    }
    fn zigzag(&mut self) -> Result<i64> {
        let v = self.varint()?;
        Ok(((v >> 1) as i64) ^ -((v & 1) as i64))
    }
    fn take(&mut self, n: usize) -> Result<&[u8]> {
        let end = self.at.checked_add(n).filter(|e| *e <= self.b.len());
        let end = end.ok_or_else(|| Error::damaged("thrift: length past the end"))?;
        let s = &self.b[self.at..end];
        self.at = end;
        Ok(s)
    }
    fn value(&mut self, ty: u8, depth: u32) -> Result<Value> {
        if depth > MAX_DEPTH {
            return Err(Error::damaged("thrift: nesting too deep"));
        }
        Ok(match ty {
            1 => Value::Bool(true),
            2 => Value::Bool(false),
            3 => Value::Int(i64::from(self.byte()? as i8)),
            4..=6 => Value::Int(self.zigzag()?),
            7 => {
                self.take(8)?;
                Value::Double
            }
            8 => {
                let n = usize::try_from(self.varint()?)
                    .map_err(|_| Error::damaged("thrift: length"))?;
                Value::Bin(self.take(n)?.to_vec())
            }
            9 | 10 => self.list(depth)?,
            12 => self.structure(depth)?,
            t => return Err(Error::damaged(format!("thrift: type {t} not carried"))),
        })
    }
    fn list(&mut self, depth: u32) -> Result<Value> {
        let head = self.byte()?;
        let mut n = usize::from(head >> 4);
        if n == 15 {
            n = usize::try_from(self.varint()?)
                .map_err(|_| Error::damaged("thrift: list length"))?;
        }
        // an element takes at least one byte (a bool too): a longer list than the bytes left is damaged
        if n > self.b.len() - self.at {
            return Err(Error::damaged("thrift: list longer than the footer"));
        }
        let ty = head & 15;
        let mut v = Vec::with_capacity(n);
        for _ in 0..n {
            v.push(if ty == 1 || ty == 2 {
                Value::Bool(self.byte()? == 1)
            } else {
                self.value(ty, depth + 1)?
            });
        }
        Ok(Value::List(v))
    }
    fn structure(&mut self, depth: u32) -> Result<Value> {
        let (mut fields, mut last) = (Vec::new(), 0i16);
        loop {
            let head = self.byte()?;
            if head == 0 {
                return Ok(Value::Struct(fields));
            }
            let delta = i16::from(head >> 4);
            last = if delta == 0 {
                i16::try_from(self.zigzag()?).map_err(|_| Error::damaged("thrift: field id"))?
            } else {
                last.saturating_add(delta)
            };
            fields.push((last, self.value(head & 15, depth + 1)?));
        }
    }
}

/// The struct at the start of `bytes` and the number of bytes it takes.
pub fn read_struct(bytes: &[u8]) -> Result<(Value, usize)> {
    let mut c = Cursor { b: bytes, at: 0 };
    let v = c.structure(0)?;
    Ok((v, c.at))
}
