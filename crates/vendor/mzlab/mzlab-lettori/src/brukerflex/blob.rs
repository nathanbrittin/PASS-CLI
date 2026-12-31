//! The values of a blob of a `.mcf` container (docs/agenti/bruker-flex.md): the mark `C0 DE AF FE`, a one, then one value. A value is a type byte and its content; an object has the
//! GUID of its class and its fields by number, and the name of a field is written where its number comes first.

use super::broken;
use mzlab_core::error::Result;
use std::ops::Range;

const MARK: [u8; 5] = [0xC0, 0xDE, 0xAF, 0xFE, 1];
/// Objects inside objects: a real blob has five levels.
const DEEPEST: usize = 24;

#[derive(Debug, Clone, PartialEq)]
pub enum Value {
    Null,
    Int(i64),
    Real(f64),
    Text(String),
    /// Bytes of the blob.
    Bytes(Range<usize>),
    List(Vec<Value>),
    /// The place of the name of each field in `Blob::names`, and its value.
    Object(Vec<(usize, Value)>),
}

pub struct Blob<'a> {
    b: &'a [u8],
    at: usize,
    names: Vec<String>,
}

/// Type bytes of a value.
mod kind {
    pub const NULL: u8 = 0;
    pub const OBJECT: u8 = 1;
    /// Values of any type; before them the class they share.
    pub const LIST: u8 = 2;
    /// Values of one type, written once.
    pub const ARRAY: u8 = 3;
    pub const F64: u8 = 0x1F;
    pub const F32: u8 = 0x20;
    pub const BYTE: u8 = 0x22;
    pub const I32: u8 = 0x25;
    pub const U32: u8 = 0x26;
    pub const I64: u8 = 0x27;
    pub const TEXT: u8 = 0x2A;
    pub const GUID: u8 = 0x2B;
}

impl<'a> Blob<'a> {
    /// The value of the blob `b`, and what gives its fields by name.
    pub fn read(b: &'a [u8]) -> Result<(Blob<'a>, Value)> {
        if !b.starts_with(&MARK) {
            return Err(broken("a blob without its mark"));
        }
        let mut r = Blob {
            b,
            at: MARK.len(),
            names: Vec::new(),
        };
        let v = r.value(0)?;
        Ok((r, v))
    }

    /// The field `name` of the object `v`.
    pub fn field<'v>(&self, v: &'v Value, name: &str) -> Option<&'v Value> {
        let Value::Object(fields) = v else {
            return None;
        };
        let hit = fields.iter().find(|(n, _)| self.names[*n] == name)?;
        Some(&hit.1)
    }

    pub fn number(&self, v: &Value, name: &str) -> Option<f64> {
        match self.field(v, name)? {
            Value::Int(i) => Some(*i as f64),
            Value::Real(r) => Some(*r),
            _ => None,
        }
    }

    /// The objects of the list `name`.
    pub fn list<'v>(&self, v: &'v Value, name: &str) -> &'v [Value] {
        match self.field(v, name) {
            Some(Value::List(l)) => l,
            _ => &[],
        }
    }

    fn bytes(&mut self, n: usize) -> Result<Range<usize>> {
        let end = self.at.checked_add(n).filter(|&e| e <= self.b.len());
        let end = end.ok_or_else(|| broken("a blob cut short"))?;
        Ok(std::mem::replace(&mut self.at, end)..end)
    }

    fn fixed<const N: usize>(&mut self) -> Result<[u8; N]> {
        let r = self.bytes(N)?;
        let mut a = [0; N];
        a.copy_from_slice(&self.b[r]);
        Ok(a)
    }

    fn varint(&mut self) -> Result<u32> {
        let mut v = 0u64;
        for shift in (0..35).step_by(7) {
            let [b] = self.fixed()?;
            v |= u64::from(b & 0x7F) << shift;
            if b < 0x80 {
                return u32::try_from(v).map_err(|_| broken("a number of a blob"));
            }
        }
        Err(broken("a number of a blob"))
    }

    /// How many values follow: each has a byte at least.
    fn count(&mut self) -> Result<usize> {
        let n = self.varint()? as usize;
        (n <= self.b.len() - self.at)
            .then_some(n)
            .ok_or_else(|| broken("a count of a blob"))
    }

    fn text(&mut self) -> Result<String> {
        let n = self.count()?;
        let r = self.bytes(n)?;
        Ok(String::from_utf8_lossy(&self.b[r]).into_owned())
    }

    fn object(&mut self, depth: usize) -> Result<Value> {
        let n = self.count()?;
        let mut fields = Vec::new();
        for _ in 0..n {
            // a number below zero is a new name: -1 for field 1, -2 for field 2, ...
            let id = self.varint()? as i32;
            if id < 0 {
                if id.unsigned_abs() as usize != self.names.len() + 1 {
                    return Err(broken("a field of a blob"));
                }
                let name = self.text()?;
                self.names.push(name);
            }
            let name = (id.unsigned_abs() as usize).wrapping_sub(1);
            if name >= self.names.len() {
                return Err(broken("a field of a blob"));
            }
            fields.push((name, self.value(depth + 1)?));
        }
        Ok(Value::Object(fields))
    }

    fn value(&mut self, depth: usize) -> Result<Value> {
        let [t] = self.fixed()?;
        self.of_type(t, depth)
    }

    fn of_type(&mut self, t: u8, depth: usize) -> Result<Value> {
        if depth > DEEPEST {
            return Err(broken("a blob too deep"));
        }
        Ok(match t {
            kind::NULL => Value::Null,
            kind::OBJECT => {
                self.bytes(16)?;
                self.object(depth)?
            }
            kind::LIST => {
                let [class] = self.fixed()?;
                if class == kind::OBJECT {
                    self.bytes(16)?;
                }
                let n = self.count()?;
                let all: Result<Vec<Value>> = (0..n).map(|_| self.value(depth + 1)).collect();
                Value::List(all?)
            }
            kind::ARRAY => self.array(depth)?,
            kind::F64 => Value::Real(f64::from_le_bytes(self.fixed()?)),
            kind::F32 => Value::Real(f32::from_le_bytes(self.fixed()?).into()),
            kind::I32 => Value::Int(i32::from_le_bytes(self.fixed()?).into()),
            kind::U32 => Value::Int(u32::from_le_bytes(self.fixed()?).into()),
            kind::I64 => Value::Int(i64::from_le_bytes(self.fixed()?)),
            kind::TEXT => Value::Text(self.text()?),
            kind::GUID => Value::Bytes(self.bytes(16)?),
            _ => return Err(broken(format!("type {t:#04x} in a blob"))),
        })
    }

    fn array(&mut self, depth: usize) -> Result<Value> {
        let [t] = self.fixed()?;
        if t == kind::OBJECT {
            self.bytes(16)?;
        }
        let n = self.count()?;
        if t == kind::BYTE {
            return self.bytes(n).map(Value::Bytes);
        }
        let one = |_| match t {
            kind::OBJECT => self.object(depth + 1),
            _ => self.of_type(t, depth + 1),
        };
        (0..n).map(one).collect::<Result<_>>().map(Value::List)
    }
}
