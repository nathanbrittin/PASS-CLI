//! The values of a column: variable-length bytes stored back to back, and the typed vectors a page decodes to.
use crate::meta::Phys;
use crate::{Error, Result};

/// Variable-length values stored back to back: value `i` is `data[ends[i-1]..ends[i]]`.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Bytes {
    pub data: Vec<u8>,
    pub ends: Vec<usize>,
}

impl Bytes {
    pub fn len(&self) -> usize {
        self.ends.len()
    }
    pub fn is_empty(&self) -> bool {
        self.ends.is_empty()
    }
    pub fn get(&self, i: usize) -> &[u8] {
        let a = if i == 0 { 0 } else { self.ends[i - 1] };
        &self.data[a..self.ends[i]]
    }
    pub(crate) fn push(&mut self, v: &[u8]) {
        self.data.extend_from_slice(v);
        self.ends.push(self.data.len());
    }
}

/// The values that are not null, by physical type (INT96 and fixed-length arrays are `Bytes`).
#[derive(Debug, Clone, PartialEq)]
pub enum Values {
    Bool(Vec<bool>),
    I32(Vec<i32>),
    I64(Vec<i64>),
    F32(Vec<f32>),
    F64(Vec<f64>),
    Bytes(Bytes),
}

impl Values {
    pub(crate) fn empty(p: Phys) -> Values {
        match p {
            Phys::Bool => Values::Bool(Vec::new()),
            Phys::Int32 => Values::I32(Vec::new()),
            Phys::Int64 => Values::I64(Vec::new()),
            Phys::Float => Values::F32(Vec::new()),
            Phys::Double => Values::F64(Vec::new()),
            Phys::Int96 | Phys::ByteArray | Phys::Fixed(_) => Values::Bytes(Bytes::default()),
        }
    }
    pub fn len(&self) -> usize {
        match self {
            Values::Bool(v) => v.len(),
            Values::I32(v) => v.len(),
            Values::I64(v) => v.len(),
            Values::F32(v) => v.len(),
            Values::F64(v) => v.len(),
            Values::Bytes(v) => v.len(),
        }
    }
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }
    pub(crate) fn append(&mut self, o: Values) {
        match (self, o) {
            (Values::Bool(a), Values::Bool(b)) => a.extend(b),
            (Values::I32(a), Values::I32(b)) => a.extend(b),
            (Values::I64(a), Values::I64(b)) => a.extend(b),
            (Values::F32(a), Values::F32(b)) => a.extend(b),
            (Values::F64(a), Values::F64(b)) => a.extend(b),
            (Values::Bytes(a), Values::Bytes(b)) => {
                let base = a.data.len();
                a.data.extend(b.data);
                a.ends.extend(b.ends.into_iter().map(|e| e + base));
            }
            _ => {}
        }
    }
    /// Values `idx` of a dictionary, in that order.
    pub(crate) fn gather(&self, idx: &[u32]) -> Result<Values> {
        fn pick<T: Copy>(d: &[T], idx: &[u32]) -> Result<Vec<T>> {
            idx.iter()
                .map(|i| {
                    d.get(*i as usize)
                        .copied()
                        .ok_or_else(|| Error::damaged("dictionary index out of range"))
                })
                .collect()
        }
        Ok(match self {
            Values::Bool(d) => Values::Bool(pick(d, idx)?),
            Values::I32(d) => Values::I32(pick(d, idx)?),
            Values::I64(d) => Values::I64(pick(d, idx)?),
            Values::F32(d) => Values::F32(pick(d, idx)?),
            Values::F64(d) => Values::F64(pick(d, idx)?),
            Values::Bytes(d) => {
                let mut o = Bytes::default();
                for i in idx {
                    if *i as usize >= d.len() {
                        return Err(Error::damaged("dictionary index out of range"));
                    }
                    o.push(d.get(*i as usize));
                }
                Values::Bytes(o)
            }
        })
    }
}
