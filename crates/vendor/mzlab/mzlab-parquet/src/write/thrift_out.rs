//! Thrift compact protocol, the writing side: only what the page headers, the page index and the footer of a Parquet file need.

/// One struct after the other in `buf`; the last field id of each open struct is on the stack.
#[derive(Default)]
pub(super) struct Out {
    pub buf: Vec<u8>,
    last: Vec<i16>,
}

pub(super) const I32: u8 = 5;
pub(super) const I64: u8 = 6;
pub(super) const BIN: u8 = 8;
pub(super) const STRUCT: u8 = 12;
const LIST: u8 = 9;

pub(super) fn varint(o: &mut Vec<u8>, mut v: u64) {
    while v >= 0x80 {
        o.push((v as u8) | 0x80);
        v >>= 7;
    }
    o.push(v as u8);
}

pub(super) fn zigzag(o: &mut Vec<u8>, v: i64) {
    varint(o, ((v << 1) ^ (v >> 63)) as u64);
}

impl Out {
    pub fn begin(&mut self) -> &mut Self {
        self.last.push(0);
        self
    }
    pub fn end(&mut self) -> &mut Self {
        self.buf.push(0);
        self.last.pop();
        self
    }
    fn head(&mut self, id: i16, ty: u8) {
        let last = self.last.last_mut().map_or(0, |l| std::mem::replace(l, id));
        match id - last {
            d @ 1..=15 => self.buf.push(((d as u8) << 4) | ty),
            _ => {
                self.buf.push(ty);
                zigzag(&mut self.buf, i64::from(id));
            }
        }
    }
    pub fn i32(&mut self, id: i16, v: i32) -> &mut Self {
        self.head(id, I32);
        zigzag(&mut self.buf, i64::from(v));
        self
    }
    pub fn i64(&mut self, id: i16, v: i64) -> &mut Self {
        self.head(id, I64);
        zigzag(&mut self.buf, v);
        self
    }
    pub fn i16(&mut self, id: i16, v: i16) -> &mut Self {
        self.head(id, 4);
        zigzag(&mut self.buf, i64::from(v));
        self
    }
    pub fn i8(&mut self, id: i16, v: i8) -> &mut Self {
        self.head(id, 3);
        self.buf.push(v as u8);
        self
    }
    pub fn bool(&mut self, id: i16, v: bool) -> &mut Self {
        self.head(id, if v { 1 } else { 2 });
        self
    }
    pub fn bin(&mut self, id: i16, v: &[u8]) -> &mut Self {
        self.head(id, BIN);
        self.raw_bin(v);
        self
    }
    /// A binary value inside a list.
    pub fn raw_bin(&mut self, v: &[u8]) {
        varint(&mut self.buf, v.len() as u64);
        self.buf.extend_from_slice(v);
    }
    /// A field that is a struct: `body` writes its fields.
    pub fn sub(&mut self, id: i16, body: impl FnOnce(&mut Out)) -> &mut Self {
        self.head(id, STRUCT);
        self.begin();
        body(self);
        self.end()
    }
    /// The head of a list field of `n` elements of type `ty`; the elements follow.
    pub fn list(&mut self, id: i16, ty: u8, n: usize) -> &mut Self {
        self.head(id, LIST);
        if n < 15 {
            self.buf.push(((n as u8) << 4) | ty);
        } else {
            self.buf.push(0xF0 | ty);
            varint(&mut self.buf, n as u64);
        }
        self
    }
}
