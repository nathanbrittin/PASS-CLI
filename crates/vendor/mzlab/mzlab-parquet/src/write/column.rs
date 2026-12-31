//! One column of the row group being written: the page in progress, the pages already packed, their minimum and maximum.
use super::encode::{self, Levels};
use super::schema::{Coding, Kind, Leaf};
use super::thrift_out::Out;

/// Plain bytes after which a page is closed, at the end of a row.
const PAGE: usize = 1 << 20;
/// Longest text kept as a minimum or maximum: a longer one is cut (and the maximum raised).
const TEXT_STAT: usize = 64;

/// Minimum and maximum, as the plain bytes of the type.
pub(super) type Range = Option<(Vec<u8>, Vec<u8>)>;

pub(super) struct Page {
    /// Header and body, ready to write.
    pub bytes: Vec<u8>,
    pub first_row: u64,
    pub range: Range,
    pub nulls: u64,
    pub values: u64,
}

pub(super) struct Column {
    pub leaf: Leaf,
    plain: Vec<u8>,
    def: Levels,
    rep: Levels,
    /// Entries (values and nulls) and nulls of the page in progress.
    entries: u64,
    nulls: u64,
    first_row: u64,
    pub pages: Vec<Page>,
    /// Bytes of the pages before gzip, headers included.
    pub raw: u64,
}

impl Column {
    pub fn new(leaf: Leaf) -> Column {
        Column {
            leaf,
            plain: Vec::new(),
            def: Levels::default(),
            rep: Levels::default(),
            entries: 0,
            nulls: 0,
            first_row: 0,
            pages: Vec::new(),
            raw: 0,
        }
    }

    /// `n` entries of the same levels; the values themselves, if any, are appended by the caller with `plain_mut`.
    pub fn level(&mut self, def: u8, rep: u8, n: usize) {
        if self.leaf.max_def > 0 {
            self.def.push(def, n);
        }
        if self.leaf.max_rep > 0 {
            self.rep.push(rep, n);
        }
        self.entries += n as u64;
        if def < self.leaf.max_def {
            self.nulls += n as u64;
        }
    }

    /// Plain little-endian values; a boolean takes one byte here and is packed with its page.
    pub fn plain_mut(&mut self) -> &mut Vec<u8> {
        &mut self.plain
    }

    /// Called at the end of a row: `row` is the number of rows of the group so far.
    pub fn row_end(&mut self, row: u64) -> std::io::Result<()> {
        if self.plain.len() >= PAGE || self.entries >= PAGE as u64 {
            self.cut(row)?;
        }
        Ok(())
    }

    /// Closes the page in progress; the next one starts at `row`.
    pub fn cut(&mut self, row: u64) -> std::io::Result<()> {
        if self.entries == 0 {
            return Ok(());
        }
        let mut body = Vec::with_capacity(self.plain.len() + 64);
        self.rep.write(self.leaf.max_rep, &mut body);
        self.def.write(self.leaf.max_def, &mut body);
        let kind = self.leaf.kind;
        match self.leaf.coding {
            _ if kind == Kind::Bool => bits(&self.plain, &mut body),
            Coding::Plain => body.extend_from_slice(&self.plain),
            Coding::Delta => encode::delta(&self.plain, &mut body),
            Coding::Split => encode::split(&self.plain, width(kind), &mut body),
        }
        let packed = encode::gzip(&body)?;
        let mut o = Out::default();
        o.begin().i32(1, 0);
        o.i32(2, body.len() as i32).i32(3, packed.len() as i32);
        o.sub(5, |o| {
            o.i32(1, self.entries as i32);
            o.i32(2, self.leaf.coding.code()).i32(3, 3).i32(4, 3);
        });
        o.end();
        self.raw += (o.buf.len() + body.len()) as u64;
        o.buf.extend_from_slice(&packed);
        self.pages.push(Page {
            bytes: o.buf,
            first_row: self.first_row,
            range: range(kind, &self.plain),
            nulls: self.nulls,
            values: self.entries,
        });
        self.plain.clear();
        self.def.clear();
        self.rep.clear();
        (self.entries, self.nulls, self.first_row) = (0, 0, row);
        Ok(())
    }

    /// The pages of the group, handed over; the column starts again.
    pub fn take(&mut self) -> (Vec<Page>, u64) {
        self.first_row = 0;
        (
            std::mem::take(&mut self.pages),
            std::mem::take(&mut self.raw),
        )
    }
}

pub(super) fn width(k: Kind) -> usize {
    match k {
        Kind::I64 | Kind::U64 | Kind::F64 => 8,
        _ => 4,
    }
}

fn bits(v: &[u8], out: &mut Vec<u8>) {
    out.extend(v.chunks(8).map(|c| {
        c.iter()
            .enumerate()
            .fold(0u8, |a, (i, b)| a | (u8::from(*b != 0) << i))
    }));
}

/// The number of a plain value, for comparisons (`None`: not a number, a text).
fn number(k: Kind, b: &[u8]) -> Option<f64> {
    let v = match (k, b) {
        (Kind::Text, _) => return None,
        (Kind::Bool, [a, ..]) => f64::from(*a),
        (Kind::F32, [a, b, c, d]) => f64::from(f32::from_le_bytes([*a, *b, *c, *d])),
        (Kind::F64, [a, b, c, d, e, f, g, h]) => {
            f64::from_le_bytes([*a, *b, *c, *d, *e, *f, *g, *h])
        }
        (_, [a, b, c, d]) => f64::from(i32::from_le_bytes([*a, *b, *c, *d])),
        _ => return None,
    };
    (!v.is_nan()).then_some(v)
}

/// Whether `a` is before `b` in the order of the column.
pub(super) fn before(k: Kind, a: &[u8], b: &[u8]) -> bool {
    match (k, <[u8; 8]>::try_from(a), <[u8; 8]>::try_from(b)) {
        (Kind::Text, ..) => a < b,
        (Kind::I64 | Kind::U64, Ok(a), Ok(b)) => i64::from_le_bytes(a) < i64::from_le_bytes(b),
        _ => number(k, a) < number(k, b),
    }
}

fn range(k: Kind, plain: &[u8]) -> Range {
    let mut r: Option<(&[u8], &[u8])> = None;
    let mut put = |v| {
        r = Some(match r {
            None => (v, v),
            Some((lo, hi)) => (
                if before(k, v, lo) { v } else { lo },
                if before(k, hi, v) { v } else { hi },
            ),
        })
    };
    if k == Kind::Text {
        let mut rest = plain;
        while let Some((n, tail)) = rest.split_first_chunk::<4>() {
            let n = (u32::from_le_bytes(*n) as usize).min(tail.len());
            let (v, next) = tail.split_at(n);
            put(v);
            rest = next;
        }
        let (lo, hi) = r?;
        return Some((lo[..floor(lo)].to_vec(), raised(hi)?));
    }
    let w = if k == Kind::Bool { 1 } else { width(k) };
    let float = matches!(k, Kind::F32 | Kind::F64);
    for v in plain.chunks_exact(w) {
        if !float || number(k, v).is_some() {
            put(v);
        }
    }
    let (lo, hi) = r?;
    let (mut lo, mut hi) = (lo.to_vec(), hi.to_vec());
    if float {
        // the format asks for -0 as a minimum of zero and +0 as a maximum: a reader may compare the bits
        if number(k, &lo) == Some(0.0) {
            lo[w - 1] |= 0x80;
        }
        if number(k, &hi) == Some(0.0) {
            hi[w - 1] &= 0x7F;
        }
    }
    Some((lo, hi))
}

/// The end of the longest whole UTF-8 prefix of at most `TEXT_STAT` bytes.
fn floor(t: &[u8]) -> usize {
    let mut n = t.len().min(TEXT_STAT);
    while n > 0 && n < t.len() && t[n] & 0xC0 == 0x80 {
        n -= 1;
    }
    n
}

/// `t`, or when it is cut a text that is not below it: the last ASCII letter that can go up by one goes up, and the rest is left out.
fn raised(t: &[u8]) -> Option<Vec<u8>> {
    let n = floor(t);
    if n == t.len() {
        return Some(t.to_vec());
    }
    let i = t[..n].iter().rposition(|b| *b < 0x7E)?;
    let mut v = t[..=i].to_vec();
    v[i] += 1;
    Some(v)
}
