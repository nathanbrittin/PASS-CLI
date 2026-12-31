//! A minimal Parquet writer for the tables of an mzPeak archive: nested columns with their levels, row groups written as they fill, gzip pages, statistics and the page index.
//! `TableWriter` never seeks: every byte goes to the `Write` of the call, so the file can be the member of an archive that is written as a stream.
//! The bytes depend only on the rows: the site, the app and the CLI give the same file.
mod column;
mod encode;
mod schema;
mod thrift_out;

pub use schema::{Coding, Kind, Node};

use std::io::{Result, Write};

use column::{Column, Range};
use schema::Shape;
use thrift_out::Out;

/// Rows after which a row group is closed (`points` closes it between two entities).
const GROUP: u64 = 1 << 20;
const MAGIC: &[u8] = b"PAR1";
const CODEC_GZIP: i32 = 2;

/// A value of a row, in the shape of its column.
#[derive(Debug, Clone, PartialEq, Default)]
pub enum Val {
    #[default]
    Null,
    Bool(bool),
    Int(i64),
    Float(f64),
    Text(String),
    /// The items of a list of 8-bit integers.
    Bytes(Vec<u8>),
    Group(Vec<Val>),
    List(Vec<Val>),
}

struct Chunk {
    offset: u64,
    packed: u64,
    raw: u64,
    values: u64,
    nulls: u64,
    range: Range,
    /// `(offset, bytes, first row)` of each page.
    pages: Vec<(u64, u64, u64)>,
    /// Minimum, maximum and nulls of each page.
    stats: Vec<(Range, u64, u64)>,
}

struct Group {
    rows: u64,
    chunks: Vec<Chunk>,
}

pub struct TableWriter {
    nodes: Vec<Node>,
    cols: Vec<Column>,
    groups: Vec<Group>,
    /// Bytes written so far.
    pos: u64,
    /// Rows of the group in progress.
    rows: u64,
}

fn put(out: &mut dyn Write, pos: &mut u64, b: &[u8]) -> Result<()> {
    out.write_all(b)?;
    *pos += b.len() as u64;
    Ok(())
}

impl TableWriter {
    pub fn new(nodes: Vec<Node>) -> TableWriter {
        let cols = schema::leaves(&nodes)
            .into_iter()
            .map(Column::new)
            .collect();
        TableWriter {
            nodes,
            cols,
            groups: Vec::new(),
            pos: 0,
            rows: 0,
        }
    }

    /// One row: a value for each top column. A value of another shape than its column is written as null.
    pub fn row(&mut self, out: &mut dyn Write, vals: &[Val]) -> Result<()> {
        let mut at = 0;
        for (i, n) in self.nodes.iter().enumerate() {
            shred(
                n,
                vals.get(i).unwrap_or(&Val::Null),
                0,
                0,
                0,
                &mut at,
                &mut self.cols,
            );
        }
        self.advance(out, 1)
    }

    /// The `n` points of the entity `index`, for a table whose only top column is a group with the index first and then flat columns: `arrays` are their plain
    /// little-endian values, `None` where the entity has no such array.
    pub fn points(
        &mut self,
        out: &mut dyn Write,
        index: u64,
        n: usize,
        arrays: &[Option<&[u8]>],
    ) -> Result<()> {
        let Some((first, rest)) = self.cols.split_first_mut() else {
            return Ok(());
        };
        first.level(first.leaf.max_def, 0, n);
        let le = index.to_le_bytes();
        first
            .plain_mut()
            .extend(std::iter::repeat_n(le, n).flatten());
        for (i, c) in rest.iter_mut().enumerate() {
            let a = arrays.get(i).copied().flatten();
            let a = a.filter(|a| a.len() == n * column::width(c.leaf.kind));
            c.level(
                if a.is_some() {
                    c.leaf.max_def
                } else {
                    c.leaf.max_def - 1
                },
                0,
                n,
            );
            c.plain_mut().extend_from_slice(a.unwrap_or_default());
        }
        self.advance(out, n as u64)
    }

    fn advance(&mut self, out: &mut dyn Write, n: u64) -> Result<()> {
        self.start(out)?;
        self.rows += n;
        for c in &mut self.cols {
            c.row_end(self.rows)?;
        }
        if self.rows >= GROUP {
            self.flush(out)?;
        }
        Ok(())
    }

    fn start(&mut self, out: &mut dyn Write) -> Result<()> {
        if self.pos == 0 {
            put(out, &mut self.pos, MAGIC)?;
        }
        Ok(())
    }

    /// Writes the row group in progress.
    fn flush(&mut self, out: &mut dyn Write) -> Result<()> {
        if self.rows == 0 {
            return Ok(());
        }
        let mut chunks = Vec::with_capacity(self.cols.len());
        for c in &mut self.cols {
            c.cut(self.rows)?;
            let (pages, raw) = c.take();
            let mut k = Chunk {
                offset: self.pos,
                packed: 0,
                raw,
                values: 0,
                nulls: 0,
                range: None,
                pages: Vec::new(),
                stats: Vec::new(),
            };
            for p in pages {
                k.pages.push((self.pos, p.bytes.len() as u64, p.first_row));
                put(out, &mut self.pos, &p.bytes)?;
                k.values += p.values;
                k.nulls += p.nulls;
                k.range = wider(c.leaf.kind, k.range.take(), &p.range);
                k.stats.push((p.range, p.nulls, p.values));
            }
            k.packed = self.pos - k.offset;
            chunks.push(k);
        }
        let rows = std::mem::take(&mut self.rows);
        self.groups.push(Group { rows, chunks });
        Ok(())
    }

    /// Closes the file with its page index and its footer; `kv` is the key-value metadata.
    pub fn finish(mut self, out: &mut dyn Write, kv: &[(&str, &str)]) -> Result<()> {
        self.start(out)?;
        self.flush(out)?;
        let (mut at_columns, mut at_offsets) = (Vec::new(), Vec::new());
        for g in &self.groups {
            for (c, k) in self.cols.iter().zip(&g.chunks) {
                let b = column_index(c.leaf.kind, k);
                at_columns.push((self.pos, b.len() as u64));
                put(out, &mut self.pos, &b)?;
            }
        }
        for g in &self.groups {
            for k in &g.chunks {
                let b = offset_index(k);
                at_offsets.push((self.pos, b.len() as u64));
                put(out, &mut self.pos, &b)?;
            }
        }
        let foot = self.footer(kv, &at_columns, &at_offsets);
        put(out, &mut self.pos, &foot)?;
        put(out, &mut self.pos, &(foot.len() as u32).to_le_bytes())?;
        put(out, &mut self.pos, MAGIC)
    }

    fn footer(
        &self,
        kv: &[(&str, &str)],
        columns: &[(u64, u64)],
        offsets: &[(u64, u64)],
    ) -> Vec<u8> {
        let mut o = Out::default();
        o.begin().i32(1, 2);
        schema::write(&mut o, &self.nodes);
        o.i64(3, self.groups.iter().map(|g| g.rows).sum::<u64>() as i64);
        o.list(4, thrift_out::STRUCT, self.groups.len());
        let mut n = 0;
        for (i, g) in self.groups.iter().enumerate() {
            o.begin().list(1, thrift_out::STRUCT, g.chunks.len());
            for (c, k) in self.cols.iter().zip(&g.chunks) {
                o.begin().i64(2, 0).sub(3, |o| chunk_meta(o, c, k));
                o.i64(4, offsets[n].0 as i64).i32(5, offsets[n].1 as i32);
                if columns[n].1 > 0 {
                    o.i64(6, columns[n].0 as i64).i32(7, columns[n].1 as i32);
                }
                o.end();
                n += 1;
            }
            o.i64(2, g.chunks.iter().map(|k| k.raw).sum::<u64>() as i64);
            o.i64(3, g.rows as i64);
            o.i64(5, g.chunks.first().map_or(0, |k| k.offset) as i64);
            o.i64(6, g.chunks.iter().map(|k| k.packed).sum::<u64>() as i64);
            o.i16(7, i as i16).end();
        }
        o.list(5, thrift_out::STRUCT, kv.len());
        for (k, v) in kv {
            o.begin().bin(1, k.as_bytes()).bin(2, v.as_bytes()).end();
        }
        o.bin(
            6,
            concat!("mzlab-parquet version ", env!("CARGO_PKG_VERSION")).as_bytes(),
        );
        // every column is in the order of its type: without this a reader ignores the minimum and the maximum
        o.list(7, thrift_out::STRUCT, self.cols.len());
        for _ in &self.cols {
            o.begin().sub(1, |_| {}).end();
        }
        o.end();
        o.buf
    }
}

fn wider(k: Kind, a: Range, b: &Range) -> Range {
    match (a, b) {
        (None, b) => b.clone(),
        (a, None) => a,
        (Some((lo, hi)), Some((l, h))) => Some((
            if column::before(k, l, &lo) {
                l.clone()
            } else {
                lo
            },
            if column::before(k, &hi, h) {
                h.clone()
            } else {
                hi
            },
        )),
    }
}

fn chunk_meta(o: &mut Out, c: &Column, k: &Chunk) {
    let l = &c.leaf;
    o.i32(1, schema::physical(l.kind));
    o.list(2, thrift_out::I32, 2);
    for e in [l.coding.code(), 3] {
        thrift_out::zigzag(&mut o.buf, i64::from(e));
    }
    o.list(3, thrift_out::BIN, l.path.len());
    l.path.iter().for_each(|p| o.raw_bin(p.as_bytes()));
    o.i32(4, CODEC_GZIP).i64(5, k.values as i64);
    o.i64(6, k.raw as i64).i64(7, k.packed as i64);
    o.i64(9, k.offset as i64);
    o.sub(12, |o| {
        o.i64(3, k.nulls as i64);
        if let Some((lo, hi)) = &k.range {
            o.bin(5, hi).bin(6, lo);
        }
    });
}

/// Empty when a page has values and no minimum (only values that are not numbers): the format has no way to say it.
fn column_index(kind: Kind, k: &Chunk) -> Vec<u8> {
    if k.stats.iter().any(|(r, nulls, n)| r.is_none() && nulls < n) {
        return Vec::new();
    }
    let mut o = Out::default();
    let none = (Vec::new(), Vec::new());
    o.begin().list(1, 1, k.stats.len());
    k.stats
        .iter()
        .for_each(|(r, ..)| o.buf.push(if r.is_none() { 1 } else { 2 }));
    let ranges: Vec<_> = k
        .stats
        .iter()
        .map(|s| s.0.as_ref().unwrap_or(&none))
        .collect();
    o.list(2, thrift_out::BIN, ranges.len());
    ranges.iter().for_each(|r| o.raw_bin(&r.0));
    o.list(3, thrift_out::BIN, ranges.len());
    ranges.iter().for_each(|r| o.raw_bin(&r.1));
    let full: Vec<_> = k.stats.iter().filter_map(|s| s.0.as_ref()).collect();
    let up = full.windows(2).all(|w| {
        !column::before(kind, &w[1].0, &w[0].0) && !column::before(kind, &w[1].1, &w[0].1)
    });
    o.i32(4, i32::from(up))
        .list(5, thrift_out::I64, k.stats.len());
    k.stats
        .iter()
        .for_each(|s| thrift_out::zigzag(&mut o.buf, s.1 as i64));
    o.end();
    o.buf
}

fn offset_index(k: &Chunk) -> Vec<u8> {
    let mut o = Out::default();
    o.begin().list(1, thrift_out::STRUCT, k.pages.len());
    for (at, bytes, row) in &k.pages {
        o.begin().i64(1, *at as i64).i32(2, *bytes as i32);
        o.i64(3, *row as i64).end();
    }
    o.end();
    o.buf
}

/// The record shredding of the format: `def` is the level reached above `n`, `rep` the level of this occurrence, `depth` the lists above.
fn shred(n: &Node, v: &Val, def: u8, rep: u8, depth: u8, at: &mut usize, cols: &mut [Column]) {
    let here = def + u8::from(n.optional);
    match (&n.shape, v) {
        (Shape::Group(c), Val::Group(vals)) => {
            for (i, c) in c.iter().enumerate() {
                shred(
                    c,
                    vals.get(i).unwrap_or(&Val::Null),
                    here,
                    rep,
                    depth,
                    at,
                    cols,
                );
            }
        }
        (Shape::List(item), Val::Bytes(b))
            if !b.is_empty() && matches!(item.shape, Shape::Leaf(..)) =>
        {
            let full = here + 1 + u8::from(item.optional);
            let c = &mut cols[*at];
            c.level(full, rep, 1);
            c.level(full, depth + 1, b.len() - 1);
            c.plain_mut()
                .extend(b.iter().flat_map(|b| u32::from(*b).to_le_bytes()));
            *at += 1;
        }
        (Shape::List(item), Val::List(l)) if !l.is_empty() => {
            let start = *at;
            for (i, v) in l.iter().enumerate() {
                *at = start;
                let r = if i == 0 { rep } else { depth + 1 };
                shred(item, v, here + 1, r, depth + 1, at, cols);
            }
        }
        (Shape::List(_), Val::List(_) | Val::Bytes(_)) => absent(n, here, rep, at, cols),
        (Shape::Leaf(kind, _), v) if !matches!(v, Val::Null) => {
            let c = &mut cols[*at];
            c.level(here, rep, 1);
            plain(*kind, v, c.plain_mut());
            *at += 1;
        }
        _ => absent(n, def, rep, at, cols),
    }
}

/// Every leaf below `n` without a value, defined up to `def`.
fn absent(n: &Node, def: u8, rep: u8, at: &mut usize, cols: &mut [Column]) {
    let k = schema::leaves(std::slice::from_ref(n)).len();
    for c in &mut cols[*at..*at + k] {
        c.level(def, rep, 1);
    }
    *at += k;
}

fn plain(k: Kind, v: &Val, o: &mut Vec<u8>) {
    let (i, f) = match v {
        Val::Int(i) => (*i, *i as f64),
        Val::Float(f) => (*f as i64, *f),
        Val::Bool(b) => (i64::from(*b), f64::from(*b)),
        _ => (0, 0.0),
    };
    match k {
        Kind::Bool => o.push(u8::from(i != 0)),
        Kind::I8 | Kind::U8 | Kind::I32 | Kind::U32 => o.extend((i as i32).to_le_bytes()),
        Kind::I64 | Kind::U64 => o.extend(i.to_le_bytes()),
        Kind::F32 => o.extend((f as f32).to_le_bytes()),
        Kind::F64 => o.extend(f.to_le_bytes()),
        Kind::Text => {
            let t = if let Val::Text(t) = v { t.as_str() } else { "" };
            o.extend((t.len() as u32).to_le_bytes());
            o.extend(t.as_bytes());
        }
    }
}
