//! A read-only SQLite 3 reader without an SQL engine, for the `analysis.tdf` / `analysis.tsf` of a Bruker `.d` folder: the 100-byte header, the page size, the b-tree of a table (interior pages and
//! leaves), varints, the record format, overflow pages and `sqlite_schema` to find a table by name. Written from the public file-format description (https://www.sqlite.org/fileformat2.html).
//! Every page pointer, length and count read from the file passes through `Limiti`; a page is visited once (a cycle is an error), the depth of the b-tree is bounded and so are the
//! bytes of an overflow chain. A write-ahead log (`analysis.tdf-wal`, left by an acquisition that did not close its database) is read too: the latest committed frame of each page wins.

use super::sqlite_schema::{columns_of, typed};

use super::sqlite_wal::read_wal;

use mzlab_core::error::{Error, Result};

use mzlab_core::idxread::ReadAt;

use mzlab_core::readers::Limits;

use std::collections::{HashMap, HashSet};

mod cols;
use cols::{blank_end, record_in, value};
#[cfg(any(feature = "uimf", feature = "mzdb", feature = "tutte"))]
mod seek;
#[cfg(any(feature = "uimf", feature = "mzdb", feature = "tutte"))]
pub use seek::Range;
mod walk;

const MAGIC: &[u8; 16] = b"SQLite format 3\0";

/// The pages of a b-tree interior or leaf, of a table.
const INT_TAB: u8 = 5;

const LEAF_TAB: u8 = 13;

/// The pages of the b-tree of a `WITHOUT ROWID` table (an index tree whose keys are the rows).
const INT_IDX: u8 = 2;

const LEAF_IDX: u8 = 10;

impl Val {
    pub fn f64(&self) -> Option<f64> {
        match self {
            Val::Int(i) => Some(*i as f64),
            Val::Real(r) => Some(*r),
            _ => None,
        }
    }
    pub fn i64(&self) -> Option<i64> {
        match self {
            Val::Int(i) => Some(*i),
            Val::Real(r) if r.fract() == 0.0 && r.abs() < 9.0e18 => Some(*r as i64),
            _ => None,
        }
    }
    pub fn text(&self) -> Option<&str> {
        match self {
            Val::Text(t) => Some(t),
            _ => None,
        }
    }
    /// The value as the text a person reads (numbers as they print; `None` for NULL and blobs).
    pub fn as_text(&self) -> Option<String> {
        match self {
            Val::Text(t) => Some(t.clone()),
            Val::Int(i) => Some(i.to_string()),
            Val::Real(r) => Some(r.to_string()),
            _ => None,
        }
    }
}

impl Table {
    pub fn col(&self, name: &str) -> Option<usize> {
        self.colonne
            .iter()
            .position(|c| c.eq_ignore_ascii_case(name))
    }
}

impl Sqlite {
    /// Opens the database `main` of `dim` bytes (with its write-ahead log `wal`, when the folder has one) and reads its `sqlite_schema`.
    pub fn open(
        main: Box<dyn ReadAt>,
        dim: u64,
        wal: Option<(Box<dyn ReadAt>, u64)>,
        limits: &Limits,
    ) -> Result<Sqlite> {
        let mut s = Sqlite {
            main,
            dim,
            main_pages: 0,
            wal: None,
            page: 0,
            useful: 0,
            pagine: 0,
            tables: Vec::new(),
            limits: *limits,
            tolerant: false,
            typed: false,
            short_zero: false,
            skips: (0, 0),
            left_out: Vec::new(),
        };
        let mut h = [0u8; 100];
        let read_items = (dim as usize).min(100);
        s.main
            .read_at(0, &mut h[..read_items])
            .map_err(|_| broken("short read"))?;
        let mut commit = None;
        if let Some((mut w, wdim)) = wal
            && let Some((page, map, pages)) = read_wal(&mut *w, wdim, limits)?
        {
            s.page = page;
            commit = Some(pages);
            s.wal = Some((w, map));
        }
        if s.page == 0 {
            let raw = u16_be(&h, 16).ok_or_else(|| broken("header"))?;
            s.page = if raw == 1 { 65536 } else { raw };
        }
        if !(512..=65536).contains(&s.page) || !s.page.is_power_of_two() {
            return Err(broken("page size"));
        }
        s.main_pages = dim / s.page as u64;
        s.pagine = commit.filter(|&n| n > 0).unwrap_or(s.main_pages);
        limits.ok_entries(s.pagine)?;
        // page 1 may live in the log only: its first 100 bytes are the header of the database
        let p1 = s.page_n(1)?;
        if p1.len() < 100 || &p1[..16] != MAGIC {
            return Err(broken("not a database"));
        }
        s.useful = s
            .page
            .checked_sub(usize::from(p1[20]))
            .filter(|&u| u >= 480)
            .ok_or_else(|| broken("reserved space"))?;
        if p1[56..60] != [0, 0, 0, 1] && p1[56..60] != [0, 0, 0, 0] {
            return Err(broken("text encoding"));
        }
        s.short_zero = p1[44..48] == [0, 0, 0, 4];
        s.read_schema()?;
        Ok(s)
    }

    /// The tables of `sqlite_schema` (page 1): name, root page, columns.
    fn read_schema(&mut self) -> Result<()> {
        let mut rows = Vec::new();
        self.walk(1, |_, v| {
            rows.push(v);
            Ok(true)
        })?;
        for v in rows {
            if v.first().and_then(Val::text) == Some("table") {
                let (Some(name), Some(root), Some(sql)) = (
                    v.get(1).and_then(Val::text),
                    v.get(3).and_then(Val::i64),
                    v.get(4).and_then(Val::text),
                ) else {
                    continue;
                };
                // a table whose text was never written would pass for one that the file lacks
                if sql.contains('\0') {
                    return Err(broken("the text of a table"));
                }
                let (columns, alias_rowid, order) = columns_of(sql);
                self.tables.push(Table {
                    name: name.to_string(),
                    radice: u32::try_from(root).unwrap_or(0),
                    colonne: columns,
                    alias_rowid,
                    ordine: order,
                    typed: self.short_zero && typed(sql),
                });
            }
        }
        Ok(())
    }

    /// Is the file shorter than the pages its header counts?
    #[cfg(any(feature = "mzdb", feature = "tutte"))]
    pub fn short(&mut self) -> bool {
        let mut b = [0u8; 4];
        let read = self.main.read_at(28, &mut b).is_ok();
        read && u64::from(u32::from_be_bytes(b)) * self.page as u64 > self.dim
    }

    /// The main file, for a reader that goes on with it after the tables.
    pub fn into_main(self) -> Box<dyn ReadAt> {
        self.main
    }

    /// SHA-1 of the main file of the database (not of its log).
    pub fn sha1(&mut self) -> Option<String> {
        mzlab_core::method::sha1_hex(&mut self.main, self.dim).ok()
    }

    pub fn table(&self, name: &str) -> Option<&Table> {
        self.tables
            .iter()
            .find(|t| t.name.eq_ignore_ascii_case(name))
    }

    /// The name of every table with its columns, in the order of the file.
    pub fn layout(&self) -> impl Iterator<Item = (&str, Vec<&str>)> {
        self.tables.iter().map(|t| {
            (
                t.name.as_str(),
                t.colonne.iter().map(String::as_str).collect(),
            )
        })
    }

    /// Whether the database came with a log whose frames were applied.
    pub fn with_wal(&self) -> bool {
        self.wal.as_ref().is_some_and(|(_, m)| !m.is_empty())
    }

    fn page_n(&mut self, n: u32) -> Result<Vec<u8>> {
        let mut p = Vec::new();
        self.page_in(n, &mut p)?;
        Ok(p)
    }

    /// Page `n` into `buf` (its capacity is kept from one page to the next); the log wins over the main file.
    fn page_in(&mut self, n: u32, buf: &mut Vec<u8>) -> Result<()> {
        if n == 0 || u64::from(n) > self.pagine {
            return Err(broken("page number"));
        }
        let page = self.page;
        if let Some((w, map)) = &mut self.wal
            && let Some(&off) = map.get(&n)
        {
            return read_into(&mut **w, off, page, buf);
        }
        if u64::from(n) > self.main_pages {
            return Err(broken("page beyond the file"));
        }
        read_into(&mut self.main, (u64::from(n) - 1) * page as u64, page, buf)
    }

    /// Calls `f(rowid, values)` for each row of the table rooted at `radice`, in rowid order; `f` returns `false` to stop. Rows are visited once: the walk is iterative, bounded in depth and
    /// in pages (a page that comes twice is a cycle). The value of an `INTEGER PRIMARY KEY` column is NULL in the record: use `righe` for the tables of the schema.
    pub fn walk<F>(&mut self, root: u32, mut f: F) -> Result<()>
    where
        F: FnMut(i64, Vec<Val>) -> Result<bool>,
    {
        self.walk_with(root, None, |rowid, v| f(rowid, std::mem::take(v)))
    }

    /// The header of page `n` held in `p`: where it starts, its type, its number of cells and where the cell pointers begin.
    fn page_header(&self, p: &[u8], n: u32) -> Result<(usize, u8, usize, usize)> {
        let base = if n == 1 { 100 } else { 0 };
        let kind = *p.get(base).ok_or_else(|| broken("page"))?;
        let ncells = u16_be(p, base + 3).ok_or_else(|| broken("page"))?;
        let cap = base
            + if matches!(kind, INT_TAB | INT_IDX) {
                12
            } else {
                8
            };
        // a page without rows still says where its cells start (0 is 65536)
        if ncells == 0 && self.page < 65536 && u16_be(p, base + 5) == Some(0) {
            return Err(broken("a blank page"));
        }
        if cap + 2 * ncells > self.page {
            return Err(broken("cell count"));
        }
        Ok((base, kind, ncells, cap))
    }

    /// The bytes of a record of `tot` that lie in its page; the rest is in overflow pages.
    fn local(&self, tot: u64, index: bool) -> usize {
        let u = self.useful;
        let x = if index {
            (u - 12) * 64 / 255 - 23
        } else {
            u - 35
        };
        if tot <= x as u64 {
            tot as usize
        } else {
            let m = ((u - 12) * 32 / 255) - 23;
            let k = m + (tot as usize - m) % (u - 4);
            if k <= x {
                k
            } else {
                m
            }
        }
    }

    /// A cell: payload (with its overflow chain) decoded into values; `indice`: a cell of an index tree (no rowid, other payload limit), `c` at its payload size.
    /// The values go to `out` (`voglio` as in `scorri_con`), the rowid is returned; `q` is the page buffer of the overflow chain.
    fn cell(
        &mut self,
        p: &[u8],
        c: usize,
        index: bool,
        want: Option<&[bool]>,
        q: &mut Vec<u8>,
        out: &mut Vec<Val>,
    ) -> Result<i64> {
        let (tot, a) = varint(p.get(c..).unwrap_or(&[])).ok_or_else(|| broken("cell"))?;
        let (rowid, b) = if index {
            (0, 0)
        } else {
            varint(p.get(c + a..).unwrap_or(&[])).ok_or_else(|| broken("cell"))?
        };
        let start = c + a + b;
        let u = self.useful;
        // every overflow page holds u - 4 bytes and comes once: a payload larger than the pages of the file, or a chain that meets a page again, is not read
        if tot > self.pagine.saturating_mul(u as u64) {
            return Err(broken("overflow payload"));
        }
        self.limits.fits(tot)?;
        let local = self.local(tot, index);
        let local_p = p
            .get(start..start + local)
            .ok_or_else(|| broken("cell payload"))?;
        if (local as u64) >= tot {
            // the first row of a page ends where the page does: a copy with a blank end takes it first
            if self.typed && start + local == u && blank_end(local_p) {
                return Err(broken("a record that ends blank"));
            }
            // no overflow: the record is read where it lies in the page
            record_in(local_p, &self.limits, want, out)?;
            return Ok(rowid as i64);
        }
        let mut data = local_p.to_vec();
        let mut next = u32_be(p, start + local).ok_or_else(|| broken("overflow"))?;
        let mut seen = HashSet::new();
        while (data.len() as u64) < tot {
            if !seen.insert(next) {
                return Err(broken("overflow chain"));
            }
            self.page_in(next, q)?;
            next = u32_be(q, 0).ok_or_else(|| broken("overflow"))?;
            let remains = (tot as usize - data.len()).min(u - 4);
            data.extend_from_slice(q.get(4..4 + remains).ok_or_else(|| broken("overflow"))?);
        }
        record_in(&data, &self.limits, want, out)?;
        Ok(rowid as i64)
    }

    /// All rows of table `t` with the `INTEGER PRIMARY KEY` column filled in from the rowid.
    pub fn rows<F>(&mut self, t: &Table, mut f: F) -> Result<()>
    where
        F: FnMut(&[Val]) -> Result<bool>,
    {
        self.typed = t.typed;
        let read = self.walk(t.radice, |rowid, mut v| {
            if let Some(o) = &t.ordine {
                let mut r = vec![Val::Null; t.colonne.len().max(v.len())];
                for (pos, val) in v.into_iter().enumerate() {
                    if let Some(&col) = o.get(pos) {
                        r[col] = val;
                    }
                }
                return f(&r);
            }
            if let Some(a) = t.alias_rowid
                && matches!(v.get(a), Some(Val::Null))
            {
                v[a] = Val::Int(rowid);
            }
            f(&v)
        });
        self.typed = false;
        read
    }
}

pub(super) fn broken(m: &str) -> Error {
    Error::new("err.file.brukerDamaged").with("detail", format!("sqlite: {m}"))
}

/// A value of a record.
#[derive(Debug, Clone, PartialEq)]
pub enum Val {
    Null,
    Int(i64),
    Real(f64),
    Text(String),
    Blob(Vec<u8>),
}

/// A table of the file: its root page, the names of its columns (from the `CREATE TABLE` text) and which column is the alias of the rowid.
#[derive(Debug, Clone)]
pub struct Table {
    pub name: String,
    pub radice: u32,
    pub colonne: Vec<String>,
    /// Index of the `INTEGER PRIMARY KEY` column, whose record value is NULL (the rowid stands for it).
    pub alias_rowid: Option<usize>,
    /// `WITHOUT ROWID` table: the column stored at each position of the record (the primary key comes first).
    pub ordine: Option<Vec<usize>>,
    /// Every column has a type and a whole zero takes no bytes (`blank_end`).
    pub typed: bool,
}

pub struct Sqlite {
    main: Box<dyn ReadAt>,
    dim: u64,
    /// Pages of the main file.
    main_pages: u64,
    /// The write-ahead log: its bytes and, for each page, the offset of its latest committed frame.
    wal: Option<(Box<dyn ReadAt>, HashMap<u32, u64>)>,
    page: usize,
    /// Bytes of a page usable by cells (page size minus the reserved space).
    useful: usize,
    pagine: u64,
    tables: Vec<Table>,
    limits: Limits,
    /// Leave out a damaged page (with what hangs from it) or record and count it, instead of stopping the walk (`walk_with`); off by default.
    pub tolerant: bool,
    /// The table in reading has a type for every column.
    typed: bool,
    /// Schema format 4: before it (SQLite up to 3.7.9 by default) a whole zero was a byte of zero.
    short_zero: bool,
    /// Pages and records left out since the last `take_skips`.
    skips: (usize, usize),
    /// (table, pages, records) left out in `tolerant` mode, one entry per table (`note_skips`).
    pub left_out: Vec<(String, usize, usize)>,
}

/// Reads `n` bytes at `off` (an error when the file is shorter).
pub(super) fn read(d: &mut dyn ReadAt, off: u64, n: usize) -> Result<Vec<u8>> {
    let mut b = Vec::new();
    read_into(d, off, n, &mut b)?;
    Ok(b)
}

/// `leggi` into `b`, which keeps its capacity.
fn read_into(d: &mut dyn ReadAt, off: u64, n: usize, b: &mut Vec<u8>) -> Result<()> {
    b.clear();
    b.resize(n, 0);
    d.read_at(off, b).map_err(|_| broken("short read"))
}

/// A varint of up to 9 bytes at the start of `b`: (value, bytes used).
pub fn varint(b: &[u8]) -> Option<(u64, usize)> {
    let mut v: u64 = 0;
    for i in 0..8 {
        let x = *b.get(i)?;
        v = (v << 7) | u64::from(x & 0x7f);
        if x & 0x80 == 0 {
            return Some((v, i + 1));
        }
    }
    let x = *b.get(8)?;
    Some(((v << 8) | u64::from(x), 9))
}

fn u16_be(b: &[u8], o: usize) -> Option<usize> {
    Some(usize::from(u16::from_be_bytes([
        *b.get(o)?,
        *b.get(o + 1)?,
    ])))
}

pub(super) fn u32_be(b: &[u8], o: usize) -> Option<u32> {
    Some(u32::from_be_bytes(b.get(o..o + 4)?.try_into().ok()?))
}

/// The values of a record: header (size, serial types) then the bodies.
pub fn record(b: &[u8], limits: &Limits) -> Result<Vec<Val>> {
    let mut out = Vec::new();
    record_in(b, limits, None, &mut out)?;
    Ok(out)
}

enum Step {
    Page(u32, usize),
    Row(Vec<Val>),
}

#[cfg(test)]
mod prove {
    use super::*;

    #[test]
    fn long_varints() {
        assert_eq!(varint(&[0x05]), Some((5, 1)));
        assert_eq!(varint(&[0x81, 0x00]), Some((128, 2)));
        assert_eq!(varint(&[0xff; 9]), Some((u64::MAX, 9)));
        assert_eq!(varint(&[0xff; 8]), None);
    }
}
