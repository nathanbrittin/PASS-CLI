//! A metadata table of the archive (Parquet) held in memory, column by column, with typed access to its scalar columns, its lists and its `parameters`.
use std::collections::HashMap;
use std::ops::Range;

use mzlab_parquet::{Column, ParquetFile, Values};

use super::container::Part;
use mzlab_core::error::Result;

pub struct Table {
    cols: HashMap<String, Column>,
    pub rows: usize,
}

#[derive(Debug, Clone, PartialEq)]
pub enum PVal {
    Int(i64),
    Float(f64),
    Text(String),
    Bool(bool),
}

/// One entry of a `parameters` list (a cvParam, or a userParam when it has no accession).
#[derive(Debug, Clone, PartialEq)]
pub struct Param {
    pub accession: Option<String>,
    pub name: String,
    pub value: Option<PVal>,
    pub unit: Option<String>,
}

/// The entries of one column as options, whatever its length (a leaf that is not in the file: all `None`).
struct Entries<'a> {
    c: Option<&'a Column>,
    n: usize,
}

impl Entries<'_> {
    fn texts(&self) -> Vec<Option<String>> {
        match self.c.map(|c| (c, &c.values)) {
            Some((c, Values::Bytes(b))) => {
                let v: Vec<String> = (0..b.len())
                    .map(|i| String::from_utf8_lossy(b.get(i)).into_owned())
                    .collect();
                c.spread(&v)
            }
            _ => vec![None; self.n],
        }
    }
    fn ints(&self) -> Vec<Option<i64>> {
        self.c
            .and_then(|c| c.ints().ok())
            .unwrap_or_else(|| vec![None; self.n])
    }
    fn floats(&self) -> Vec<Option<f64>> {
        self.c.and_then(|c| c.dense_f64().ok()).map_or_else(
            || vec![None; self.n],
            |v| v.into_iter().map(|x| (!x.is_nan()).then_some(x)).collect(),
        )
    }
    fn bools(&self) -> Vec<Option<bool>> {
        match self.c.map(|c| (c, &c.values)) {
            Some((c, Values::Bool(v))) => c.spread(v),
            _ => vec![None; self.n],
        }
    }
}

/// One entry per row whatever the column holds (a damaged file may give fewer or more): the missing ones are `None`.
fn fit<T>(mut v: Vec<Option<T>>, rows: usize) -> Vec<Option<T>> {
    v.truncate(rows);
    v.resize_with(rows, || None);
    v
}

impl Table {
    pub fn load(f: &mut ParquetFile<Part>, max_rows: u64) -> Result<Table> {
        if f.meta.num_rows > max_rows {
            return Err(mzlab_core::error::Error::memory_budget());
        }
        let mut cols = HashMap::new();
        for l in 0..f.meta.leaves.len() {
            // the entries of a list are `item` in the specification (Arrow), `element` for the writers that follow the Parquet one
            let name = f.meta.leaves[l].path.join(".");
            let name = name.replace(".list.element", ".list.item");
            cols.insert(
                name,
                f.read_all(l)
                    .map_err(|e| super::pq_with(e, "a table of the archive"))?,
            );
        }
        Ok(Table {
            cols,
            rows: f.meta.num_rows as usize,
        })
    }

    /// What a column holds: `t` text, `i` integer, `f` float, `b` boolean, `-` not in the table.
    pub fn kind(&self, path: &str) -> char {
        match self.cols.get(path).map(|c| &c.values) {
            Some(Values::Bytes(_)) => 't',
            Some(Values::I32(_) | Values::I64(_)) => 'i',
            Some(Values::F32(_) | Values::F64(_)) => 'f',
            Some(Values::Bool(_)) => 'b',
            None => '-',
        }
    }

    pub fn bools(&self, path: &str) -> Vec<Option<bool>> {
        fit(self.entries(path).bools(), self.rows)
    }

    pub fn has(&self, path: &str) -> bool {
        self.cols.contains_key(path)
    }

    fn entries(&self, path: &str) -> Entries<'_> {
        Entries {
            c: self.cols.get(path),
            n: self.rows,
        }
    }

    pub fn f64s(&self, path: &str) -> Vec<Option<f64>> {
        fit(self.entries(path).floats(), self.rows)
    }

    pub fn ints(&self, path: &str) -> Vec<Option<i64>> {
        fit(self.entries(path).ints(), self.rows)
    }

    pub fn texts(&self, path: &str) -> Vec<Option<String>> {
        fit(self.entries(path).texts(), self.rows)
    }

    /// The entries of each row of the list column `path` (one range per row; a null or empty list is an empty range).
    pub fn spans(&self, path: &str) -> Vec<Range<usize>> {
        let Some(c) = self.cols.get(path) else {
            return vec![0..0; self.rows];
        };
        c.row_spans()
    }

    /// The `parameters` of every row under `prefix` (`parameters`, `isolation_window.parameters`, ...).
    pub fn params(&self, prefix: &str) -> Vec<Vec<Param>> {
        let prefix = format!("{prefix}.list.item");
        let name = format!("{prefix}.name");
        if !self.has(&name) {
            return vec![Vec::new(); self.rows];
        }
        let all = self.params_at(&prefix);
        let of = |r: Range<usize>| r.filter_map(|i| all.get(i).cloned().flatten()).collect();
        let mut rows: Vec<Vec<Param>> = self.spans(&name).into_iter().map(of).collect();
        rows.resize(self.rows, Vec::new());
        rows
    }

    /// The parameter of each entry of the group `prefix`; `None` where it has no name.
    pub fn params_at(&self, prefix: &str) -> Vec<Option<Param>> {
        let key = |s: &str| format!("{prefix}.{s}");
        let (acc, unit, name) = (
            self.entries(&key("accession")).texts(),
            self.entries(&key("unit")).texts(),
            self.entries(&key("name")).texts(),
        );
        let (vi, vf) = (
            self.entries(&key("value.integer")).ints(),
            self.entries(&key("value.float")).floats(),
        );
        let (vs, vb) = (
            self.entries(&key("value.string")).texts(),
            self.entries(&key("value.boolean")).bools(),
        );
        let at = |(i, name): (usize, Option<String>)| -> Option<Param> {
            let value = vi
                .get(i)
                .copied()
                .flatten()
                .map(PVal::Int)
                .or_else(|| vf.get(i).copied().flatten().map(PVal::Float))
                .or_else(|| vs.get(i).cloned().flatten().map(PVal::Text))
                .or_else(|| vb.get(i).copied().flatten().map(PVal::Bool));
            Some(Param {
                accession: acc.get(i).cloned().flatten(),
                name: name?,
                value,
                unit: unit.get(i).cloned().flatten(),
            })
        };
        name.into_iter().enumerate().map(at).collect()
    }

    /// Every entry of a column inside a list, in the order of `spans`.
    pub fn all_texts(&self, path: &str) -> Vec<Option<String>> {
        self.entries(path).texts()
    }

    pub fn all_ints(&self, path: &str) -> Vec<Option<i64>> {
        self.entries(path).ints()
    }

    /// The byte arrays of each row of the column `path` (a list of bytes inside a list), which leaves the table: it takes several times their size.
    pub fn take_bytes(&mut self, path: &str) -> Vec<Vec<Vec<u8>>> {
        let mut rows: Vec<Vec<Vec<u8>>> = Vec::new();
        let Some(c) = self.cols.remove(path) else {
            return rows;
        };
        let Values::I32(v) = &c.values else {
            return rows;
        };
        let mut v = v.iter();
        for (i, rep) in c.rep.iter().enumerate() {
            match (rep, rows.last_mut()) {
                (1, Some(row)) => row.push(Vec::new()),
                (2.., Some(_)) => {}
                _ => rows.push(vec![Vec::new()]),
            }
            let last = rows.last_mut().and_then(|r| r.last_mut());
            if let Some((x, a)) = v.as_slice().first().filter(|_| c.is_valid(i)).zip(last) {
                a.push(*x as u8);
                v.next();
            }
        }
        rows
    }

    /// A column inside a list (`scan_windows.list.item.scan_window_lower_limit`, a list of doubles): its numbers per row.
    pub fn list_f64(&self, path: &str) -> Vec<Vec<f64>> {
        let spans = self.spans(path);
        let v = self.entries(path).floats();
        spans
            .into_iter()
            .map(|r| r.filter_map(|i| v.get(i).copied().flatten()).collect())
            .collect()
    }
}
