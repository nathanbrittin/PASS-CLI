//! Rows of a table by their number, without the walk of the whole tree, and the first columns of every row without the pages a long value overflows to: a table of spectra
//! is listed once and then read one frame at a time.

use super::*;
use mzlab_core::readers::damages_one;

/// Numbers of the first and of the last row.
pub type Range = (i64, i64);

impl Sqlite {
    /// Gives `f` the number and the first `columns` columns of every row of the tree at `root`, from the part of the record that lies in its page.
    /// A damaged page is left out with what hangs from it: returned are the ranges some of whose rows are not read.
    pub fn heads<F>(&mut self, root: u32, columns: usize, mut f: F) -> Result<Vec<Range>>
    where
        F: FnMut(i64, &[Val]) -> Result<()>,
    {
        let mut gaps = Vec::new();
        let all = (i64::MIN, i64::MAX);
        self.leaves(root, all, Some(&mut gaps), |s, p, at| {
            let (tot, rowid, start) = head(p, at)?;
            let local = p.get(start..start + s.local(tot, false));
            let local = local.ok_or_else(|| broken("cell payload"))?;
            f(rowid, &first(local, columns)?)
        })?;
        Ok(gaps)
    }

    /// Gives `f` the number of every row and the first `n` bytes of its column `column`, from the part of the record that lies in its page; the gaps as in `heads`.
    #[cfg(any(feature = "mzdb", feature = "tutte"))]
    pub fn starts<F>(
        &mut self,
        root: u32,
        (column, n): (usize, usize),
        mut f: F,
    ) -> Result<Vec<Range>>
    where
        F: FnMut(i64, &[u8]) -> Result<()>,
    {
        let mut gaps = Vec::new();
        let all = (i64::MIN, i64::MAX);
        self.leaves(root, all, Some(&mut gaps), |s, p, at| {
            let (tot, rowid, start) = head(p, at)?;
            let local = p.get(start..start + s.local(tot, false));
            let local = local.ok_or_else(|| broken("cell payload"))?;
            let from = body(local, column)?;
            f(rowid, local.get(from..from + n).unwrap_or_default())
        })?;
        Ok(gaps)
    }

    /// Gives `f` the rows of the tree at `root` whose number is in `range`, ends included, in order.
    pub fn rows_in<F>(&mut self, root: u32, range: Range, mut f: F) -> Result<()>
    where
        F: FnMut(i64, &[Val]) -> Result<()>,
    {
        let (mut q, mut row) = (Vec::new(), Vec::new());
        self.leaves(root, range, None, |s, p, at| {
            let (_, rowid, _) = head(p, at)?;
            if (range.0..=range.1).contains(&rowid) {
                s.cell(p, at, false, None, &mut q, &mut row)?;
                f(rowid, &row)?;
            }
            Ok(())
        })
    }

    /// Gives `f` every cell of the leaves that may hold a row of `range`: the page and where the cell starts. With `gaps` a damaged page adds its rows
    /// there, without it is an error.
    fn leaves<F>(
        &mut self,
        root: u32,
        range: Range,
        mut gaps: Option<&mut Vec<Range>>,
        mut f: F,
    ) -> Result<()>
    where
        F: FnMut(&mut Sqlite, &[u8], usize) -> Result<()>,
    {
        let (mut stack, mut seen, mut p) = (
            vec![(root, 0, (i64::MIN, i64::MAX))],
            HashSet::new(),
            Vec::new(),
        );
        while let Some((n, depth, own)) = stack.pop() {
            self.limits.profondita_ok(depth)?;
            let read = match seen.insert(n) {
                true => self.leaf(n, &mut p, own, &mut f),
                false => Err(broken("page cycle")),
            };
            match (read, &mut gaps) {
                (Ok(below), _) => {
                    let of = |r: &Range| r.1 >= range.0 && r.0 <= range.1;
                    let below = below.into_iter().rev().filter(|b| of(&b.1));
                    stack.extend(below.map(|(n, r)| (n, depth + 1, r)));
                }
                (Err(e), Some(g)) if damages_one(&e) => g.push(own),
                (Err(e), _) => return Err(e),
            }
        }
        Ok(())
    }

    /// Page `n`, whose rows are in `own`: a leaf gives its cells to `f`, an interior page returns its children with their rows.
    fn leaf<F>(
        &mut self,
        n: u32,
        p: &mut Vec<u8>,
        own: Range,
        f: &mut F,
    ) -> Result<Vec<(u32, Range)>>
    where
        F: FnMut(&mut Sqlite, &[u8], usize) -> Result<()>,
    {
        self.page_in(n, p)?;
        let (base, kind, cells, cap) = self.page_header(p, n)?;
        let page = self.page;
        let cell = |p: &[u8], i: usize| {
            let at = u16_be(p, cap + 2 * i).filter(|&c| c < page);
            at.ok_or_else(|| broken("cell offset"))
        };
        let mut below = Vec::new();
        match kind {
            LEAF_TAB => {
                for i in 0..cells {
                    let at = cell(p, i)?;
                    f(self, p, at)?;
                }
            }
            INT_TAB => {
                // the rows below a child go up to its key; those after the last key are below the right-most one
                let mut from = own.0;
                for i in 0..cells {
                    let at = cell(p, i)?;
                    let child = u32_be(p, at).ok_or_else(|| broken("cell"))?;
                    let key = p.get(at + 4..).and_then(varint);
                    let key = key.ok_or_else(|| broken("cell"))?.0 as i64;
                    if key < from || key > own.1 {
                        return Err(broken("the rows are not in order"));
                    }
                    below.push((child, (from, key)));
                    from = key.saturating_add(1);
                }
                let right = u32_be(p, base + 8).ok_or_else(|| broken("page"))?;
                below.push((right, (from, own.1)));
            }
            _ => return Err(broken("page type")),
        }
        Ok(below)
    }
}

/// The bytes of the record of a cell, its row and where the record starts.
fn head(p: &[u8], at: usize) -> Result<(u64, i64, usize)> {
    let of = |at: usize| p.get(at..).and_then(varint).ok_or_else(|| broken("cell"));
    let (tot, a) = of(at)?;
    let (rowid, b) = of(at + a)?;
    Ok((tot, rowid as i64, at + a + b))
}

/// Where the value of column `n` starts in the record `b`.
#[cfg(any(feature = "mzdb", feature = "tutte"))]
fn body(b: &[u8], n: usize) -> Result<usize> {
    let short = || broken("record header");
    let (end, mut at) = varint(b).ok_or_else(short)?;
    let mut from = usize::try_from(end).map_err(|_| short())?;
    for _ in 0..n {
        let (serial, k) = b.get(at..).and_then(varint).ok_or_else(short)?;
        at += k;
        let long = match serial {
            0 | 8 | 9 => 0,
            1..=4 => serial,
            5 => 6,
            6 | 7 => 8,
            _ => (serial.saturating_sub(12)) / 2,
        };
        let long = usize::try_from(long).map_err(|_| short())?;
        from = from.checked_add(long).ok_or_else(short)?;
    }
    Ok(from)
}

/// The first `n` values of the record that starts with `b`; a long value cut by the end of the page is an error.
fn first(b: &[u8], n: usize) -> Result<Vec<Val>> {
    let short = || broken("record header");
    let (end, mut at) = varint(b).ok_or_else(short)?;
    let end = usize::try_from(end).ok().filter(|&e| e <= b.len());
    let end = end.ok_or_else(short)?;
    let (mut body, mut out) = (end, Vec::with_capacity(n));
    while at < end && out.len() < n {
        let (serial, k) = varint(&b[at..end]).ok_or_else(|| broken("serial type"))?;
        at += k;
        out.push(value(serial, b, &mut body)?);
    }
    Ok(out)
}
