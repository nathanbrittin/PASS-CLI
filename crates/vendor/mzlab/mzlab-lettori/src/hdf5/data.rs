//! A dataset: its type, length and layout, and reading a range of its elements as little-endian bytes.
use super::object::{self, Dtype, Filter, Layout};
use super::tree::ChunkRef;
use super::{bad, File};
use mzlab_core::error::{Error, Result};

/// The most bytes of plain chunks kept for the next rows of a dataset of three dimensions or more.
const KEPT_MAX: u64 = 32 << 20;

pub struct Dataset {
    pub dtype: Dtype,
    /// The datatype message as the file stores it (`File::table` decodes compounds from it).
    pub(crate) type_msg: Vec<u8>,
    /// Number of elements (the product of the dimensions).
    pub len: u64,
    /// Its dimensions; a row runs along the last.
    pub(crate) dims: Vec<u64>,
    layout: Layout,
    filters: Vec<Filter>,
    index: Option<Vec<ChunkRef>>,
    /// The chunks read last: where each starts and its plain bytes (consecutive reads fall in the same ones).
    last: Vec<((u64, u64), Vec<u8>)>,
}

impl File {
    /// The dataset at `path`, or `None` when the file has no such name.
    pub fn dataset(&mut self, path: &str) -> Result<Option<Dataset>> {
        match self.lookup(path)? {
            Some(addr) => self.dataset_at(addr, path).map(Some),
            None => Ok(None),
        }
    }

    /// The dataset whose header is at `addr` (`path` names it in an error).
    pub(crate) fn dataset_at(&mut self, addr: u64, path: &str) -> Result<Dataset> {
        let msgs = self.messages(addr)?;
        let find = |k: u16| msgs.iter().find(|m| m.kind == k).map(|m| m.data.as_slice());
        let (Some(space), Some(ty), Some(lay)) = (
            find(object::DATASPACE),
            find(object::DATATYPE),
            find(object::LAYOUT),
        ) else {
            return Err(bad(format!("{path} is not a dataset")));
        };
        let dims = object::dataspace(space, self.lsz)?;
        let len = dims
            .iter()
            .try_fold(1u64, |a, &d| a.checked_mul(d))
            .ok_or_else(|| bad("dataset size"))?;
        let filters = find(object::PIPELINE)
            .map(object::pipeline)
            .transpose()?
            .unwrap_or_default();
        let layout = object::layout(lay, self.osz, self.lsz)?;
        if matches!(&layout, Layout::Chunked { chunk, .. } if chunk.len() != dims.len()) {
            return Err(bad("chunks of other dimensions than the dataset"));
        }
        Ok(Dataset {
            dtype: object::datatype(ty)?,
            type_msg: ty.to_vec(),
            len,
            dims,
            layout,
            filters,
            index: None,
            last: Vec::new(),
        })
    }

    /// Elements `first..first + count` of `ds` as bytes in the file's own byte order (a range that goes past the end is an error).
    pub fn read_raw(&mut self, ds: &mut Dataset, first: u64, count: u64) -> Result<Vec<u8>> {
        let end = first
            .checked_add(count)
            .filter(|&e| e <= ds.len)
            .ok_or_else(|| bad("range past the end of the dataset"))?;
        let size = ds.dtype.size as u64;
        let bytes = count.checked_mul(size).ok_or_else(|| bad("range size"))?;
        self.limits.fits(bytes)?;
        let (a, b) = (first * size, end * size);
        match &ds.layout {
            Layout::Compact(d) => d
                .get(a as usize..b as usize)
                .map(<[u8]>::to_vec)
                .ok_or_else(|| bad("compact data cut short")),
            Layout::Contiguous { addr, size: total } => {
                if b > *total {
                    return Err(bad("contiguous data shorter than the dataset"));
                }
                if *addr == self.undefined() {
                    return Ok(vec![0; bytes as usize]);
                }
                self.read(addr + a, bytes)
            }
            Layout::Chunked { .. } => self.read_chunked(ds, first, count),
        }
    }

    /// The same range with integers and floats turned to little-endian (what `base64` and the mzML readers expect).
    pub fn read_le(&mut self, ds: &mut Dataset, first: u64, count: u64) -> Result<Vec<u8>> {
        let mut b = self.read_raw(ds, first, count)?;
        if ds.dtype.big_endian && ds.dtype.size > 1 {
            b.chunks_exact_mut(ds.dtype.size).for_each(<[u8]>::reverse);
        }
        Ok(b)
    }

    fn read_chunked(&mut self, ds: &mut Dataset, first: u64, count: u64) -> Result<Vec<u8>> {
        let Layout::Chunked { tree, chunk } = &ds.layout else {
            return Err(bad("not a chunked dataset"));
        };
        let (tree, chunk) = (*tree, chunk.clone());
        if chunk.contains(&0) {
            return Err(bad("chunk of 0 elements"));
        }
        if ds.index.is_none() {
            ds.index = Some(self.chunks(tree, &ds.dims)?);
        }
        let plain = chunk
            .iter()
            .try_fold(1u64, |a, &d| a.checked_mul(d))
            .ok_or_else(|| bad("chunk size"))?;
        match chunk[..] {
            [_] => self.read_column(ds, first, count, plain),
            [high, wide] => self.read_table(ds, first, count, (high, wide), plain),
            _ => self.read_rows(ds, first, count, &chunk, plain),
        }
    }

    /// The range of a dataset of one dimension.
    fn read_column(
        &mut self,
        ds: &mut Dataset,
        first: u64,
        count: u64,
        chunk: u64,
    ) -> Result<Vec<u8>> {
        let size = ds.dtype.size;
        let mut out = vec![0u8; count as usize * size];
        let (mut at, end) = (first, first + count);
        while at < end {
            let start = at / chunk * chunk;
            let upto = (start + chunk).min(end);
            if let Some(p) = self.chunk_bytes(ds, (start, 0), chunk, 1)? {
                let src = p
                    .get((at - start) as usize * size..(upto - start) as usize * size)
                    .ok_or_else(|| bad("chunk shorter than its size"))?;
                out[(at - first) as usize * size..(upto - first) as usize * size]
                    .copy_from_slice(src);
            }
            at = upto;
        }
        Ok(out)
    }

    /// The range of a table of two dimensions, kept in chunks of `high` rows and `wide` columns.
    fn read_table(
        &mut self,
        ds: &mut Dataset,
        first: u64,
        count: u64,
        (high, wide): (u64, u64),
        plain: u64,
    ) -> Result<Vec<u8>> {
        let (size, columns) = (ds.dtype.size, ds.dims[1]);
        let mut out = vec![0u8; count as usize * size];
        if count == 0 {
            return Ok(out);
        }
        let end = first + count;
        let (mut top, bottom) = (first / columns / high * high, (end - 1) / columns);
        while top <= bottom {
            for left in (0..columns).step_by(wide as usize) {
                let Some(p) = self.chunk_bytes(ds, (top, left), plain, 1)? else {
                    continue;
                };
                for row in top..(top + high).min(bottom + 1) {
                    let a = (row * columns + left).max(first);
                    let b = (row * columns + (left + wide).min(columns)).min(end);
                    if a >= b {
                        continue;
                    }
                    let from = ((row - top) * wide + (a - row * columns - left)) as usize * size;
                    let n = (b - a) as usize * size;
                    let to = (a - first) as usize * size;
                    out[to..to + n].copy_from_slice(
                        p.get(from..from + n)
                            .ok_or_else(|| bad("chunk shorter than its size"))?,
                    );
                }
            }
            top += high;
        }
        Ok(out)
    }

    /// The range of a dataset of more dimensions, row by row: the chunks that make a row are kept, the next rows are often in them too.
    fn read_rows(
        &mut self,
        ds: &mut Dataset,
        first: u64,
        count: u64,
        chunk: &[u64],
        plain: u64,
    ) -> Result<Vec<u8>> {
        let size = ds.dtype.size;
        let (columns, wide) = (ds.dims[ds.dims.len() - 1], chunk[chunk.len() - 1]);
        let mut out = vec![0u8; count as usize * size];
        let (mut at, end) = (first, first + count);
        let room = (KEPT_MAX / plain.saturating_mul(size as u64).max(1)).max(1);
        let keep = columns.div_ceil(wide).min(room) as usize;
        while at < end {
            // the place of the row in each dimension gives the chunks that hold it and its row in them
            let (mut rest, mut top, mut inner) = (at / columns, 0, 0);
            let (mut over, mut over_inner) = (1u64, 1u64);
            for (d, c) in ds.dims.iter().zip(chunk).rev().skip(1) {
                let place = rest % d;
                rest /= d;
                top += (place - place % c) * over;
                inner += place % c * over_inner;
                over *= d;
                over_inner *= c;
            }
            let column = at % columns;
            let left = column - column % wide;
            let n = (left + wide).min(columns).min(column + end - at) - column;
            if let Some(p) = self.chunk_bytes(ds, (top, left), plain, keep)? {
                let from = (inner * wide + column - left) as usize * size;
                let to = (at - first) as usize * size;
                let bytes = n as usize * size;
                out[to..to + bytes].copy_from_slice(
                    p.get(from..from + bytes)
                        .ok_or_else(|| bad("chunk shorter than its size"))?,
                );
            }
            at += n;
        }
        Ok(out)
    }

    /// The plain bytes (`len` elements) of the chunk that starts at element `start` (row and column); `None` for a chunk the writer never wrote (reads as zeros). The last `keep` stay.
    fn chunk_bytes<'a>(
        &mut self,
        ds: &'a mut Dataset,
        start: (u64, u64),
        len: u64,
        keep: usize,
    ) -> Result<Option<&'a [u8]>> {
        let held = ds.last.iter().position(|(s, _)| *s == start);
        let k = match held {
            Some(k) => k,
            None => {
                let Some(index) = ds.index.as_ref() else {
                    return Err(bad("chunk index not read"));
                };
                let Ok(k) = index.binary_search_by_key(&start, |c| (c.start, c.column)) else {
                    return Ok(None);
                };
                let (addr, stored, mask) = (index[k].addr, u64::from(index[k].size), index[k].mask);
                let plain = len
                    .checked_mul(ds.dtype.size as u64)
                    .ok_or_else(Error::memory_budget)?;
                self.limits.fits(plain.max(stored))?;
                let raw = self.read(addr, stored)?;
                let bytes = self.unfilter(raw, &ds.filters, mask, plain)?;
                while ds.last.len() >= keep.max(1) {
                    ds.last.remove(0);
                }
                ds.last.push((start, bytes));
                ds.last.len() - 1
            }
        };
        Ok(ds.last.get(k).map(|(_, b)| b.as_slice()))
    }
}
