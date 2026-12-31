//! One column chunk: the pages (dictionary page first, if any), their levels and their values.
use crate::meta::{ColumnChunk, Leaf, Phys};
use crate::thrift;
use crate::values::{Bytes, Values};
use crate::{codec, delta, rle, Error, Limits, Result, Source};

/// A decoded column chunk. `def` and `rep` have one level per entry (empty when the column has none, then every entry is present and a row);
/// `values` holds the values of the entries whose definition level is the maximum.
#[derive(Debug, Clone)]
pub struct Column {
    pub max_def: u16,
    /// The definition level from which an element of the innermost list exists (a null element included); 0 for a column that is in no list.
    pub elem_def: u16,
    pub def: Vec<u16>,
    pub rep: Vec<u16>,
    pub values: Values,
    /// Entries, i.e. levels (or values if the column has no levels).
    pub entries: usize,
}

impl Column {
    /// True if entry `i` has a value.
    pub fn is_valid(&self, i: usize) -> bool {
        self.def.is_empty() || self.def.get(i) == Some(&self.max_def)
    }
    /// The columns of several row groups of one leaf, one after the other.
    pub fn concat(parts: Vec<Column>) -> Column {
        let mut it = parts.into_iter();
        let Some(mut all) = it.next() else {
            return Column {
                max_def: 0,
                elem_def: 0,
                def: Vec::new(),
                rep: Vec::new(),
                values: Values::Bool(Vec::new()),
                entries: 0,
            };
        };
        for c in it {
            all.def.extend(c.def);
            all.rep.extend(c.rep);
            all.entries += c.entries;
            all.values.append(c.values);
        }
        all
    }
    /// The entries of each row, in order: a new row starts where the repetition level is 0 (or at every entry when the column has no levels).
    /// A row whose list is null or empty has an empty range.
    pub fn row_spans(&self) -> Vec<std::ops::Range<usize>> {
        let mut out: Vec<std::ops::Range<usize>> = Vec::new();
        for i in 0..self.entries {
            if self.rep.is_empty() || self.rep[i] == 0 {
                out.push(i..i);
            }
            if let Some(r) = out.last_mut().filter(|_| self.has_element(i)) {
                if r.start == r.end {
                    r.start = i;
                }
                r.end = i + 1;
            }
        }
        out
    }
    /// True if entry `i` is an element of its list (null or not), false for the marker of a null or empty list.
    pub fn has_element(&self, i: usize) -> bool {
        self.def.is_empty() || self.def.get(i).is_some_and(|d| *d >= self.elem_def)
    }
    /// One `Option` per entry (`None` for a null, an empty list or a null ancestor).
    pub fn spread<T: Clone>(&self, v: &[T]) -> Vec<Option<T>> {
        let mut it = v.iter();
        (0..self.entries)
            .map(|i| {
                if self.is_valid(i) {
                    it.next().cloned()
                } else {
                    None
                }
            })
            .collect()
    }
    /// The entries as doubles, `NaN` for the null ones (the data arrays of mzPeak: a null is a marker, never a number).
    pub fn dense_f64(&self) -> Result<Vec<f64>> {
        let v: Vec<f64> = match &self.values {
            Values::F64(v) => v.clone(),
            Values::F32(v) => v.iter().map(|x| f64::from(*x)).collect(),
            Values::I32(v) => v.iter().map(|x| f64::from(*x)).collect(),
            Values::I64(v) => v.iter().map(|x| *x as f64).collect(),
            _ => return Err(Error::damaged("a column that is not numeric")),
        };
        if self.def.is_empty() {
            return Ok(v);
        }
        let mut it = v.into_iter();
        Ok((0..self.entries)
            .map(|i| {
                if self.is_valid(i) {
                    it.next().unwrap_or(f64::NAN)
                } else {
                    f64::NAN
                }
            })
            .collect())
    }
    /// The entries as integers (`None` for a null one).
    pub fn ints(&self) -> Result<Vec<Option<i64>>> {
        let v: Vec<i64> = match &self.values {
            Values::I32(v) => v.iter().map(|x| i64::from(*x)).collect(),
            Values::I64(v) => v.clone(),
            Values::Bool(v) => v.iter().map(|x| i64::from(*x)).collect(),
            _ => return Err(Error::damaged("a column that is not an integer")),
        };
        Ok(self.spread(&v))
    }
}

struct Page {
    kind: i64,
    packed: usize,
    size: usize,
    head: thrift::Value,
}

fn page_header(b: &[u8], limits: &Limits) -> Result<(Page, usize)> {
    let (h, used) = thrift::read_struct(b)?;
    let (size, packed) = (h.int(2), h.int(3));
    let (Some(size), Some(packed), Some(kind)) = (size, packed, h.int(1)) else {
        return Err(Error::damaged("page header without sizes"));
    };
    let (size, packed) = (
        usize::try_from(size).map_err(|_| Error::damaged("page size"))?,
        usize::try_from(packed).map_err(|_| Error::damaged("page size"))?,
    );
    if size > limits.page {
        return Err(Error::Memory(format!("a page of {size} bytes")));
    }
    Ok((
        Page {
            kind,
            packed,
            size,
            head: h,
        },
        used,
    ))
}

fn plain(b: &[u8], p: Phys, n: usize) -> Result<Values> {
    fn le<const N: usize, T>(b: &[u8], n: usize, f: fn([u8; N]) -> T) -> Result<Vec<T>> {
        if n.checked_mul(N).is_none_or(|t| t > b.len()) {
            return Err(Error::damaged("plain values cut"));
        }
        Ok(b.chunks_exact(N)
            .take(n)
            .map(|c| f(c.try_into().unwrap_or([0; N])))
            .collect())
    }
    Ok(match p {
        Phys::Bool => {
            if n.div_ceil(8) > b.len() {
                return Err(Error::damaged("plain booleans cut"));
            }
            Values::Bool((0..n).map(|i| b[i / 8] >> (i % 8) & 1 == 1).collect())
        }
        Phys::Int32 => Values::I32(le(b, n, i32::from_le_bytes)?),
        Phys::Int64 => Values::I64(le(b, n, i64::from_le_bytes)?),
        Phys::Float => Values::F32(le(b, n, f32::from_le_bytes)?),
        Phys::Double => Values::F64(le(b, n, f64::from_le_bytes)?),
        Phys::Int96 | Phys::Fixed(_) => {
            let w = if let Phys::Fixed(w) = p { w } else { 12 };
            if w == 0 || n.checked_mul(w).is_none_or(|t| t > b.len()) {
                return Err(Error::damaged("fixed-length values cut"));
            }
            let mut o = Bytes::default();
            b.chunks_exact(w).take(n).for_each(|c| o.push(c));
            Values::Bytes(o)
        }
        Phys::ByteArray => {
            let (mut o, mut at) = (Bytes::default(), 0usize);
            for _ in 0..n {
                let l = b
                    .get(at..at + 4)
                    .ok_or_else(|| Error::damaged("byte array cut"))?;
                let l = u32::from_le_bytes([l[0], l[1], l[2], l[3]]) as usize;
                at += 4;
                o.push(
                    b.get(at..at.saturating_add(l))
                        .ok_or_else(|| Error::damaged("byte array cut"))?,
                );
                at += l;
            }
            Values::Bytes(o)
        }
    })
}

/// `n` values in `encoding` from `b`; `dict` is the dictionary of the chunk, if it has one.
fn decode_values(
    b: &[u8],
    enc: i64,
    leaf: &Leaf,
    n: usize,
    dict: Option<&Values>,
    limits: &Limits,
) -> Result<Values> {
    match enc {
        0 => plain(b, leaf.phys, n),
        2 | 8 => {
            let d =
                dict.ok_or_else(|| Error::damaged("dictionary-encoded page without a dictionary"))?;
            let width = u32::from(
                *b.first()
                    .ok_or_else(|| Error::damaged("dictionary page cut"))?,
            );
            d.gather(&rle::hybrid(&b[1..], width, n)?)
        }
        3 if leaf.phys == Phys::Bool => {
            let body = b
                .get(4..)
                .ok_or_else(|| Error::damaged("RLE booleans cut"))?;
            Ok(Values::Bool(
                rle::hybrid(body, 1, n)?
                    .into_iter()
                    .map(|v| v == 1)
                    .collect(),
            ))
        }
        5 => {
            let (v, _) = delta::binary_packed(b, limits.values)?;
            match leaf.phys {
                Phys::Int32 => Ok(Values::I32(v.into_iter().map(|x| x as i32).collect())),
                Phys::Int64 => Ok(Values::I64(v)),
                _ => Err(Error::unsupported(
                    "DELTA_BINARY_PACKED on a type that is not an integer",
                )),
            }
        }
        6 | 7 if leaf.phys == Phys::ByteArray => {
            let (data, ends) = if enc == 6 {
                delta::length_bytes(b, limits.values).map(|(d, e, _)| (d, e))?
            } else {
                delta::byte_array(b, limits.values)?
            };
            Ok(Values::Bytes(Bytes { data, ends }))
        }
        9 => {
            let w = match leaf.phys {
                Phys::Float | Phys::Int32 => 4,
                Phys::Double | Phys::Int64 => 8,
                Phys::Fixed(w) => w,
                _ => return Err(Error::unsupported("BYTE_STREAM_SPLIT on this type")),
            };
            plain(&delta::stream_split(b, n, w)?, leaf.phys, n)
        }
        4 => Err(Error::unsupported("the deprecated BIT_PACKED encoding")),
        e => Err(Error::unsupported(format!("page encoding {e}"))),
    }
}

/// Levels of a v1 page: `[u32 length][hybrid]` each; of a v2 page: given lengths, no prefix.
fn levels(b: &[u8], at: &mut usize, max: u16, n: usize, len: Option<usize>) -> Result<Vec<u16>> {
    if max == 0 {
        return Ok(Vec::new());
    }
    let l = match len {
        Some(l) => l,
        None => {
            let h = b
                .get(*at..*at + 4)
                .ok_or_else(|| Error::damaged("levels cut"))?;
            *at += 4;
            u32::from_le_bytes([h[0], h[1], h[2], h[3]]) as usize
        }
    };
    let body = b
        .get(*at..at.saturating_add(l))
        .ok_or_else(|| Error::damaged("levels cut"))?;
    *at += l;
    Ok(rle::hybrid(body, rle::width_for(max), n)?
        .into_iter()
        .map(|v| v as u16)
        .collect())
}

pub(crate) fn read_chunk(
    src: &mut dyn Source,
    chunk: &ColumnChunk,
    leaf: &Leaf,
    limits: &Limits,
) -> Result<Column> {
    if chunk.encrypted {
        return Err(Error::unsupported("encrypted column"));
    }
    if chunk.bytes > (1 << 31) || chunk.num_values as usize > limits.values {
        return Err(Error::Memory(format!(
            "a column chunk of {} values",
            chunk.num_values
        )));
    }
    let mut raw = vec![0u8; chunk.bytes as usize];
    src.read_at(chunk.start, &mut raw)?;
    let mut col = Column {
        max_def: leaf.max_def,
        elem_def: leaf.repeated_at.last().copied().unwrap_or(0),
        def: Vec::new(),
        rep: Vec::new(),
        values: Values::empty(leaf.phys),
        entries: 0,
    };
    let (mut at, mut dict) = (0usize, None);
    while (col.entries as u64) < chunk.num_values {
        let (p, used) = page_header(raw.get(at..).unwrap_or(&[]), limits)?;
        let body = raw
            .get(at + used..(at + used).saturating_add(p.packed))
            .ok_or_else(|| Error::damaged("page past the end of its chunk"))?;
        at += used + p.packed;
        match p.kind {
            2 => dict = Some(dictionary(body, &p, chunk.codec, leaf, limits)?),
            0 | 3 => data_page(body, &p, chunk.codec, leaf, dict.as_ref(), limits, &mut col)?,
            1 => {}
            k => return Err(Error::unsupported(format!("page type {k}"))),
        }
        if col.entries > limits.values {
            return Err(Error::Memory("too many values".into()));
        }
    }
    Ok(col)
}

fn dictionary(body: &[u8], p: &Page, codec: i32, leaf: &Leaf, limits: &Limits) -> Result<Values> {
    let n = p.head.field(7).and_then(|h| h.int(1)).unwrap_or(0).max(0) as usize;
    if n > limits.values {
        return Err(Error::Memory("dictionary too long".into()));
    }
    plain(&codec::decompress(codec, body, p.size)?, leaf.phys, n)
}

/// The page bytes after the levels, where they end and the sizes of the level runs.
type PageParts<'a> = (
    std::borrow::Cow<'a, [u8]>,
    usize,
    (Option<usize>, Option<usize>),
);

fn data_page(
    body: &[u8],
    p: &Page,
    codec: i32,
    leaf: &Leaf,
    dict: Option<&Values>,
    limits: &Limits,
    col: &mut Column,
) -> Result<()> {
    let v2 = p.kind == 3;
    let h = p
        .head
        .field(if v2 { 8 } else { 5 })
        .ok_or_else(|| Error::damaged("data page without a header"))?;
    let n =
        usize::try_from(h.int(1).unwrap_or(0)).map_err(|_| Error::damaged("page value count"))?;
    if n > limits.values {
        return Err(Error::Memory("page with too many values".into()));
    }
    let enc = h.int(if v2 { 4 } else { 2 }).unwrap_or(0);
    let (page, mut at, lens): PageParts = if v2 {
        let (dl, rl) = (
            h.int(5).unwrap_or(0).max(0) as usize,
            h.int(6).unwrap_or(0).max(0) as usize,
        );
        let head = dl
            .checked_add(rl)
            .filter(|t| *t <= body.len())
            .ok_or_else(|| Error::damaged("v2 levels past the page"))?;
        let values = if h.bool(7).unwrap_or(true) {
            codec::decompress(codec, &body[head..], p.size.saturating_sub(head))?
        } else {
            body[head..].to_vec()
        };
        let mut all = body[..head].to_vec();
        all.extend(values);
        (all.into(), 0, (Some(rl), Some(dl)))
    } else {
        (
            codec::decompress(codec, body, p.size)?.into(),
            0,
            (None, None),
        )
    };
    let rep = levels(&page, &mut at, leaf.max_rep, n, lens.0)?;
    let def = levels(&page, &mut at, leaf.max_def, n, lens.1)?;
    let present = if def.is_empty() {
        n
    } else {
        def.iter().filter(|d| **d == leaf.max_def).count()
    };
    col.values.append(decode_values(
        &page[at..],
        enc,
        leaf,
        present,
        dict,
        limits,
    )?);
    col.def.extend(def);
    col.rep.extend(rep);
    col.entries += n;
    Ok(())
}
