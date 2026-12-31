//! The footer: schema (flattened to the leaf columns with their definition and repetition levels), row groups, column chunks, key-value metadata.
use crate::thrift::{self, Value};
use crate::{Error, Limits, Result, Source};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Phys {
    Bool,
    Int32,
    Int64,
    Int96,
    Float,
    Double,
    ByteArray,
    Fixed(usize),
}

#[derive(Debug, Clone)]
pub struct Leaf {
    /// Names below the root, outermost first (`point`, `mz`; `parameters`, `list`, `item`, `accession`).
    pub path: Vec<String>,
    pub phys: Phys,
    pub max_def: u16,
    pub max_rep: u16,
    /// The ConvertedType (0 UTF8, 11 to 14 UINT_8 to UINT_64) when the file names one.
    pub converted: Option<i32>,
    /// For each repeated ancestor, the definition level at which one of its elements exists (`repeated_at[0]` for a list at depth 1).
    pub repeated_at: Vec<u16>,
}

/// Minimum and maximum of a chunk as the file stores them (little-endian bytes of the physical type), when it has them.
#[derive(Debug, Clone, Default)]
pub struct Stats {
    pub min: Option<Vec<u8>>,
    pub max: Option<Vec<u8>>,
    pub nulls: Option<i64>,
}

#[derive(Debug, Clone)]
pub struct ColumnChunk {
    pub codec: i32,
    pub num_values: u64,
    /// Where the first page (the dictionary page when there is one) starts, and the bytes of the chunk.
    pub start: u64,
    pub bytes: u64,
    pub stats: Stats,
    pub encrypted: bool,
}

#[derive(Debug, Clone)]
pub struct RowGroup {
    pub num_rows: u64,
    pub columns: Vec<ColumnChunk>,
}

#[derive(Debug, Clone)]
pub struct FileMeta {
    pub num_rows: u64,
    pub leaves: Vec<Leaf>,
    pub row_groups: Vec<RowGroup>,
    pub kv: Vec<(String, String)>,
    pub created_by: String,
}

pub(crate) fn read_footer(src: &mut dyn Source, limits: &Limits) -> Result<FileMeta> {
    let size = src.len();
    if size < 12 {
        return Err(Error::damaged("too short for a Parquet file"));
    }
    let mut tail = [0u8; 8];
    src.read_at(size - 8, &mut tail)?;
    match &tail[4..] {
        b"PAR1" => {}
        b"PARE" => return Err(Error::unsupported("encrypted footer")),
        _ => return Err(Error::damaged("no PAR1 magic at the end")),
    }
    let n = u64::from(u32::from_le_bytes([tail[0], tail[1], tail[2], tail[3]]));
    if n + 8 > size - 4 || n as usize > limits.footer {
        return Err(Error::damaged("footer length past the file"));
    }
    let mut buf = vec![0u8; n as usize];
    src.read_at(size - 8 - n, &mut buf)?;
    let (root, _) = thrift::read_struct(&buf)?;
    from_thrift(&root, size)
}

fn from_thrift(root: &Value, file_size: u64) -> Result<FileMeta> {
    let leaves = flatten(root.list(2))?;
    let mut row_groups = Vec::new();
    for rg in root.list(4) {
        let mut columns = Vec::new();
        for c in rg.list(1) {
            columns.push(chunk(c, file_size)?);
        }
        if columns.len() != leaves.len() {
            return Err(Error::damaged("a row group has not one chunk per column"));
        }
        row_groups.push(RowGroup {
            num_rows: rg.int(3).unwrap_or(0).max(0) as u64,
            columns,
        });
    }
    let kv = root
        .list(5)
        .iter()
        .filter_map(|k| Some((k.text(1)?, k.text(2).unwrap_or_default())))
        .collect();
    Ok(FileMeta {
        num_rows: root.int(3).unwrap_or(0).max(0) as u64,
        leaves,
        row_groups,
        kv,
        created_by: root.text(6).unwrap_or_default(),
    })
}

fn chunk(c: &Value, file_size: u64) -> Result<ColumnChunk> {
    if c.field(8).is_some() {
        return Ok(ColumnChunk {
            codec: 0,
            num_values: 0,
            start: 0,
            bytes: 0,
            stats: Stats::default(),
            encrypted: true,
        });
    }
    let m = c
        .field(3)
        .ok_or_else(|| Error::damaged("column chunk without metadata"))?;
    let data = m.int(9).unwrap_or(0);
    let start = match m.int(11) {
        Some(d) if d > 0 && d < data => d,
        _ => data,
    };
    let (start, bytes) = (start.max(0) as u64, m.int(7).unwrap_or(0).max(0) as u64);
    if start.checked_add(bytes).is_none_or(|e| e > file_size) {
        return Err(Error::damaged("a column chunk is past the end of the file"));
    }
    let stats = match m.field(12) {
        Some(s) => Stats {
            // `min_value`/`max_value` (6, 5) are the ones with a defined order; 2 and 1 are the deprecated signed ones
            min: s.bin(6).or_else(|| s.bin(2)).map(<[u8]>::to_vec),
            max: s.bin(5).or_else(|| s.bin(1)).map(<[u8]>::to_vec),
            nulls: s.int(3),
        },
        None => Stats::default(),
    };
    Ok(ColumnChunk {
        codec: m.int(4).unwrap_or(0) as i32,
        num_values: m.int(5).unwrap_or(0).max(0) as u64,
        start,
        bytes,
        stats,
        encrypted: false,
    })
}

struct Walk<'a> {
    elems: &'a [Value],
    at: usize,
    leaves: Vec<Leaf>,
}

impl Walk<'_> {
    fn node(
        &mut self,
        path: &mut Vec<String>,
        def: u16,
        rep: u16,
        rep_at: &mut Vec<u16>,
        depth: u32,
    ) -> Result<()> {
        if depth > 32 {
            return Err(Error::damaged("schema nesting too deep"));
        }
        let e = self
            .elems
            .get(self.at)
            .ok_or_else(|| Error::damaged("schema cut"))?;
        self.at += 1;
        let name = e.text(4).unwrap_or_default();
        let (mut d, mut r, mut pushed) = (def, rep, false);
        // a node of the root (depth 0) is required whatever it says
        match (depth > 0).then(|| e.int(3).unwrap_or(0)) {
            Some(1) => d += 1,
            Some(2) => {
                d += 1;
                r += 1;
                rep_at.push(d);
                pushed = true;
            }
            _ => {}
        }
        if depth > 0 {
            path.push(name);
        }
        let children = e.int(5).unwrap_or(0).max(0);
        if children > 0 {
            for _ in 0..children {
                self.node(path, d, r, rep_at, depth + 1)?;
            }
        } else {
            self.leaves.push(Leaf {
                path: path.clone(),
                phys: phys(e)?,
                max_def: d,
                max_rep: r,
                converted: e.int(6).map(|v| v as i32),
                repeated_at: rep_at.clone(),
            });
        }
        if depth > 0 {
            path.pop();
        }
        if pushed {
            rep_at.pop();
        }
        Ok(())
    }
}

fn phys(e: &Value) -> Result<Phys> {
    Ok(match e.int(1) {
        Some(0) => Phys::Bool,
        Some(1) => Phys::Int32,
        Some(2) => Phys::Int64,
        Some(3) => Phys::Int96,
        Some(4) => Phys::Float,
        Some(5) => Phys::Double,
        Some(6) => Phys::ByteArray,
        Some(7) => Phys::Fixed(
            usize::try_from(e.int(2).unwrap_or(0)).map_err(|_| Error::damaged("fixed length"))?,
        ),
        _ => return Err(Error::damaged("a leaf without a type")),
    })
}

fn flatten(elems: &[Value]) -> Result<Vec<Leaf>> {
    if elems.is_empty() {
        return Err(Error::damaged("empty schema"));
    }
    let mut w = Walk {
        elems,
        at: 0,
        leaves: Vec::new(),
    };
    w.node(&mut Vec::new(), 0, 0, &mut Vec::new(), 0)?;
    Ok(w.leaves)
}
