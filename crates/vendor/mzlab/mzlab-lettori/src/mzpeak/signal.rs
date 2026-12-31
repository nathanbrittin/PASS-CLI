//! The signal data files of an archive (`spectra_data`, `spectra_peaks`, `chromatograms_data`): the array index in the Parquet footer says which column is which array,
//! and the point layout (one row per point) or the chunked layout (one row per chunk of the main axis) gives the arrays of one entity.
//! A row group is decoded whole and kept, so reading the spectra in order costs one decode per row group.
use std::ops::Range;

use mzlab_core::error::Result;
use mzlab_core::json::{self, Value};
use mzlab_core::numpress;
use mzlab_parquet::{Column, ParquetFile};

use super::bad;
use super::container::Part;
use super::grid::GridRow;
use super::nulls;

/// The coordinate grid encoding, as a chunk encoding and as a transform.
pub(super) const GRID: &str = "MS:1003826";

/// One entry of the array index.
#[derive(Debug, Clone)]
pub struct ArrayDef {
    pub path: String,
    pub array_type: String,
    pub name: String,
    pub data_type: String,
    pub unit: Option<String>,
    pub transform: Option<String>,
    pub format: String,
}

/// One array of one entity, as numbers (`NaN` never survives: nulls are filled or zero).
#[derive(Debug, Clone)]
pub struct Series {
    pub array_type: String,
    pub data_type: String,
    pub unit: Option<String>,
    pub values: Vec<f64>,
}

enum Cached {
    Point { idx: Vec<i64>, cols: Vec<Vec<f64>> },
    Chunk(Box<ChunkRows>),
}

struct ChunkRows {
    idx: Vec<i64>,
    start: Vec<f64>,
    encoding: Vec<Option<String>>,
    main: Vec<Vec<f64>>,
    numpress: Vec<Vec<u8>>,
    grid: Vec<GridRow>,
    second: Vec<Vec<Vec<f64>>>,
}

pub struct Signal {
    file: ParquetFile<Part>,
    entity: String,
    prefix: String,
    chunked: bool,
    pub defs: Vec<ArrayDef>,
    /// Row groups whose index range holds `k`: `(first, last)` of the index of each, from the statistics or one pass.
    bounds: Vec<(i64, i64)>,
    cache: Option<(usize, Cached)>,
}

fn text(v: &Value, k: &str) -> Option<String> {
    v.get(k).and_then(Value::str).map(String::from)
}

impl Signal {
    pub fn open(file: ParquetFile<Part>, entity: &str) -> Result<Signal> {
        let key = format!("{entity}_array_index");
        let raw = file
            .kv(&key)
            .ok_or_else(|| bad(format!("the Parquet file has no `{key}` in its footer")))?;
        let v = json::parse(raw.as_bytes()).map_err(|_| bad("the array index is not JSON"))?;
        let prefix = text(&v, "prefix").unwrap_or_else(|| "point".into());
        let defs: Vec<ArrayDef> = v
            .get("entries")
            .map_or(&[][..], Value::arr)
            .iter()
            .map(|e| ArrayDef {
                path: text(e, "path").unwrap_or_default(),
                array_type: text(e, "array_type").unwrap_or_default(),
                name: text(e, "array_name").unwrap_or_default(),
                data_type: text(e, "data_type").unwrap_or_default(),
                unit: text(e, "unit"),
                transform: text(e, "transform"),
                format: text(e, "buffer_format").unwrap_or_default(),
            })
            .collect();
        if let Some(d) = defs
            .iter()
            .find(|d| d.transform.as_deref() == Some(GRID) && d.format != "chunk_transform")
        {
            return Err(bad(format!(
                "the array {} has a grid encoding (MS:1003826) outside a chunk",
                d.path
            )));
        }
        let chunked = defs.iter().any(|d| d.format == "chunk_values");
        Ok(Signal {
            file,
            entity: entity.into(),
            prefix,
            chunked,
            defs,
            bounds: Vec::new(),
            cache: None,
        })
    }

    /// The arrays that a reader returns for an entity: the point arrays, or the chunk values and then the other arrays of the chunk.
    pub(super) fn outputs(&self) -> Vec<&ArrayDef> {
        if !self.chunked {
            return self.defs.iter().filter(|d| d.format == "point").collect();
        }
        let main = self.defs.iter().find(|d| d.format == "chunk_values");
        let main_type = main.map(|d| d.array_type.as_str());
        let extra = |d: &&ArrayDef| {
            d.format == "chunk_secondary"
                || (d.format == "chunk_transform"
                    && Some(d.array_type.as_str()) != main_type
                    && !self.has_plain(d))
        };
        main.into_iter()
            .chain(self.defs.iter().filter(extra))
            .collect()
    }

    pub fn kinds(&self) -> Vec<&ArrayDef> {
        self.outputs()
    }

    fn leaf(&self, path: &str) -> Option<usize> {
        let exact = self.file.leaf(path);
        exact.or_else(|| {
            let p = format!("{path}.");
            self.file
                .meta
                .leaves
                .iter()
                .position(|l| l.path.join(".").starts_with(&p))
        })
    }

    pub(super) fn column(&mut self, g: usize, path: &str) -> Result<Option<Column>> {
        let Some(l) = self.leaf(path) else {
            return Ok(None);
        };
        self.file
            .read_chunk(g, l)
            .map(Some)
            .map_err(|e| super::pq_with(e, path))
    }

    fn index_path(&self) -> String {
        format!("{}.{}_index", self.prefix, self.entity)
    }

    /// First and last index of every row group.
    fn load_bounds(&mut self) -> Result<()> {
        if !self.bounds.is_empty() || self.file.meta.row_groups.is_empty() {
            return Ok(());
        }
        let l = self
            .leaf(&self.index_path())
            .ok_or_else(|| bad("the signal file has no index column"))?;
        for g in 0..self.file.meta.row_groups.len() {
            let st = &self.file.meta.row_groups[g].columns[l].stats;
            let from_stats = match (&st.min, &st.max) {
                (Some(a), Some(b)) if a.len() == 8 && b.len() == 8 => Some((le64(a), le64(b))),
                _ => None,
            };
            let b = match from_stats {
                Some(b) => b,
                None => {
                    let c = self.file.read_chunk(g, l).map_err(super::pq)?;
                    let v: Vec<i64> = c.ints().map_err(super::pq)?.into_iter().flatten().collect();
                    (
                        v.first().copied().unwrap_or(0),
                        v.last().copied().unwrap_or(-1),
                    )
                }
            };
            self.bounds.push(b);
        }
        Ok(())
    }

    /// One more than the highest index of the rows, never more than there are rows.
    pub fn entities(&mut self) -> Result<usize> {
        self.load_bounds()?;
        let last = self.bounds.iter().map(|b| b.1).max().unwrap_or(-1);
        let rows = self.file.meta.num_rows.min(usize::MAX as u64) as usize;
        Ok(usize::try_from(last.saturating_add(1))
            .unwrap_or(0)
            .min(rows))
    }

    /// The arrays of entity `k` (empty when it has no rows). `model` is the spacing model of the entity for null marking.
    pub fn read(&mut self, k: u64, model: &[f64]) -> Result<Vec<Series>> {
        self.load_bounds()?;
        let k = k as i64;
        let mut groups: Vec<usize> = (0..self.bounds.len())
            .filter(|g| self.bounds[*g].0 <= k && k <= self.bounds[*g].1)
            .collect();
        groups.dedup();
        let mut parts: Vec<Vec<Vec<f64>>> = Vec::new();
        for g in groups {
            let part = if self.chunked {
                self.chunk_rows(g, k)?
            } else {
                self.point_rows(g, k)?
            };
            if !part.is_empty() {
                parts.push(part);
            }
        }
        self.finish(parts, model)
    }

    fn finish(&self, parts: Vec<Vec<Vec<f64>>>, model: &[f64]) -> Result<Vec<Series>> {
        let outs = self.outputs();
        let mut series: Vec<Series> = outs
            .iter()
            .map(|d| Series {
                array_type: d.array_type.clone(),
                data_type: d.data_type.clone(),
                unit: d.unit.clone(),
                values: Vec::new(),
            })
            .collect();
        for part in parts {
            for (s, v) in series.iter_mut().zip(part) {
                s.values.extend(v);
            }
        }
        // the sorting-rank-1 array is the axis whose nulls are filled; the nulls of the other arrays are zeros (the intensity next to a null coordinate)
        let axis = outs
            .iter()
            .position(|d| d.transform.as_deref() == Some("MS:1003902"));
        if let Some(a) = axis {
            nulls::fill(&mut series[a].values, model)
                .map_err(|e| bad(format!("null marking of {}: {e}", outs[a].path)))?;
        }
        series.iter_mut().for_each(|s| {
            s.values.iter_mut().for_each(|v| {
                if v.is_nan() {
                    *v = 0.0
                }
            })
        });
        Ok(series)
    }

    fn point_rows(&mut self, g: usize, k: i64) -> Result<Vec<Vec<f64>>> {
        if !matches!(&self.cache, Some((cg, Cached::Point { .. })) if *cg == g) {
            let ip = self.index_path();
            let idx: Vec<i64> = self
                .column(g, &ip)?
                .ok_or_else(|| bad("the signal file has no index column"))?
                .ints()
                .map_err(super::pq)?
                .into_iter()
                .map(|v| v.unwrap_or(-1))
                .collect();
            let paths: Vec<String> = self.outputs().iter().map(|d| d.path.clone()).collect();
            let mut cols = Vec::with_capacity(paths.len());
            for p in paths {
                let c = self.column(g, &p)?.ok_or_else(|| {
                    bad(format!(
                        "the column {p} of the array index is not in the file"
                    ))
                })?;
                cols.push(c.dense_f64().map_err(super::pq)?);
            }
            self.cache = Some((g, Cached::Point { idx, cols }));
        }
        let Some((_, Cached::Point { idx, cols })) = &self.cache else {
            return Ok(Vec::new());
        };
        let (a, b) = (
            idx.partition_point(|v| *v < k),
            idx.partition_point(|v| *v <= k),
        );
        Ok(cols
            .iter()
            .map(|c| c.get(a..b).unwrap_or(&[]).to_vec())
            .collect())
    }

    fn chunk_rows(&mut self, g: usize, k: i64) -> Result<Vec<Vec<f64>>> {
        if !matches!(&self.cache, Some((cg, Cached::Chunk(_))) if *cg == g) {
            let rows = self.read_chunks(g)?;
            self.cache = Some((g, Cached::Chunk(Box::new(rows))));
        }
        let Some((_, Cached::Chunk(c))) = &self.cache else {
            return Ok(Vec::new());
        };
        let (a, b) = (
            c.idx.partition_point(|v| *v < k),
            c.idx.partition_point(|v| *v <= k),
        );
        let mut main: Vec<f64> = Vec::new();
        let n_sec = c.second.first().map_or(0, Vec::len);
        let mut sec: Vec<Vec<f64>> = vec![Vec::new(); n_sec];
        for r in a..b {
            let delta = c.encoding[r].as_deref() == Some("MS:1003089");
            let linear = c.encoding[r].as_deref() == Some("MS:1002312");
            if c.encoding[r].as_deref() == Some(GRID) {
                main.extend(c.grid[r].decode(true)?);
            } else if linear && !c.numpress[r].is_empty() {
                main.extend(numpress::decode(numpress::Np::Linear, &c.numpress[r], 0)?);
            } else {
                main.extend(nulls::decode_chunk(&c.main[r], c.start[r], delta));
            }
            for (s, v) in sec.iter_mut().zip(&c.second[r]) {
                s.extend(v);
            }
        }
        let mut out = vec![main];
        out.extend(sec);
        Ok(out)
    }

    /// Every chunk row of a row group.
    fn read_chunks(&mut self, g: usize) -> Result<ChunkRows> {
        let ip = self.index_path();
        let idx: Vec<i64> = self
            .column(g, &ip)?
            .ok_or_else(|| bad("the signal file has no index column"))?
            .ints()
            .map_err(super::pq)?
            .into_iter()
            .map(|v| v.unwrap_or(-1))
            .collect();
        let n_rows = idx.len();
        let (start_p, enc_p, main_p) = (
            self.path_of("chunk_start"),
            self.path_of("chunk_encoding"),
            self.path_of("chunk_values"),
        );
        let (Some(start_p), Some(main_p)) = (start_p, main_p) else {
            return Err(bad(
                "the chunked layout lacks its chunk_start or chunk_values column",
            ));
        };
        let start = self
            .column(g, &start_p)?
            .map(|c| c.dense_f64())
            .transpose()
            .map_err(super::pq)?
            .unwrap_or_default();
        let encoding = match enc_p {
            Some(p) => self
                .column(g, &p)?
                .map_or_else(|| vec![None; idx.len()], |c| texts(&c)),
            None => vec![None; idx.len()],
        };
        let main = self.lists(g, &main_p)?;
        let numpress = self.numpress_rows(g, n_rows)?;
        let grid = match self.axis_transform(GRID) {
            Some(p) => self.grid_rows(g, &p, n_rows)?,
            None => vec![GridRow::default(); n_rows],
        };
        let second = self.secondary_rows(g, n_rows)?;
        // a damaged file may give a column fewer rows than the index: every per-row vector is as long as the index
        let n = idx.len();
        let mut start = start;
        start.resize(n, f64::NAN);
        let (mut encoding, mut main, mut numpress) = (encoding, main, numpress);
        encoding.resize(n, None);
        main.resize(n, Vec::new());
        numpress.resize(n, Vec::new());
        Ok(ChunkRows {
            idx,
            start,
            encoding,
            main,
            numpress,
            grid,
            second,
        })
    }

    fn path_of(&self, format: &str) -> Option<String> {
        self.defs
            .iter()
            .find(|d| d.format == format)
            .map(|d| d.path.clone())
    }

    /// The column that holds the main axis under the transform `accession`.
    fn axis_transform(&self, accession: &str) -> Option<String> {
        let main = self.defs.iter().find(|d| d.format == "chunk_values")?;
        let of_axis = |d: &&ArrayDef| {
            d.format == "chunk_transform"
                && d.array_type == main.array_type
                && d.transform.as_deref() == Some(accession)
        };
        self.defs.iter().find(of_axis).map(|d| d.path.clone())
    }

    /// The numpress bytes of the main axis of each chunk (empty when the axis is not numpress).
    fn numpress_rows(&mut self, g: usize, n: usize) -> Result<Vec<Vec<u8>>> {
        let Some(p) = self.axis_transform("MS:1002312") else {
            return Ok(vec![Vec::new(); n]);
        };
        Ok(self.lists(g, &p)?.into_iter().map(to_bytes).collect())
    }

    /// The list column `path` of a row group: one vector of numbers per row (`NaN` for a null element).
    pub(super) fn lists(&mut self, g: usize, path: &str) -> Result<Vec<Vec<f64>>> {
        let Some(c) = self.column(g, path)? else {
            return Ok(Vec::new());
        };
        let (spans, v): (Vec<Range<usize>>, Vec<f64>) =
            (c.row_spans(), c.dense_f64().map_err(super::pq)?);
        Ok(spans
            .into_iter()
            .map(|r| v.get(r).unwrap_or(&[]).to_vec())
            .collect())
    }
}

pub(super) fn to_bytes(v: Vec<f64>) -> Vec<u8> {
    v.into_iter().map(|x| x as u8).collect()
}

fn le64(b: &[u8]) -> i64 {
    i64::from_le_bytes(b.try_into().unwrap_or([0; 8]))
}

pub(super) fn texts(c: &Column) -> Vec<Option<String>> {
    match &c.values {
        mzlab_parquet::Values::Bytes(b) => {
            let v: Vec<String> = (0..b.len())
                .map(|i| String::from_utf8_lossy(b.get(i)).into_owned())
                .collect();
            c.spread(&v)
        }
        _ => vec![None; c.entries],
    }
}
