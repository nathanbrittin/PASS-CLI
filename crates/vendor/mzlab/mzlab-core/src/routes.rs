//! Answers to the `api/...` routes that only need the `.mzidx` (scan table and per-scan arrays, windows of the peak arrays). The text of
//! every answer is the JSON that `mzlab/api.py` gives for the same query. `Ok(None)` = "this query is not mine, Python answers it"
//! (MRM files, parts of mixed files, unknown parameters): never a wrong answer.

use crate::error::{Error, Result};
use crate::idxcycle::join_points;
use crate::idxread::{Index, ReadAt};
use crate::json::Out;

pub(crate) mod chrom;
mod exact_scan;
mod nearest_scan;
mod scanlist;

/// `a=1&b=x%20y` as a list of pairs.
#[derive(Debug, Default, Clone)]
pub struct Query(pub Vec<(String, String)>);

impl Query {
    pub fn parse(s: &str) -> Query {
        let s = s.strip_prefix('?').unwrap_or(s);
        Query(
            s.split('&')
                .filter(|p| !p.is_empty())
                .map(|p| {
                    let (k, v) = p.split_once('=').unwrap_or((p, ""));
                    (decode(k), decode(v))
                })
                .collect(),
        )
    }
    /// Python's `q.get(k)`: the value, even if empty.
    pub fn get(&self, k: &str) -> Option<&str> {
        self.0.iter().find(|(n, _)| n == k).map(|(_, v)| v.as_str())
    }
    /// A value that counts as present in Python's `if q.get(k)`: not empty.
    pub fn some(&self, k: &str) -> Option<&str> {
        self.get(k).filter(|v| !v.is_empty())
    }
    pub fn num(&self, k: &str) -> Result<Option<f64>> {
        match self.some(k) {
            None => Ok(None),
            Some(v) => v
                .parse()
                .map(Some)
                .map_err(|_| Error::new("err.request.badNumber").with("name", k)),
        }
    }
    pub(crate) fn level(&self) -> u8 {
        self.get("level").and_then(|v| v.parse().ok()).unwrap_or(1)
    }
}

fn decode(s: &str) -> String {
    let b = s.as_bytes();
    let hex = |c: u8| (c as char).to_digit(16);
    let mut out = Vec::with_capacity(b.len());
    let mut i = 0;
    while i < b.len() {
        match b[i] {
            b'+' => out.push(b' '),
            b'%' if i + 2 < b.len() && hex(b[i + 1]).is_some() && hex(b[i + 2]).is_some() => {
                out.push((hex(b[i + 1]).unwrap() * 16 + hex(b[i + 2]).unwrap()) as u8);
                i += 2;
            }
            c => out.push(c),
        }
        i += 1;
    }
    String::from_utf8_lossy(&out).into_owned()
}

/// The index of one whole file (not a part of a mixed file) and the routes it answers.
pub struct Routes<R: ReadAt> {
    pub idx: Index<R>,
    /// The last whole-file maps of the session grid (the grid, the cells), each with the tick of its last use (`next_tick`): a difference asks for the same map up to three times.
    pub(crate) maps: Vec<(String, std::sync::Arc<Vec<f32>>, u64)>,
    /// The sparse cells of the Preview of Flow, for the resolution they were made at (`flowpreview.rs`).
    pub(crate) preview: Option<(bool, std::sync::Arc<crate::flowpreview::Cells>)>,
    /// The spacing of the points of a profile level, worked out once (`Item._step`).
    pub(crate) steps: Vec<(u8, Option<f64>)>,
    /// The pyramid of map tiles of each level (`maptiles`), built on first use; `None` = the level has none.
    pub(crate) tiles: Vec<(u8, Option<std::sync::Arc<crate::maptiles::Pyramid>>, u64)>,
    pub(crate) cells: crate::mapscan::CellStore,
    /// The matrix of the last `xic_sweep`, dropped with the scan cells by `trim_cache`.
    pub(crate) sweep: Option<crate::routes_sweep::Memo>,
    /// The polarity part of a mixed file this item stands for (`Some(1)` / `Some(-1)`); `None` = the whole file. Its routes read the sections of that polarity.
    pub pol: Option<i8>,
    /// The m/z offset of the instrument, Da (`mzcal`): an XIC of m/z M integrates around M + `mz_off`. 0 = none; set for a request by `mzoff=` and by callers that measured it.
    pub mz_off: f64,
    /// The MSn trees already built and the options of the request being answered (`msnroute::Msn`).
    pub(crate) msn: crate::msnroute::Msn,
    /// The scans read from the file for the request being answered (`scan_window`).
    pub(crate) direct: crate::scan_window::Direct,
    /// The full and SIM scans that take turns, by section (`scanturn`).
    pub(crate) turned: crate::scanturn::Memo,
    /// The view of a section with one type of its scans, for each asked so far.
    pub(crate) typed: Vec<(usize, crate::scanturn::Turn, usize)>,
}

impl<R: ReadAt> Routes<R> {
    pub fn new(idx: Index<R>) -> Self {
        Routes {
            idx,
            maps: Vec::new(),
            preview: None,
            steps: Vec::new(),
            tiles: Vec::new(),
            cells: Default::default(),
            sweep: None,
            pol: None,
            mz_off: 0.0,
            msn: Default::default(),
            direct: Default::default(),
            turned: Vec::new(),
            typed: Vec::new(),
        }
    }

    /// True when the file has scans (an MRM file has only chromatograms: its routes are Python's).
    pub fn has_scans(&self) -> bool {
        !self.idx.scans.is_empty()
    }

    /// Answer for a path such as `/api/filters` and its query; `None` = not answered here.
    pub fn handle(&mut self, path: &str, q: &Query) -> Result<Option<String>> {
        if let Some(r) = self.route_channels(path, q) {
            return r;
        }
        // the statistics of the scans, a source of the inspection of the assistant (docs/agenti/llm.md)
        if path == "/api/scan_stats" {
            return Ok(Some(crate::scanstats::scan_stats_json(&self.idx.scans)));
        }
        // A smoothed XIC is still a trace when the sample has no scans. Let the
        // normal route validate the query and smooth the same empty arrays as xic().
        let smooth_xic = path == "/api/xic" && q.some("smooth").is_some();
        if !self.has_scans() && !smooth_xic {
            return Ok(crate::mrmroutes::no_scans(path, q));
        }
        self.with_opts(q, |r| match path {
            "/api/chrom" => r.chrom(q),
            "/api/xic" | "/api/rtref" => r.rtref_route(path, q),
            "/api/mzcal" => r.mzcal_route(q),
            "/api/filters" => r.filters().map(Some),
            "/api/scanlist" => r.scanlist(q),
            "/api/nearest_scan" => r.nearest_scan(q),
            "/api/scan_axis" => r.scan_axis(q),
            "/api/ms2tr" => r
                .ms2_transitions(q.get("level").and_then(|v| v.parse().ok()).unwrap_or(2))
                .map(Some),
            "/api/spectrum" => r.spectrum(q),
            "/api/dda" => r.dda(q),
            "/api/dda_window" => r.dda_window(q),
            "/api/spectra" => r.spectra_profile(q),
            "/api/msn_tree" => r.msn_tree_route(q),
            _ => Ok(None),
        })
    }

    /// Why a request on the scans of `level` has no answer: the file has no scan, or it has and this request cannot be made of them.
    pub fn unanswered(&self, level: u8) -> Error {
        if self.has_scans() {
            Error::new("err.spectrum.unread").with("level", level)
        } else {
            Error::new("err.scan.none")
        }
    }

    /// `/api/scaninfo` for scan `sid`, reading the header of that scan from the mzML.
    pub fn scaninfo<M: ReadAt>(&mut self, sid: usize, mzml: &mut M) -> Result<String> {
        let tic = self.idx.scan_tic(sid)?;
        crate::scaninfo::scaninfo(&self.idx.scans, !self.idx.no_times(), sid, tic, mzml)
    }

    /// The trace of one file: `{"rt":[...],"y":[...]}` (the multi-file wrapper of `api/xic` is the page's job).
    pub fn xic(&mut self, mz: f64, tol: f64, level: u8) -> Result<String> {
        let (rt, y) = self.xic_raw(mz, tol, level)?;
        Ok(trace(&rt, &y))
    }

    /// The XIC of one level as the arrays Python works on (not rounded): the reference difference subtracts these. One type of scan (`scanturn`), one
    /// point for each cycle of FAIMS voltages (`idxcycle`).
    pub fn xic_raw(&mut self, mz: f64, tol: f64, level: u8) -> Result<(Vec<f64>, Vec<f64>)> {
        let (rt, y) = self.xic_own(mz, tol, level)?;
        if let Some(c) = self.idx.trace_joins(level, self.pol) {
            return Ok((join_points(&c, &rt, true), join_points(&c, &y, false)));
        }
        let turns = self.turns(level)?;
        Ok(crate::scanturn::one_type(
            turns.as_deref().map(|t| &t[..]),
            rt,
            y,
        ))
    }

    /// `xic_raw` with a point for every scan of the level.
    pub(crate) fn xic_whole(
        &mut self,
        mz: f64,
        tol: f64,
        level: u8,
    ) -> Result<(Vec<f64>, Vec<f64>)> {
        let si = self.idx.section_of(level, self.pol);
        self.xic_in(si, mz, tol)
    }

    pub fn filters(&mut self) -> Result<String> {
        struct G {
            key: String,
            level: u8,
            n: u64,
            rt0: f64,
            rt1: f64,
            pol: i8,
        }
        let mut g: Vec<G> = Vec::new();
        let mut by: std::collections::HashMap<String, usize> = std::collections::HashMap::new();
        for s in self.idx.scans.iter() {
            if !crate::iteminfo::matches(s, self.idx.part.as_deref()) {
                continue;
            }
            let k = s.key();
            match by.get(&k) {
                Some(&i) => {
                    g[i].n += 1;
                    g[i].rt0 = g[i].rt0.min(s.rt);
                    g[i].rt1 = g[i].rt1.max(s.rt);
                }
                None => {
                    by.insert(k.clone(), g.len());
                    g.push(G {
                        key: k,
                        level: s.level,
                        n: 1,
                        rt0: s.rt,
                        rt1: s.rt,
                        pol: s.polarity,
                    });
                }
            }
        }
        crate::sortc::slice_by(&mut g, |a, b| {
            a.level
                .cmp(&b.level)
                .then(b.n.cmp(&a.n))
                .then_with(|| a.key.cmp(&b.key))
        });
        let mut o = Out::default();
        o.raw("{\"filters\":[");
        for (i, x) in g.iter().enumerate() {
            if i > 0 {
                o.raw(",");
            }
            o.raw("{\"key\":")
                .str(&x.key)
                .raw(",\"level\":")
                .int(x.level as i64)
                .raw(",\"n\":")
                .int(x.n as i64);
            o.raw(",\"rt0\":")
                .num(crate::json::round(self.idx.stated(x.rt0), 4))
                .raw(",\"rt1\":")
                .num(crate::json::round(self.idx.stated(x.rt1), 4));
            o.raw(",\"pol\":").int(x.pol as i64).raw("}");
        }
        o.raw("]}");
        Ok(o.0)
    }
}

pub(crate) fn trace(rt: &[f64], y: &[f64]) -> String {
    let mut o = Out::default();
    o.raw("{\"rt\":")
        .rounded(rt, 4)
        .raw(",\"y\":")
        .levels(y)
        .raw("}");
    o.0
}

pub(crate) fn trace_with_rt(rt_json: &str, y: &[f64]) -> String {
    let mut o = Out(String::with_capacity(rt_json.len() + y.len() * 6 + 16));
    o.raw("{\"rt\":")
        .raw(rt_json)
        .raw(",\"y\":")
        .levels(y)
        .raw("}");
    o.0
}

/// The clock of the use of cached maps, one for the whole engine.
pub(crate) fn next_tick() -> u64 {
    use std::sync::atomic::{AtomicU64, Ordering};
    static TICK: AtomicU64 = AtomicU64::new(0);
    TICK.fetch_add(1, Ordering::Relaxed)
}

/// Total bytes of the cached maps of the files.
pub fn map_cache_bytes<R: ReadAt>(files: &std::collections::HashMap<u32, Routes<R>>) -> usize {
    files
        .values()
        .flat_map(|r| r.maps.iter())
        .map(|m| m.1.len() * 4)
        .sum()
}

/// Bytes of the whole cache of the engine: the maps plus the arrays and blocks of the indexes (one LRU, see `trim_cache`).
pub fn cache_bytes<R: ReadAt>(files: &std::collections::HashMap<u32, Routes<R>>) -> usize {
    map_cache_bytes(files)
        + tiles_cache_bytes(files)
        + crate::mapscan::cells_cache_bytes(files)
        + files
            .values()
            .filter_map(|r| r.sweep.as_ref())
            .map(|m| m.bytes())
            .sum::<usize>()
        + files.values().map(|r| r.idx.cache_bytes()).sum::<usize>()
}

/// Bytes of the pyramids of map tiles (`maptiles`) of all the files; they go in the same LRU as the maps.
pub fn tiles_cache_bytes<R: ReadAt>(files: &std::collections::HashMap<u32, Routes<R>>) -> usize {
    files
        .values()
        .flat_map(|r| r.tiles.iter())
        .filter_map(|t| t.1.as_ref())
        .map(|p| p.bytes())
        .sum()
}

/// Drops maps, oldest use first, until the maps hold at most `cap` bytes. Returns how many were dropped.
pub fn trim_map_cache<R: ReadAt>(
    files: &mut std::collections::HashMap<u32, Routes<R>>,
    cap: usize,
) -> usize {
    let mut dropped = 0;
    while map_cache_bytes(files) > cap {
        let oldest = files
            .iter()
            .flat_map(|(k, r)| r.maps.iter().enumerate().map(move |(i, m)| (m.2, *k, i)))
            .min();
        let Some((_, k, i)) = oldest else { break };
        if let Some(r) = files.get_mut(&k) {
            r.maps.remove(i);
        }
        dropped += 1;
    }
    dropped
}

/// The one LRU of the engine: maps, per-scan arrays and cached blocks of ALL the files go, least recently used first, until the cache holds at most
/// `cap` bytes (every entry is read again from the index when asked: the answers do not change). Returns how many entries were dropped.
pub fn trim_cache<R: ReadAt>(
    files: &mut std::collections::HashMap<u32, Routes<R>>,
    cap: usize,
) -> usize {
    // (clock, order in a tie: map, tile pyramid, scan cells, index block; file; index in its list)
    let mut dropped = 0;
    while cache_bytes(files) > cap {
        let maps = files.iter().flat_map(|(k, r)| {
            r.maps
                .iter()
                .enumerate()
                .map(move |(i, m)| (m.2, 0u8, *k, i))
        });
        let tiles = files.iter().flat_map(|(k, r)| {
            r.tiles
                .iter()
                .enumerate()
                .filter(|(_, t)| t.1.is_some())
                .map(move |(i, t)| (t.2, 1u8, *k, i))
        });
        let cells = files.iter().flat_map(|(k, r)| {
            r.cells
                .tables
                .iter()
                .enumerate()
                .map(move |(i, c)| (c.3, 2u8, *k, i))
        });
        let blocks = files
            .iter()
            .filter_map(|(k, r)| r.idx.oldest_tick().map(|t| (t, 3u8, *k, 0)));
        let zooms = files
            .iter()
            .filter_map(|(k, r)| r.cells.zoom.as_ref().map(|z| (z.tick, 4u8, *k, 0)));
        let sweeps = files
            .iter()
            .filter_map(|(k, r)| r.sweep.as_ref().map(|m| (m.2, 5u8, *k, 0)));
        let Some((_, kind, k, i)) = maps
            .chain(tiles)
            .chain(cells)
            .chain(blocks)
            .chain(zooms)
            .chain(sweeps)
            .min_by_key(|e| (e.0, e.1))
        else {
            break;
        };
        if let Some(r) = files.get_mut(&k) {
            match kind {
                0 => drop(r.maps.remove(i)),
                1 => drop(r.tiles.remove(i)),
                2 => drop(r.cells.tables.remove(i)),
                4 => drop(r.cells.zoom.take()),
                5 => drop(r.sweep.take()),
                _ => drop(r.idx.evict_oldest()),
            }
        }
        dropped += 1;
    }
    dropped
}

/// The values of `v` whose scan is kept.
fn kept(v: &[f64], keep: &[bool]) -> Vec<f64> {
    v.iter()
        .zip(keep)
        .filter(|(_, k)| **k)
        .map(|(x, _)| *x)
        .collect()
}
