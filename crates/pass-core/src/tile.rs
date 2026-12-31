//! Block scoring and reduction. A run of n spectra is scored block pair by
//! block pair; each pair yields a small [`BlockResult`] merged into an
//! [`Accumulator`]. The n x n matrix is never materialised.

use crate::graph::Edge;
use crate::similarity::{Scorer, Weighted};
use crate::SpectrumSet;
use std::ops::Range;

/// Exact scores, row-major `rows x cols`.
#[derive(Debug, Clone, Default)]
pub struct Tile {
    pub rows: usize,
    pub cols: usize,
    pub values: Vec<f32>,
    /// Matched peak counts (saturating).
    pub matched: Vec<u16>,
}

fn saturate(matched: u32) -> u16 {
    matched.min(u32::from(u16::MAX)) as u16
}

/// Every spectrum of `a` against every spectrum of `b`.
pub fn score_tile(scorer: &Scorer, a: &Weighted, b: &Weighted) -> Tile {
    let (rows, cols) = (a.len(), b.len());
    let mut values = Vec::with_capacity(rows * cols);
    let mut matched = Vec::with_capacity(rows * cols);
    scorer.score_rows(
        a,
        b,
        |_| 0,
        |_, scores| {
            values.extend(scores.iter().map(|score| score.value));
            matched.extend(scores.iter().map(|score| saturate(score.matched)));
        },
    );
    Tile {
        rows,
        cols,
        values,
        matched,
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ReduceOptions {
    /// Spectra in the whole level.
    pub n: usize,
    /// Side of the max-pooled overview image, `<= n`.
    pub overview_px: usize,
    /// Candidate network edges below this score are discarded.
    pub edge_floor: f32,
    /// Best candidate edges retained per spectrum.
    pub edge_top_k: usize,
    /// A second `edge_top_k` candidates are retained per spectrum among the
    /// partners sharing at least this many peaks. With this as `min_matched`,
    /// and `top_k <= edge_top_k`, [`crate::graph::network`] gives the same
    /// edges from the candidates as from all pairs.
    pub edge_min_matched: u32,
    /// Partners scoring at least this count toward a spectrum's degree.
    pub degree_min_score: f32,
    /// Pairs sharing fewer peaks count as 0: they fall in the first histogram
    /// bin, do not show in the overview, and are neither candidates nor
    /// partners.
    pub min_matched: u32,
}

/// Overview pixel that spectrum `index` falls into.
#[inline]
pub fn pixel_of(index: usize, n: usize, px: usize) -> usize {
    (index as u64 * px as u64 / n as u64) as usize
}

/// Contiguous ranges covering `0..set.len()`, each at most `max_spectra` long.
pub fn blocks(set: &SpectrumSet, max_spectra: usize) -> Vec<Range<usize>> {
    let step = max_spectra.max(1);
    (0..set.len())
        .step_by(step)
        .map(|start| start..set.len().min(start.saturating_add(step)))
        .collect()
}

/// All `(i, j)` with `i <= j < n_blocks`.
pub fn block_pairs(n_blocks: usize) -> Vec<(usize, usize)> {
    (0..n_blocks).flat_map(|i| (i..n_blocks).map(move |j| (i, j))).collect()
}

const HISTOGRAM_BINS: usize = 50;

#[derive(Debug, Clone, Copy)]
struct Candidate {
    score: f32,
    partner: u32,
    matched: u16,
}

impl Candidate {
    /// Total order shared with `graph::network`: higher score, then lower partner.
    #[inline]
    fn better_than(&self, other: &Candidate) -> bool {
        self.score > other.score || (self.score == other.score && self.partner < other.partner)
    }
}

/// Keeps `list` sorted best first and at most `k` long.
fn offer(list: &mut Vec<Candidate>, k: usize, candidate: Candidate) {
    if k == 0 || (list.len() >= k && !candidate.better_than(&list[k - 1])) {
        return;
    }
    let at = list.partition_point(|c| c.better_than(&candidate));
    list.truncate(k - 1);
    list.insert(at, candidate);
}

/// Per-spectrum candidate lists. Because every list is a top-k under a total
/// order, the result does not depend on how or when candidates are offered.
///
/// `matched` holds a second top-k restricted to partners that satisfy the
/// matched-peak requirement, so that many high-scoring partners with only a few
/// shared peaks cannot crowd out every usable network edge.
#[derive(Debug, Clone, Default)]
struct TopK {
    k: usize,
    min_matched: u32,
    any: Vec<Vec<Candidate>>,
    matched: Vec<Vec<Candidate>>,
}

impl TopK {
    fn new(spectra: usize, k: usize, min_matched: u32) -> Self {
        Self {
            k,
            min_matched,
            any: vec![Vec::new(); spectra],
            matched: vec![Vec::new(); spectra],
        }
    }

    #[inline]
    fn offer(&mut self, spectrum: usize, candidate: Candidate) {
        offer(&mut self.any[spectrum], self.k, candidate);
        if u32::from(candidate.matched) >= self.min_matched {
            offer(&mut self.matched[spectrum], self.k, candidate);
        }
    }

    /// Union of all lists, sorted by `(a, b)`. `global(i)` is the index of list `i`.
    fn edges(&self, global: impl Fn(usize) -> u32) -> Vec<Edge> {
        let mut edges = Vec::new();
        for lists in [&self.any, &self.matched] {
            for (i, list) in lists.iter().enumerate() {
                let own = global(i);
                edges.extend(list.iter().map(|c| Edge {
                    a: own.min(c.partner),
                    b: own.max(c.partner),
                    score: c.score,
                    matched: c.matched,
                }));
            }
        }
        edges.sort_unstable_by_key(|e| (e.a, e.b));
        edges.dedup_by_key(|e| (e.a, e.b));
        edges
    }
}

/// Reduced scores of one block pair.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct BlockResult {
    a_start: u32,
    b_start: u32,
    /// One count per spectrum of block `a`.
    degree_a: Vec<u32>,
    /// One count per spectrum of block `b`; empty when `b` is block `a`.
    degree_b: Vec<u32>,
    /// Overview rectangle `rows x cols` with its corner at `(row, col)`.
    row: u32,
    col: u32,
    rows: u32,
    cols: u32,
    pixels: Vec<f32>,
    edges: Vec<Edge>,
    histogram: Vec<u64>,
}

const MAGIC: u32 = u32::from_le_bytes(*b"PBR1");
const HEADER_WORDS: usize = 10;
const EDGE_BYTES: usize = 16;

fn read_u32(bytes: &mut &[u8]) -> Option<u32> {
    let (head, tail) = bytes.split_first_chunk::<4>()?;
    *bytes = tail;
    Some(u32::from_le_bytes(*head))
}

/// The next `count` items of `size` bytes, checked against the remaining length.
fn take<'a>(bytes: &mut &'a [u8], count: usize, size: usize) -> Option<std::slice::ChunksExact<'a, u8>> {
    let len = count.checked_mul(size)?;
    let (head, tail) = bytes.split_at_checked(len)?;
    *bytes = tail;
    Some(head.chunks_exact(size))
}

fn le4(bytes: &[u8]) -> [u8; 4] {
    [bytes[0], bytes[1], bytes[2], bytes[3]]
}

impl BlockResult {
    /// Little-endian encoding, used to return results from web workers.
    pub fn to_bytes(&self) -> Vec<u8> {
        let mut out = Vec::with_capacity(
            HEADER_WORDS * 4
                + (self.degree_a.len() + self.degree_b.len() + self.pixels.len()) * 4
                + self.edges.len() * EDGE_BYTES
                + self.histogram.len() * 8,
        );
        for word in [
            MAGIC,
            self.a_start,
            self.b_start,
            self.degree_a.len() as u32,
            self.degree_b.len() as u32,
            self.row,
            self.col,
            self.rows,
            self.cols,
            self.edges.len() as u32,
        ] {
            out.extend_from_slice(&word.to_le_bytes());
        }
        for d in self.degree_a.iter().chain(&self.degree_b) {
            out.extend_from_slice(&d.to_le_bytes());
        }
        for p in &self.pixels {
            out.extend_from_slice(&p.to_le_bytes());
        }
        for e in &self.edges {
            out.extend_from_slice(&e.a.to_le_bytes());
            out.extend_from_slice(&e.b.to_le_bytes());
            out.extend_from_slice(&e.score.to_le_bytes());
            out.extend_from_slice(&u32::from(e.matched).to_le_bytes());
        }
        for h in &self.histogram {
            out.extend_from_slice(&h.to_le_bytes());
        }
        out
    }

    /// Inverse of [`BlockResult::to_bytes`]; `None` if the buffer is malformed.
    pub fn from_bytes(mut bytes: &[u8]) -> Option<Self> {
        let mut header = [0u32; HEADER_WORDS];
        for word in &mut header {
            *word = read_u32(&mut bytes)?;
        }
        let [magic, a_start, b_start, a_len, b_len, row, col, rows, cols, edge_count] = header;
        let a_end = a_start.checked_add(a_len)?;
        let b_end = b_start.checked_add(b_len)?;
        let blocks_ok = if b_len == 0 {
            a_start == b_start
        } else {
            a_end <= b_start
        };
        if magic != MAGIC || !blocks_ok || row.checked_add(rows).is_none() || col.checked_add(cols).is_none() {
            return None;
        }
        let word = |w: &[u8]| u32::from_le_bytes(le4(w));
        let degree_a = take(&mut bytes, a_len as usize, 4)?.map(word).collect();
        let degree_b = take(&mut bytes, b_len as usize, 4)?.map(word).collect();
        let pixel_count = (rows as usize).checked_mul(cols as usize)?;
        let pixels: Vec<f32> = take(&mut bytes, pixel_count, 4)?
            .map(|w| f32::from_le_bytes(le4(w)))
            .collect();
        if pixels.iter().any(|p| !p.is_finite()) {
            return None;
        }
        let in_blocks = |i: u32| (a_start..a_end).contains(&i) || (b_start..b_end).contains(&i);
        let edges = take(&mut bytes, edge_count as usize, EDGE_BYTES)?
            .map(|w| {
                let (a, b) = (word(w), word(&w[4..]));
                let score = f32::from_le_bytes(le4(&w[8..]));
                let matched = u16::try_from(word(&w[12..])).ok()?;
                (a < b && in_blocks(a) && in_blocks(b) && score.is_finite()).then_some(Edge { a, b, score, matched })
            })
            .collect::<Option<Vec<_>>>()?;
        let histogram = take(&mut bytes, HISTOGRAM_BINS, 8)?
            .map(|w| {
                let mut value = [0; 8];
                value.copy_from_slice(w);
                u64::from_le_bytes(value)
            })
            .collect();
        bytes.is_empty().then_some(Self {
            a_start,
            b_start,
            degree_a,
            degree_b,
            row,
            col,
            rows,
            cols,
            pixels,
            edges,
            histogram,
        })
    }
}

/// Overview pixels covered by `len` spectra starting at `start`.
fn pixel_span(start: usize, len: usize, options: &ReduceOptions) -> Range<usize> {
    if len == 0 || options.overview_px == 0 {
        return 0..0;
    }
    pixel_of(start, options.n, options.overview_px)..pixel_of(start + len - 1, options.n, options.overview_px) + 1
}

/// Score block `a` (first spectrum has global index `a_start`) against block
/// `b`. Requires `a_start <= b_start` and blocks that are identical or
/// disjoint; when identical only pairs `i < j` are scored.
pub fn score_block(
    scorer: &Scorer,
    a: &Weighted,
    a_start: usize,
    b: &Weighted,
    b_start: usize,
    options: &ReduceOptions,
) -> BlockResult {
    let same = a_start == b_start;
    let (na, nb) = (a.len(), b.len());
    // Offset of block b within the per-block-pair lists.
    let b_local = if same { 0 } else { na };
    let rows = pixel_span(a_start, na, options);
    let cols = pixel_span(b_start, nb, options);
    let width = cols.len();

    let mut pixels = vec![0.0f32; rows.len() * width];
    let mut degree = vec![0u32; b_local + nb];
    let mut histogram = vec![0u64; HISTOGRAM_BINS];
    let mut top = TopK::new(b_local + nb, options.edge_top_k, options.edge_min_matched);
    // Overview column of each spectrum of `b`; empty without an overview.
    let column: Vec<usize> = (0..if options.overview_px == 0 { 0 } else { nb })
        .map(|j| pixel_of(b_start + j, options.n, options.overview_px) - cols.start)
        .collect();
    let first = |i| if same { i + 1 } else { 0 };

    scorer.score_rows(a, b, first, |i, scores| {
        let global_i = a_start + i;
        let row = if options.overview_px == 0 {
            None
        } else {
            Some((pixel_of(global_i, options.n, options.overview_px) - rows.start) * width)
        };
        for (j, score) in scores.iter().enumerate().skip(first(i)) {
            let global_j = b_start + j;
            let counts = score.matched >= options.min_matched;
            let value = if counts { score.value } else { 0.0 };
            if let Some(row) = row {
                let cell = &mut pixels[row + column[j]];
                *cell = cell.max(value);
            }
            histogram[((value * HISTOGRAM_BINS as f32) as usize).min(HISTOGRAM_BINS - 1)] += 1;
            if !counts {
                continue;
            }
            if value >= options.degree_min_score {
                degree[i] += 1;
                degree[b_local + j] += 1;
            }
            if value >= options.edge_floor {
                let matched = saturate(score.matched);
                top.offer(
                    i,
                    Candidate {
                        score: value,
                        partner: global_j as u32,
                        matched,
                    },
                );
                top.offer(
                    b_local + j,
                    Candidate {
                        score: value,
                        partner: global_i as u32,
                        matched,
                    },
                );
            }
        }
    });

    let edges = top.edges(|local| if local < na { a_start + local } else { b_start + local - na } as u32);
    let degree_b = if same { Vec::new() } else { degree.split_off(na) };
    BlockResult {
        a_start: a_start as u32,
        b_start: b_start as u32,
        degree_a: degree,
        degree_b,
        row: rows.start as u32,
        col: cols.start as u32,
        rows: rows.len() as u32,
        cols: width as u32,
        pixels,
        edges,
        histogram,
    }
}

/// Merged result for a whole level.
#[derive(Debug, Clone, Default)]
pub struct Analysis {
    pub n: usize,
    pub overview_px: usize,
    /// `overview_px^2`, row-major, symmetric, max of the scores in each cell.
    /// The diagonal carries each non-empty spectrum's self-score of 1.
    pub overview: Vec<f32>,
    /// Union of every spectrum's top-k candidates, `a < b`, no duplicates.
    pub candidates: Vec<Edge>,
    pub degree: Vec<u32>,
    /// Off-diagonal unordered pairs in 50 equal score bins over [0, 1].
    pub histogram: Vec<u64>,
}

pub struct Accumulator {
    n: usize,
    px: usize,
    overview: Vec<f32>,
    top: TopK,
    degree: Vec<u32>,
    histogram: Vec<u64>,
}

impl Accumulator {
    /// `non_empty[i]` says whether spectrum `i` has any peaks.
    pub fn new(options: ReduceOptions, non_empty: &[bool]) -> Self {
        let (n, px) = (options.n, options.overview_px);
        let mut overview = vec![0.0; px * px];
        if px > 0 {
            for (i, _) in non_empty.iter().take(n).enumerate().filter(|(_, filled)| **filled) {
                let p = pixel_of(i, n, px);
                overview[p * px + p] = 1.0;
            }
        }
        Self {
            n,
            px,
            overview,
            top: TopK::new(n, options.edge_top_k, options.edge_min_matched),
            degree: vec![0; n],
            histogram: vec![0; HISTOGRAM_BINS],
        }
    }

    /// Order-independent. `result` must come from [`score_block`] with the same
    /// options.
    pub fn add(&mut self, result: &BlockResult) {
        let width = result.cols as usize;
        for (r, line) in result.pixels.chunks_exact(width.max(1)).enumerate() {
            let row = result.row as usize + r;
            for (c, &value) in line.iter().enumerate() {
                let col = result.col as usize + c;
                for index in [row * self.px + col, col * self.px + row] {
                    self.overview[index] = self.overview[index].max(value);
                }
            }
        }
        for (start, counts) in [(result.a_start, &result.degree_a), (result.b_start, &result.degree_b)] {
            let start = start as usize;
            for (total, count) in self.degree[start..start + counts.len()].iter_mut().zip(counts) {
                *total += count;
            }
        }
        for e in &result.edges {
            self.top.offer(
                e.a as usize,
                Candidate {
                    score: e.score,
                    partner: e.b,
                    matched: e.matched,
                },
            );
            self.top.offer(
                e.b as usize,
                Candidate {
                    score: e.score,
                    partner: e.a,
                    matched: e.matched,
                },
            );
        }
        for (total, count) in self.histogram.iter_mut().zip(&result.histogram) {
            *total += count;
        }
    }

    pub fn finish(self) -> Analysis {
        Analysis {
            n: self.n,
            overview_px: self.px,
            overview: self.overview,
            candidates: self.top.edges(|i| i as u32),
            degree: self.degree,
            histogram: self.histogram,
        }
    }
}
