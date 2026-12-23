//! Molecular network selection, layout, and clustering order.

use crate::{NetworkParams, SpectrumMeta};
use serde::Serialize;

/// Undirected, `a < b`.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct Edge {
    pub a: u32,
    pub b: u32,
    pub score: f32,
    pub matched: u16,
}

struct UnionFind {
    parent: Vec<u32>,
    size: Vec<u32>,
}

impl UnionFind {
    fn new(n: usize) -> Self {
        Self {
            parent: (0..n as u32).collect(),
            size: vec![1; n],
        }
    }

    fn find(&mut self, mut i: u32) -> u32 {
        while self.parent[i as usize] != i {
            let grandparent = self.parent[self.parent[i as usize] as usize];
            self.parent[i as usize] = grandparent;
            i = grandparent;
        }
        i
    }

    /// Merge the sets of `a` and `b` unless the result would exceed `limit`.
    /// Returns false only when the merge is refused.
    fn union(&mut self, a: u32, b: u32, limit: u32) -> bool {
        let (mut a, mut b) = (self.find(a), self.find(b));
        if a == b {
            return true;
        }
        let merged = self.size[a as usize] + self.size[b as usize];
        if merged > limit {
            return false;
        }
        if self.size[a as usize] < self.size[b as usize] {
            std::mem::swap(&mut a, &mut b);
        }
        self.parent[b as usize] = a;
        self.size[a as usize] = merged;
        true
    }
}

/// `min_score` and `min_matched` filter, mutual top-k, then component size cap.
/// `candidates` must not repeat a pair. The result is sorted by `(a, b)`.
pub fn network(candidates: &[Edge], n: usize, params: &NetworkParams) -> Vec<Edge> {
    let mut edges: Vec<Edge> = candidates
        .iter()
        .filter(|e| {
            e.a < e.b && (e.b as usize) < n && e.score >= params.min_score && u32::from(e.matched) >= params.min_matched
        })
        .copied()
        .collect();
    // Strongest first. Ties by (a, b), which for any one node means by partner index.
    edges.sort_unstable_by(|x, y| y.score.total_cmp(&x.score).then((x.a, x.b).cmp(&(y.a, y.b))));

    let mut rank = vec![0u32; n];
    edges.retain(|e| {
        let (a, b) = (e.a as usize, e.b as usize);
        let mutual = rank[a] < params.top_k && rank[b] < params.top_k;
        rank[a] = rank[a].saturating_add(1);
        rank[b] = rank[b].saturating_add(1);
        mutual
    });

    if params.max_component > 0 {
        let mut sets = UnionFind::new(n);
        edges.retain(|e| sets.union(e.a, e.b, params.max_component));
    }
    edges.sort_unstable_by_key(|e| (e.a, e.b));
    edges
}

/// Which candidate pairs [`top_pairs`] lists.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct PairFilter {
    pub min_score: f32,
    pub min_matched: u32,
    /// Smallest retention time difference, in minutes.
    pub min_rt_delta: f32,
    /// Smallest precursor m/z difference. Above 0, both precursors must be known.
    pub min_mz_delta: f32,
}

/// The `limit` best candidate pairs passing `filter`, highest score first (ties
/// by `(a, b)`). `meta` describes the spectra that the candidates index.
pub fn top_pairs(candidates: &[Edge], meta: &[SpectrumMeta], filter: &PairFilter, limit: usize) -> Vec<Edge> {
    let mut pairs: Vec<Edge> = candidates
        .iter()
        .filter(|e| {
            let (a, b) = (&meta[e.a as usize], &meta[e.b as usize]);
            let apart = filter.min_mz_delta <= 0.0
                || (a.precursor_mz > 0.0
                    && b.precursor_mz > 0.0
                    && (a.precursor_mz - b.precursor_mz).abs() >= filter.min_mz_delta);
            e.score >= filter.min_score
                && u32::from(e.matched) >= filter.min_matched
                && (a.rt_s - b.rt_s).abs() / 60.0 >= filter.min_rt_delta
                && apart
        })
        .copied()
        .collect();
    let best_first = |x: &Edge, y: &Edge| y.score.total_cmp(&x.score).then((x.a, x.b).cmp(&(y.a, y.b)));
    if limit < pairs.len() {
        pairs.select_nth_unstable_by(limit, best_first);
        pairs.truncate(limit);
    }
    pairs.sort_unstable_by(best_first);
    pairs
}

/// Connected components with at least two nodes, largest first.
pub fn components(n: usize, edges: &[Edge]) -> Vec<Vec<u32>> {
    let mut sets = UnionFind::new(n);
    for e in edges {
        sets.union(e.a, e.b, u32::MAX);
    }
    let mut slot = vec![usize::MAX; n];
    let mut out: Vec<Vec<u32>> = Vec::new();
    for node in 0..n as u32 {
        let root = sets.find(node) as usize;
        if sets.size[root] < 2 {
            continue;
        }
        if slot[root] == usize::MAX {
            slot[root] = out.len();
            out.push(Vec::with_capacity(sets.size[root] as usize));
        }
        out[slot[root]].push(node);
    }
    // Stable: equal sizes stay in order of their smallest node.
    out.sort_by_key(|c| std::cmp::Reverse(c.len()));
    out
}

/// Positions in the unit square of every node that has an edge.
#[derive(Debug, Clone, Default)]
pub struct Layout {
    pub nodes: Vec<u32>,
    pub x: Vec<f32>,
    pub y: Vec<f32>,
}

/// Components up to this size use exact all-pairs repulsion.
const EXACT_LIMIT: usize = 64;
const LEAF_POINTS: usize = 8;
const MAX_TREE_DEPTH: u32 = 24;
/// Barnes-Hut accuracy: a cell is summarised when `side < THETA * distance`.
const THETA: f32 = 0.9;
/// Pull toward the centre, so that loosely attached chains do not sprawl.
const GRAVITY: f32 = 0.02;

/// Quadtree cell over `order[start..end]`.
struct Cell {
    cx: f32,
    cy: f32,
    side: f32,
    start: u32,
    end: u32,
    first_child: u32,
    children: u32,
}

/// Move the items satisfying `keep` to the front; returns their count.
fn partition(items: &mut [u32], keep: impl Fn(u32) -> bool) -> usize {
    let mut split = 0;
    for i in 0..items.len() {
        if keep(items[i]) {
            items.swap(split, i);
            split += 1;
        }
    }
    split
}

#[allow(clippy::too_many_arguments)]
fn split_cell(cells: &mut Vec<Cell>, at: usize, order: &mut [u32], pos: &[[f32; 2]], x0: f32, y0: f32, depth: u32) {
    let (start, end, side) = (cells[at].start as usize, cells[at].end as usize, cells[at].side);
    let items = &mut order[start..end];
    let (mut cx, mut cy) = (0.0, 0.0);
    for &i in items.iter() {
        cx += pos[i as usize][0];
        cy += pos[i as usize][1];
    }
    cells[at].cx = cx / items.len() as f32;
    cells[at].cy = cy / items.len() as f32;
    if items.len() <= LEAF_POINTS || depth >= MAX_TREE_DEPTH {
        return;
    }
    let half = side * 0.5;
    let (mx, my) = (x0 + half, y0 + half);
    let low = partition(items, |i| pos[i as usize][1] < my);
    let low_left = partition(&mut items[..low], |i| pos[i as usize][0] < mx);
    let high_left = partition(&mut items[low..], |i| pos[i as usize][0] < mx);
    let bounds = [0, low_left, low, low + high_left, items.len()];
    let origins = [[x0, y0], [mx, y0], [x0, my], [mx, my]];

    let first = cells.len();
    let mut corners = [[0.0; 2]; 4];
    for q in 0..4 {
        if bounds[q] < bounds[q + 1] {
            corners[cells.len() - first] = origins[q];
            cells.push(Cell {
                cx: 0.0,
                cy: 0.0,
                side: half,
                start: (start + bounds[q]) as u32,
                end: (start + bounds[q + 1]) as u32,
                first_child: 0,
                children: 0,
            });
        }
    }
    let children = cells.len() - first;
    cells[at].first_child = first as u32;
    cells[at].children = children as u32;
    for (c, corner) in corners.iter().take(children).enumerate() {
        split_cell(cells, first + c, order, pos, corner[0], corner[1], depth + 1);
    }
}

/// Repulsive displacement of node `i` from node `j` (ideal edge length 1).
#[inline]
fn repel(out: &mut [f32; 2], pos: &[[f32; 2]], i: usize, j: usize) {
    let mut dx = pos[i][0] - pos[j][0];
    let mut dy = pos[i][1] - pos[j][1];
    let mut d2 = dx * dx + dy * dy;
    if d2 < 1e-6 {
        // Coincident nodes: separate them in a direction fixed by their order.
        dx = if i < j { -0.01 } else { 0.01 };
        dy = dx * 0.5;
        d2 = dx * dx + dy * dy;
    }
    let f = 1.0 / d2.max(0.01);
    out[0] += dx * f;
    out[1] += dy * f;
}

fn repulsion_tree(
    pos: &[[f32; 2]],
    force: &mut [[f32; 2]],
    order: &mut [u32],
    cells: &mut Vec<Cell>,
    stack: &mut Vec<u32>,
) {
    let (mut min, mut max) = ([f32::MAX; 2], [f32::MIN; 2]);
    for p in pos {
        for d in 0..2 {
            min[d] = min[d].min(p[d]);
            max[d] = max[d].max(p[d]);
        }
    }
    let side = (max[0] - min[0]).max(max[1] - min[1]).max(1e-3);
    cells.clear();
    cells.push(Cell {
        cx: 0.0,
        cy: 0.0,
        side,
        start: 0,
        end: order.len() as u32,
        first_child: 0,
        children: 0,
    });
    split_cell(cells, 0, order, pos, min[0], min[1], 0);

    for (i, out) in force.iter_mut().enumerate() {
        stack.clear();
        stack.push(0);
        while let Some(at) = stack.pop() {
            let cell = &cells[at as usize];
            let dx = pos[i][0] - cell.cx;
            let dy = pos[i][1] - cell.cy;
            let d2 = dx * dx + dy * dy;
            if cell.side * cell.side < THETA * THETA * d2 {
                let f = (cell.end - cell.start) as f32 / d2.max(0.01);
                out[0] += dx * f;
                out[1] += dy * f;
            } else if cell.children == 0 {
                for &j in &order[cell.start as usize..cell.end as usize] {
                    if j as usize != i {
                        repel(out, pos, i, j as usize);
                    }
                }
            } else {
                stack.extend(cell.first_child..cell.first_child + cell.children);
            }
        }
    }
}

/// Fruchterman-Reingold on one connected component with local node ids.
/// `links` are `(a, b, score)`.
fn force_layout(n: usize, links: &[(u32, u32, f32)]) -> Vec<[f32; 2]> {
    if n == 2 {
        return vec![[0.0, 0.0], [1.0, 0.0]];
    }
    // Start from a spiral filled in breadth-first order, so that neighbours
    // begin close together.
    let mut offsets = vec![0usize; n + 1];
    for &(a, b, _) in links {
        offsets[a as usize + 1] += 1;
        offsets[b as usize + 1] += 1;
    }
    for i in 0..n {
        offsets[i + 1] += offsets[i];
    }
    let mut next = offsets.clone();
    let mut neighbours = vec![0u32; links.len() * 2];
    for &(a, b, _) in links {
        for (from, to) in [(a, b), (b, a)] {
            neighbours[next[from as usize]] = to;
            next[from as usize] += 1;
        }
    }
    let degree = |i: usize| offsets[i + 1] - offsets[i];
    let hub = (0..n).rev().max_by_key(|&i| degree(i)).unwrap_or(0);
    let mut queue = Vec::with_capacity(n);
    let mut seen = vec![false; n];
    queue.push(hub as u32);
    seen[hub] = true;
    let mut head = 0;
    while head < queue.len() {
        let node = queue[head] as usize;
        head += 1;
        for &m in &neighbours[offsets[node]..offsets[node + 1]] {
            if !seen[m as usize] {
                seen[m as usize] = true;
                queue.push(m);
            }
        }
    }
    let golden = std::f32::consts::PI * (3.0 - 5f32.sqrt());
    let mut pos = vec![[0.0f32; 2]; n];
    for (rank, &node) in queue.iter().enumerate() {
        let radius = (rank as f32 + 0.5).sqrt();
        let (sin, cos) = (rank as f32 * golden).sin_cos();
        pos[node as usize] = [radius * cos, radius * sin];
    }

    // Fewer iterations for large components keep the total work bounded.
    let iterations = (3_000_000 / n).clamp(60, 300);
    let mut temperature = (n as f32).sqrt().max(2.0) * 0.3;
    let cooling = (0.02 / temperature).powf(1.0 / iterations as f32);
    let mut force = vec![[0.0f32; 2]; n];
    let mut order: Vec<u32> = (0..n as u32).collect();
    let mut cells = Vec::new();
    let mut stack = Vec::new();
    for _ in 0..iterations {
        force.fill([0.0; 2]);
        if n <= EXACT_LIMIT {
            for (i, out) in force.iter_mut().enumerate() {
                for j in (0..n).filter(|&j| j != i) {
                    repel(out, &pos, i, j);
                }
            }
        } else {
            repulsion_tree(&pos, &mut force, &mut order, &mut cells, &mut stack);
        }
        for &(a, b, score) in links {
            let (a, b) = (a as usize, b as usize);
            let dx = pos[a][0] - pos[b][0];
            let dy = pos[a][1] - pos[b][1];
            let f = (dx * dx + dy * dy).sqrt() * score.max(0.1);
            force[a][0] -= dx * f;
            force[a][1] -= dy * f;
            force[b][0] += dx * f;
            force[b][1] += dy * f;
        }
        let (mut cx, mut cy) = (0.0, 0.0);
        for p in &pos {
            cx += p[0];
            cy += p[1];
        }
        let (cx, cy) = (cx / n as f32, cy / n as f32);
        for (p, f) in pos.iter_mut().zip(&force) {
            let fx = f[0] - (p[0] - cx) * GRAVITY;
            let fy = f[1] - (p[1] - cy) * GRAVITY;
            let length = (fx * fx + fy * fy).sqrt();
            if length > 0.0 {
                let step = length.min(temperature) / length;
                p[0] += fx * step;
                p[1] += fy * step;
            }
        }
        temperature *= cooling;
    }
    pos
}

/// Space around each component, in ideal edge lengths.
const MARGIN: f32 = 0.6;

/// Deterministic force-directed layout, one component at a time, then packed.
pub fn layout(n: usize, edges: &[Edge]) -> Layout {
    let parts = components(n, edges);
    let mut home = vec![(0u32, 0u32); n];
    for (c, nodes) in parts.iter().enumerate() {
        for (local, &node) in nodes.iter().enumerate() {
            home[node as usize] = (c as u32, local as u32);
        }
    }
    let mut links: Vec<Vec<(u32, u32, f32)>> = vec![Vec::new(); parts.len()];
    for e in edges.iter().filter(|e| e.a != e.b) {
        let (c, a) = home[e.a as usize];
        links[c as usize].push((a, home[e.b as usize].1, e.score));
    }

    // Each component with its bounding box moved to the origin, wider than tall.
    let boxes: Vec<(Vec<[f32; 2]>, f32, f32)> = parts
        .iter()
        .zip(&links)
        .map(|(nodes, links)| {
            let mut pos = force_layout(nodes.len(), links);
            let (mut min, mut max) = ([f32::MAX; 2], [f32::MIN; 2]);
            for p in &pos {
                for d in 0..2 {
                    min[d] = min[d].min(p[d]);
                    max[d] = max[d].max(p[d]);
                }
            }
            let (mut width, mut height) = (max[0] - min[0], max[1] - min[1]);
            let turn = height > width;
            for p in &mut pos {
                *p = [p[0] - min[0] + MARGIN, p[1] - min[1] + MARGIN];
                if turn {
                    p.swap(0, 1);
                }
            }
            if turn {
                std::mem::swap(&mut width, &mut height);
            }
            (pos, width + 2.0 * MARGIN, height + 2.0 * MARGIN)
        })
        .collect();

    // Shelf packing, largest component first, into a roughly square area.
    let area: f32 = boxes.iter().map(|b| b.1 * b.2).sum();
    let limit = boxes.iter().map(|b| b.1).fold(area.sqrt() * 1.1, f32::max);
    let (mut x, mut y, mut shelf, mut used) = (0.0f32, 0.0f32, 0.0f32, 0.0f32);
    let mut placed: Vec<(u32, f32, f32)> = Vec::new();
    for (nodes, (pos, width, height)) in parts.iter().zip(&boxes) {
        if x > 0.0 && x + width > limit {
            y += shelf;
            x = 0.0;
            shelf = 0.0;
        }
        placed.extend(nodes.iter().zip(pos).map(|(&node, p)| (node, x + p[0], y + p[1])));
        x += width;
        used = used.max(x);
        shelf = shelf.max(*height);
    }
    let height = y + shelf;
    let side = used.max(height);
    placed.sort_unstable_by_key(|p| p.0);

    let unit = |v: f32, extent: f32| ((v + (side - extent) * 0.5) / side).clamp(0.0, 1.0);
    Layout {
        nodes: placed.iter().map(|p| p.0).collect(),
        x: placed.iter().map(|p| unit(p.1, used)).collect(),
        y: placed.iter().map(|p| unit(p.2, height)).collect(),
    }
}

/// Largest level that can be reordered by clustering.
pub const MAX_CLUSTER_SPECTRA: usize = 4000;

/// Leaf order of average-linkage clustering on `1 - similarity`. `condensed`
/// is the strict upper triangle, row-major, `n * (n - 1) / 2` long.
pub fn cluster_order(n: usize, condensed: &[f32]) -> Vec<u32> {
    assert_eq!(
        condensed.len(),
        n * n.saturating_sub(1) / 2,
        "condensed matrix length does not match n"
    );
    if n < 3 {
        return (0..n as u32).collect();
    }
    // kodama rejects NaN, so an unscored pair counts as entirely dissimilar.
    let mut distance: Vec<f32> = condensed
        .iter()
        .map(|&s| if s.is_nan() { 1.0 } else { (1.0 - s).clamp(0.0, 1.0) })
        .collect();
    let dendrogram = kodama::linkage(&mut distance, n, kodama::Method::Average);
    let steps = dendrogram.steps();
    // Labels below n are leaves; n + k is the cluster formed by step k.
    let mut order = Vec::with_capacity(n);
    let mut stack = vec![n + steps.len() - 1];
    while let Some(label) = stack.pop() {
        if label < n {
            order.push(label as u32);
        } else {
            let step = &steps[label - n];
            stack.push(step.cluster2);
            stack.push(step.cluster1);
        }
    }
    order
}
