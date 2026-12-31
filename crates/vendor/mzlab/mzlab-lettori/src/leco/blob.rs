//! The profiles of a `.smp` of ChromaTOF 5: the matrix of the spectra by the bins of the flight time, cut in tiles of 100 spectra by 133 bins. A tile is a sum
//! of products of a vector along the time and one along the bins (`vector`), each with a step.

use super::vector::unpack;
use super::{broken, f64_at, find, text, u32_at, u64_at, About, Sum};
use mzlab_core::error::{Error, Result};
use mzlab_core::idxread::ReadAt;
use mzlab_core::readers::{Limits, Member, ScanEntry};
use mzlab_core::sortc::SortC as _;

/// The name of the part with the spectra, and how far from the start of the file it is looked for.
const NAME: &[u8] = b"SATRFACT";
const LOOK: u64 = 64 << 20;
const CHUNK: usize = 1 << 20;
/// The bytes of its header that are read.
const HEADER: usize = 192;
/// The bytes of a row of the table of the spectra, of the index of the tiles and of the head of a product.
const ROW: usize = 16;
const ENTRY: usize = 12;
const PRODUCT: usize = 12;
/// The most bins that are believed.
const BINS_MAX: usize = 1 << 22;
/// How far the total and the highest point of a spectrum may be from those of the table: a part of them, and some counts for each point summed.
const APART: (f64, f64) = (0.01, 2.0);

pub struct Blob {
    pub about: About,
    /// Where the part starts in the file.
    base: u64,
    pub mz: Vec<f64>,
    /// The total and the highest point of every spectrum, from the table of the file.
    pub sums: Vec<Sum>,
    /// Original scan numbers for the compact public index.
    pub source: Vec<usize>,
    pub damaged: bool,
    /// Along the time and along the bins.
    time: Axis,
    bins: Axis,
    /// Products, place and size of every tile; no size past the end of the file.
    tiles: Vec<Tile>,
    /// Number of usable spectra with all tiles.
    pub whole: usize,
    /// The file ends before the end of the spectra.
    pub cut: bool,
    held: Option<Held>,
}

#[derive(Clone, Copy)]
struct Tile {
    products: usize,
    at: u64,
    size: Option<usize>,
}

/// The spectra of a row of tiles.
struct Held {
    row: usize,
    values: Vec<f64>,
}

/// How an axis is cut: the last tile takes what is left.
#[derive(Clone, Copy)]
struct Axis {
    len: usize,
    step: usize,
    tiles: usize,
}

impl Axis {
    fn new(len: u64, step: u64, most: usize) -> Option<Axis> {
        let (len, step) = (usize::try_from(len).ok()?, usize::try_from(step).ok()?);
        ((1..=most).contains(&len) && (1..=1 << 16).contains(&step)).then(|| Axis {
            len,
            step,
            tiles: (len / step).max(1),
        })
    }

    fn tile_of(&self, i: usize) -> usize {
        (i / self.step).min(self.tiles - 1)
    }

    /// The places of tile `t`.
    fn range(&self, t: usize) -> std::ops::Range<usize> {
        let end = if t + 1 == self.tiles {
            self.len
        } else {
            (t + 1) * self.step
        };
        t * self.step..end
    }
}

/// Where the part starts, and the bytes before it.
fn look(file: &mut Member, limits: &Limits) -> Result<(u64, Vec<u8>)> {
    limits.fits(file.dim.min(LOOK))?;
    let mut head: Vec<u8> = Vec::new();
    while (head.len() as u64) < file.dim.min(LOOK) {
        let from = head.len();
        let n = (file.dim - from as u64).min(CHUNK as u64) as usize;
        head.reserve_exact(n);
        head.resize(from + n, 0);
        file.data.read_at(from as u64, &mut head[from..])?;
        let back = from.saturating_sub(NAME.len());
        if let Some(i) = find(&head[back..], NAME) {
            head.truncate(back + i);
            return Ok((head.len() as u64, head));
        }
    }
    Err(broken("no spectra"))
}

impl Blob {
    pub fn read(file: &mut Member, limits: &Limits) -> Result<Blob> {
        let (base, before) = look(file, limits)?;
        let version = text::wide_version(&before);
        drop(before);
        let mut h = [0u8; HEADER];
        if base + HEADER as u64 > file.dim {
            return Err(broken("the file ends in the header of the spectra"));
        }
        file.data.read_at(base, &mut h)?;
        let time = Axis::new(u64_at(&h, 56), u64_at(&h, 160), limits.entries);
        let bins = Axis::new(u32_at(&h, 80).into(), u64_at(&h, 152), BINS_MAX);
        let (Some(time), Some(bins)) = (time, bins) else {
            return Err(broken("spectra, bins or tiles"));
        };
        let (tiles, sums, live) = tables(file, limits, base, &h, time, bins)?;
        let hertz = f64::from(u32_at(&h, 72));
        let mz = masses(&h, hertz, bins.len).ok_or_else(|| broken("the masses of the bins"))?;
        limits.fits_in(
            live.saturating_add(centroid_workspace(&mz)),
            limits.byte.min(isize::MAX as u64),
        )?;
        let interval = f64::from(u32_at(&h, 84)) * f64::from(u32_at(&h, 88)) / hertz;
        let start = f64_at(&h, 136);
        if !(interval > 0.0 && interval < 1e4 && (0.0..1e6).contains(&start)) {
            return Err(broken("the times of the spectra"));
        }
        let mut blob = Blob {
            about: About {
                interval,
                start,
                masses: (mz[0], mz[mz.len() - 1]),
                declared: time.len,
                acquired: text::filetime(u64_at(&h, 120)),
                version,
                ..About::default()
            },
            base,
            mz,
            sums,
            time,
            bins,
            source: Vec::with_capacity(time.len),
            damaged: false,
            whole: 0,
            cut: false,
            tiles,
            held: None,
        };
        blob.validate(file)?;
        Ok(blob)
    }

    /// Check each row once before advertising spectra. A broken product
    /// affects its entire row, a bad summary only its own spectrum.
    fn validate(&mut self, file: &mut Member) -> Result<()> {
        let width = self.bins.tiles;
        for row in 0..self.time.tiles {
            let covered = self.tiles[row * width..(row + 1) * width]
                .iter()
                .filter(|t| t.size.is_some())
                .count();
            let complete = covered == width;
            self.cut |= !complete;
            if covered == 0 {
                continue;
            }
            let held = match self.load(file, row) {
                Ok(h) => h,
                Err(e) if e.key == "err.file.lecoDamaged" => {
                    self.damaged = true;
                    continue;
                }
                Err(e) => return Err(e),
            };
            for (k, line) in self
                .time
                .range(row)
                .zip(held.values.chunks_exact(self.bins.len))
            {
                let told = self.sums[k];
                if !usable(line, told, complete) {
                    self.damaged = true;
                    continue;
                }
                self.sums[self.source.len()] = told;
                self.source.push(k);
                self.whole += usize::from(complete);
            }
        }
        self.sums.truncate(self.source.len());
        if self.sums.is_empty() {
            return Err(broken("no usable spectrum"));
        }
        Ok(())
    }

    pub fn points(&mut self, file: &mut Member, k: usize) -> Result<Vec<f32>> {
        let k = self.source[k];
        let row = self.time.tile_of(k);
        if self.held.as_ref().is_none_or(|h| h.row != row) {
            self.held = None;
            self.held = Some(self.load(file, row)?);
        }
        let n = self.bins.len;
        let from = (k - self.time.range(row).start) * n;
        let values = self.held.as_ref().map_or(&[][..], |h| &h.values);
        Ok(values[from..from + n]
            .iter()
            .map(|&v| v.max(0.0) as f32)
            .collect())
    }

    /// Row `row` of the tiles, as spectra one after the other.
    fn load(&self, file: &mut Member, row: usize) -> Result<Held> {
        let high = self.time.range(row).len();
        let mut values = vec![0.0; high * self.bins.len];
        let (mut along, mut across) = (vec![0.0; high], Vec::new());
        let mut bytes = Vec::new();
        for column in 0..self.bins.tiles {
            let tile = self.tiles[row * self.bins.tiles + column];
            let Some(size) = tile.size else { continue };
            bytes.clear();
            bytes.reserve_exact(size);
            bytes.resize(size, 0);
            file.data.read_at(self.base + tile.at, &mut bytes)?;
            let range = self.bins.range(column);
            across.clear();
            across.reserve_exact(range.len());
            across.resize(range.len(), 0.0);
            let lost = || broken("a tile is shorter than its products");
            let mut at = tile.products.saturating_mul(PRODUCT);
            for product in bytes.get(..at).ok_or_else(lost)?.chunks_exact(PRODUCT) {
                let mut part = |words: u32| {
                    let from = at;
                    at = at.saturating_add((words as usize).saturating_mul(4));
                    bytes.get(from..at).ok_or_else(lost)
                };
                unpack(part(u32_at(product, 0))?, &mut along)?;
                unpack(part(u32_at(product, 4))?, &mut across)?;
                let step = f64::from(f32::from_le_bytes(super::array(product, 8)));
                if !step.is_finite() {
                    return Err(broken("non-finite tile step"));
                }
                for (line, &a) in values.chunks_exact_mut(self.bins.len).zip(&along) {
                    let a = a * (step * step);
                    for (v, b) in line[range.clone()].iter_mut().zip(&across) {
                        *v += a * b;
                    }
                }
            }
        }
        Ok(Held { row, values })
    }
}

/// Check both phases of allocation before retaining the scan and tile tables.
fn tables(
    file: &mut Member,
    limits: &Limits,
    base: u64,
    h: &[u8],
    time: Axis,
    bins: Axis,
) -> Result<(Vec<Tile>, Vec<Sum>, u64)> {
    let count = time
        .tiles
        .checked_mul(bins.tiles)
        .ok_or_else(Error::memory_budget)?;
    if u64_at(h, 168) != count as u64 {
        return Err(broken("the tiles do not fit the spectra"));
    }
    limits.ok_entries(count as u64)?;
    // While sizing the tiles we hold both file tables, sorted offsets and the decoded index.
    let entries = count.checked_add(1).ok_or_else(Error::memory_budget)?;
    let rows_len = time.len.checked_mul(ROW).ok_or_else(Error::memory_budget)?;
    let index_len = entries
        .checked_mul(ENTRY)
        .ok_or_else(Error::memory_budget)?;
    let tile_bytes = entries as u64 * size_of::<Tile>() as u64;
    let check = |bytes: u64| limits.fits_in(bytes, limits.byte.min(isize::MAX as u64));
    check(rows_len as u64 + index_len as u64 + entries as u64 * 8 + tile_bytes)?;
    let mut table = |at: u64, len: usize| {
        let from = base.saturating_add(at);
        let ends = from.checked_add(len as u64);
        if ends.is_none_or(|e| e > file.dim) {
            return Err(broken("the file ends in the tables of the spectra"));
        }
        let mut b = vec![0u8; len];
        file.data.read_at(from, &mut b)?;
        Ok(b)
    };
    let rows = table(u64_at(h, 28), rows_len)?;
    let index = table(u64_at(h, 36), index_len)?;
    let tiles = sized(&index, file.dim.saturating_sub(base))?;
    drop(index);
    let largest = tiles.iter().filter_map(|t| t.size).max().unwrap_or(0);
    // The last tile absorbs the remainder. Include the scan index and its
    // strings, both axes, cached row, decoder scratch and probe profiles.
    let high = time.range(time.tiles - 1).len() as u64;
    let wide = bins.range(bins.tiles - 1).len() as u64;
    let scans = time.len as u64
        * (size_of::<ScanEntry>() + size_of::<usize>() + size_of::<Sum>() + 48) as u64;
    let profiles = bins.len as u64 * (high + super::reader::PROBES as u64 + 3) * 8;
    let scratch = (largest as u64).saturating_add((high + wide) * 8);
    let live = tile_bytes
        .saturating_add(scans + profiles)
        .saturating_add(scratch);
    check(live)?;
    let sums: Vec<Sum> = rows
        .chunks_exact(ROW)
        .map(|r| (f64_at(r, 0), f64_at(r, 8)))
        .collect();
    drop(rows);
    Ok((tiles, sums, live))
}

/// Text conversion can shift the product headers without touching the index.
/// Check both packed vectors against the next distinct physical offset, as in `sized`.
pub(super) fn products_fit(
    file: &mut dyn ReadAt,
    base: u64,
    size: u64,
    data: u64,
    table: &mut [u8],
) -> bool {
    let (entries, _) = table.as_chunks_mut::<ENTRY>();
    let Some((last, tiles)) = entries.split_last_mut() else {
        return false;
    };
    let end = u64_at(last, 4);
    if end <= data || end > size || tiles.first().is_none_or(|e| u64_at(e, 4) != data) {
        return false;
    }
    // within one offset the order changes nothing: the counts that are not 0 must all agree
    tiles.sortc_by_key(|e| u64_at(e, 4));
    let mut groups = tiles
        .chunk_by(|a, b| u64_at(a, 4) == u64_at(b, 4))
        .peekable();
    while let Some(group) = groups.next() {
        let at = u64_at(&group[0], 4);
        let next = groups.peek().map_or(end, |g| u64_at(&g[0], 4));
        if at < data || at > next || next > end {
            return false;
        }
        // Empty tiles carry no vectors. All other references must agree on where the vectors start.
        let mut counts = group.iter().map(|e| u32_at(e, 0)).filter(|&n| n != 0);
        let Some(count) = counts.next() else {
            continue;
        };
        if counts.any(|n| n != count) {
            return false;
        }
        let headers = u64::from(count) * PRODUCT as u64;
        if headers > next - at {
            return false;
        }
        let mut left = next - at - headers;
        let mut product = [0; PRODUCT];
        for i in 0..count {
            let offset = base + at + u64::from(i) * PRODUCT as u64;
            if file.read_at(offset, &mut product).is_err() {
                return false;
            }
            let words = u64::from(u32_at(&product, 0)) + u64::from(u32_at(&product, 4));
            if words * 4 > left || !f32::from_le_bytes(super::array(&product, 8)).is_finite() {
                return false;
            }
            left -= words * 4;
        }
    }
    true
}

/// The tiles of the index. They are kept one after the other, not in its order: a tile ends where the next one starts.
fn sized(index: &[u8], end: u64) -> Result<Vec<Tile>> {
    let place = |e: &[u8]| u64_at(e, 4);
    let mut places: Vec<u64> = index.chunks_exact(ENTRY).map(place).collect();
    places.sortc();
    places.dedup();
    let mut tiles = Vec::with_capacity(index.len() / ENTRY);
    for e in index.chunks_exact(ENTRY).take(index.len() / ENTRY - 1) {
        let at = place(e);
        let next = places.get(places.partition_point(|&p| p <= at));
        let size = match next {
            Some(&n) if n <= end => {
                Some(usize::try_from(n - at).map_err(|_| Error::memory_budget())?)
            }
            _ => None,
        };
        tiles.push(Tile {
            products: u32_at(e, 0) as usize,
            at,
            size,
        });
    }
    Ok(tiles)
}

fn usable(one: &[f64], (total, highest): Sum, complete: bool) -> bool {
    if !total.is_finite()
        || !highest.is_finite()
        || total < 0.0
        || highest < 0.0
        || one.iter().any(|&v| !v.is_finite() || v > f32::MAX as f64)
    {
        return false;
    }
    // A partial row cannot be compared with the full acquisition.
    let near = |v: f64, told: f64, points: usize| {
        (v - told).abs() <= told * APART.0 + APART.1 * points as f64
    };
    !complete
        || (near(one.iter().sum(), total, one.len())
            && near(one.iter().copied().fold(0.0, f64::max), highest, 8))
}

/// The mass of every bin, a polynomial of the flight time in ns; `None` unless they grow.
fn masses(h: &[u8], hertz: f64, bins: usize) -> Option<Vec<f64>> {
    let c = [96, 104, 112].map(|at| f64_at(h, at));
    let first = f64::from(u32_at(h, 76));
    let ns = 1e9 / hertz;
    let mass = |i: usize| {
        let t = (first + i as f64) * ns;
        c[0] + t * (c[1] + t * c[2])
    };
    let mz: Vec<f64> = (0..bins).map(mass).collect();
    let grow = mz[0] > 0.0 && mz.windows(2).all(|w| w[1] > w[0]);
    (grow && mz[bins - 1].is_finite()).then_some(mz)
}

/// The centroid grid can span more points than the measured axis. The
/// smallest spacing bounds both dense expansion and sparse gap padding.
fn centroid_workspace(mz: &[f64]) -> u64 {
    let gaps = mz.windows(2).map(|w| w[1] - w[0]);
    let step = gaps.clone().fold(f64::INFINITY, f64::min);
    let sparse = mz.len() as u64 + 2 * gaps.filter(|&gap| gap > 1.5 * step).count() as u64;
    let span = (mz[mz.len() - 1] - mz[0]) / step;
    let dense = (span.round() as u64).saturating_add(1).min(1 << 22);
    // Allow 256 bytes per grid point for grid buffers, smoothing windows
    // and sort scratch, plus two width lists per probe (at most every
    // other point is a maximum, with room for doubled vector capacities).
    // This also covers the separate emission pass and spacing samples.
    let per_point = 256 + 32 * super::reader::PROBES as u64;
    dense
        .max(sparse)
        .saturating_mul(per_point)
        .saturating_add(4096)
}
