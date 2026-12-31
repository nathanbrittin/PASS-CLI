//! The matrix of a `.peg`, or of the one a `.smp` of ChromaTOF 4 holds: a row for each integer mass, with one value of 16 bits for each spectrum.

use super::{broken, f64_at, find, text, u16_at, u32_at, About, Sum};
use mzlab_core::error::Result;
use mzlab_core::readers::{Limits, Member, ScanEntry};

/// The starts of a `.peg`: the second is of ChromaTOF 4.60.
pub const MAGIC: [&[u8]; 2] = [b"Hs&S", b"Is&S"];
/// The object of the header with the times, the masses and the rate.
const SEGMENT: &[u8] = b"CItrSegment";
/// What comes some bytes after the delay of the detector: 1.8 and 17, 64 bits each.
const DELAY_MARK: [u8; 16] = [
    0xCD, 0xCC, 0xCC, 0xCC, 0xCC, 0xCC, 0xFC, 0x3F, 0, 0, 0, 0, 0, 0, 0x31, 0x40,
];
/// The bytes of the matrix held at once.
const BLOCK: u64 = 16 << 20;
/// The largest header and the most masses that are believed.
pub(super) const HEADER_MAX: u64 = 64 << 20;
const MASSES_MAX: usize = 1 << 14;

pub struct Peg {
    pub about: About,
    /// Where the matrix starts in the file, and its spectra.
    data: u64,
    spectra: usize,
    /// The first mass, the masses the file declares and those whose rows are whole.
    first: f64,
    pub declared: usize,
    pub masses: usize,
    /// The file ends before the end it declares, or in zeros.
    pub cut: bool,
    block: Option<Block>,
}

/// The values of some spectra, row after row.
struct Block {
    from: usize,
    count: usize,
    values: Vec<u16>,
}

/// 13 bits of value and 3 of scale, in steps of eight times.
fn counts(v: u16) -> f64 {
    f64::from(u32::from(v & 0x1FFF)) * f64::from(1u32 << (3 * (v >> 13)))
}

fn check_tables(limits: &Limits, spectra: usize, masses: usize) -> Result<()> {
    let row = 2 * spectra as u64;
    // The matrix length is a u32. Count the live buffers in u64 even on WASM.
    // The sums outlive the row buffer and stay allocated while the index
    // and its two strings per scan are built. A cached block can exist first.
    let n = spectra as u64;
    let matrix = row * masses as u64;
    let cached = matrix.min(BLOCK);
    let index = n * (size_of::<ScanEntry>() + 48) as u64;
    let sums = n * size_of::<Sum>() as u64;
    let rows = matrix.min(BLOCK.max(row));
    // Loading a replacement block keeps the old block until the read succeeds.
    let load = cached + row.min(BLOCK);
    let peak = cached + (sums + rows.max(index)).max(index + load);
    limits.fits_in(peak, limits.byte.min(isize::MAX as u64))
}

/// Where the zeros before `to` start, not before `from`.
fn last_byte(file: &mut Member, from: u64, mut to: u64) -> Result<u64> {
    let mut b = vec![0u8; 1 << 16];
    while to > from {
        let n = (to - from).min(b.len() as u64);
        let part = &mut b[..n as usize];
        file.data.read_at(to - n, part)?;
        if let Some(i) = part.iter().rposition(|v| *v != 0) {
            return Ok(to - n + i as u64 + 1);
        }
        to -= n;
    }
    Ok(from)
}

impl Peg {
    /// The `.peg` that starts at `base` of the file.
    pub fn read(file: &mut Member, base: u64, limits: &Limits) -> Result<Peg> {
        let held = file.dim.saturating_sub(base);
        let mut start = [0u8; 28];
        if held < start.len() as u64 {
            return Err(broken("the file ends in its header"));
        }
        file.data.read_at(base, &mut start)?;
        let [data, end, _, whole] = [12, 16, 20, 24].map(|at| u64::from(u32_at(&start, at)));
        if !(28..=HEADER_MAX).contains(&data) || end <= data + 4 || whole < end {
            return Err(broken("the places of the parts are not in order"));
        }
        if held <= data + 4 {
            return Err(broken("the file ends in its header"));
        }
        limits.fits(data)?;
        let mut head = vec![0u8; data as usize];
        file.data.read_at(base, &mut head)?;
        let at = find(&head, SEGMENT).ok_or_else(|| broken("no acquisition segment"))?;
        let segments = u16_at(&head, at.saturating_sub(8));
        if segments != 1 {
            return Err(broken(format!("{segments} acquisition segments")));
        }
        let body = at + SEGMENT.len() + 2;
        let declared = usize::from(u16_at(&head, body + 18));
        let first = f64::from(u16_at(&head, body + 16));
        let rate = f64_at(&head, body + 20);
        let seconds = f64_at(&head, body + 8) - f64_at(&head, body);
        if !(1..=MASSES_MAX).contains(&declared) || !(rate > 0.0 && rate < 1e5) {
            return Err(broken("masses or rate of the acquisition"));
        }
        let spectra = spectra(end - data - 4, declared, seconds * rate)
            .ok_or_else(|| broken("the matrix does not fit its masses"))?;
        limits.ok_entries(spectra as u64)?;
        let mark = head[..at]
            .windows(DELAY_MARK.len())
            .rposition(|w| w == DELAY_MARK);
        let delay = mark.filter(|&m| m >= 40).map(|m| f64_at(&head, m - 40));
        let start = delay
            .filter(|d| (0.0..1e6).contains(d))
            .ok_or_else(|| broken("no delay of the detector"))?;
        let data = base + data + 4;
        let row = 2 * spectra as u64;
        let mut cut = held < whole;
        let mut date = [0u8; 8];
        let mut written = file.dim;
        if !cut && whole >= end + 8 {
            file.data.read_at(base + whole - 8, &mut date)?;
            // a whole run ends with its date: zeros there are the end of a copy that did not arrive
            if date == [0; 8] {
                cut = true;
                written = last_byte(file, data, base + whole)?;
            }
        }
        let masses = (written.saturating_sub(data) / row).min(declared as u64) as usize;
        if masses == 0 {
            return Err(broken("no mass is whole"));
        }
        check_tables(limits, spectra, masses)?;
        Ok(Peg {
            about: About {
                interval: 1.0 / rate,
                start,
                masses: (first, first + (masses - 1) as f64),
                declared: spectra,
                acquired: text::days(f64::from_le_bytes(date)),
                version: text::version(&head),
                pegasus: find(&head, b"Pegasus").is_some(),
                modulation: text::modulation(&head[..at]),
                detector_volts: Some(f64_at(&head, body + 28)).filter(|v| v.is_finite()),
            },
            data,
            spectra,
            first,
            declared,
            masses,
            cut,
            block: None,
        })
    }

    pub fn spectra(&self) -> usize {
        self.spectra
    }

    /// The total and the highest value of every spectrum, from one pass over the matrix.
    pub fn sums(&mut self, file: &mut Member) -> Result<Vec<Sum>> {
        let mut out = vec![(0.0, 0.0); self.spectra];
        let row = 2 * self.spectra;
        let rows = (BLOCK as usize / row).max(1);
        let mut buf = vec![0u8; row * rows.min(self.masses)];
        for m in (0..self.masses).step_by(rows) {
            let n = rows.min(self.masses - m);
            let part = &mut buf[..n * row];
            file.data.read_at(self.data + (m * row) as u64, part)?;
            for one in part.chunks_exact(row) {
                for (o, v) in out.iter_mut().zip(one.chunks_exact(2)) {
                    let y = counts(u16::from_le_bytes([v[0], v[1]]));
                    o.0 += y;
                    o.1 = f64::max(o.1, y);
                }
            }
        }
        Ok(out)
    }

    /// The masses of spectrum `k` with something, and their counts.
    pub fn peaks(&mut self, file: &mut Member, k: usize) -> Result<(Vec<f64>, Vec<f32>)> {
        let held = |b: &Block| (b.from..b.from + b.count).contains(&k);
        if !self.block.as_ref().is_some_and(held) {
            self.block = Some(self.load(file, k)?);
        }
        let (mut mz, mut y) = (Vec::new(), Vec::new());
        let Some(b) = &self.block else {
            return Ok((mz, y));
        };
        for (m, row) in b.values.chunks_exact(b.count).enumerate() {
            let v = row[k - b.from];
            if v & 0x1FFF != 0 {
                mz.push(self.first + m as f64);
                y.push(counts(v) as f32);
            }
        }
        Ok((mz, y))
    }

    /// The block of spectra that holds `k`.
    fn load(&mut self, file: &mut Member, k: usize) -> Result<Block> {
        let each = (BLOCK as usize / (2 * self.masses)).max(1);
        let from = k / each * each;
        let count = each.min(self.spectra - from);
        let mut values = Vec::with_capacity(count * self.masses);
        let mut buf = vec![0u8; 2 * count];
        for m in 0..self.masses {
            let at = self.data + 2 * (m * self.spectra + from) as u64;
            file.data.read_at(at, &mut buf)?;
            values.extend(
                buf.chunks_exact(2)
                    .map(|v| u16::from_le_bytes([v[0], v[1]])),
            );
        }
        Ok(Block {
            from,
            count,
            values,
        })
    }
}

/// The spectra of a matrix of `bytes`: after the rows each spectrum has 4 more bytes, or 2 in the older files, or some more when the instrument also kept its
/// own readings (14 in one file); the count nearest to the expected one.
fn spectra(bytes: u64, masses: usize, expected: f64) -> Option<usize> {
    let count = |more: u64| {
        let each = 2 * masses as u64 + more;
        (bytes.is_multiple_of(each) && bytes > 0).then_some((bytes / each) as usize)
    };
    let far = |n: &usize| (*n as f64 - expected).abs();
    // The common widths win only when two counts are equally close.
    [4, 2]
        .into_iter()
        .chain((6..=32).step_by(2))
        .filter_map(count)
        .min_by(|a, b| far(a).total_cmp(&far(b)))
}
