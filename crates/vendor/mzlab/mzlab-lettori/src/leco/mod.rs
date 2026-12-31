//! `.peg` and `.smp` files (docs/agenti/leco.md): the GC-MS and GCxGC-MS runs of the LECO Pegasus time-of-flight instruments, written by ChromaTOF.
//! `peg`: the matrix of one row for each integer mass; `blob`: the profiles of the newer files, kept as sums of products of two vectors; `vector`: how each
//! vector is packed; `text`: the words of the header; `reader`: the `Reader`. The layout was worked out from public files, two of them with the netCDF export of
//! the maker's program; no code of another reader is used.
mod blob;
mod peg;
pub mod reader;
mod text;
mod vector;

use mzlab_core::error::Error;
use mzlab_core::idxread::ReadAt;

/// A part of the file that is damaged or in a layout this program does not know; `detail` is for the CLI.
fn broken(detail: impl std::fmt::Display) -> Error {
    Error::new("err.file.lecoDamaged").with("detail", detail)
}

fn array<const N: usize>(b: &[u8], at: usize) -> [u8; N] {
    let v = at.checked_add(N).and_then(|end| b.get(at..end));
    v.and_then(|v| v.try_into().ok()).unwrap_or([0; N])
}

fn u16_at(b: &[u8], at: usize) -> u16 {
    u16::from_le_bytes(array(b, at))
}

fn u32_at(b: &[u8], at: usize) -> u32 {
    u32::from_le_bytes(array(b, at))
}

fn u64_at(b: &[u8], at: usize) -> u64 {
    u64::from_le_bytes(array(b, at))
}

fn f64_at(b: &[u8], at: usize) -> f64 {
    f64::from_le_bytes(array(b, at))
}

/// Where `word` starts in `b`.
fn find(b: &[u8], word: &[u8]) -> Option<usize> {
    b.windows(word.len()).position(|w| w == word)
}

/// What a run says of itself, whatever its layout.
#[derive(Default)]
struct About {
    /// Seconds from one spectrum to the next, and the time of the first.
    interval: f64,
    start: f64,
    /// The first and the last mass.
    masses: (f64, f64),
    /// Spectra the file declares.
    declared: usize,
    /// ISO 8601, with `Z` when the file says the time in UTC.
    acquired: Option<String>,
    version: Option<String>,
    pegasus: bool,
    /// Period of the modulator of a GCxGC run, s.
    modulation: Option<f64>,
    detector_volts: Option<f64>,
}

impl About {
    /// The time of spectrum `i`, in minutes.
    fn minutes(&self, i: usize) -> f64 {
        (self.start + i as f64 * self.interval) / 60.0
    }
}

/// The total and the highest value of a spectrum.
type Sum = (f64, f64);

/// A standalone PEG declares its exact length. For an embedded PEG the
/// container can continue, so check the date at the declared end instead.
/// An inconclusive probe must never count as evidence of corruption.
pub(crate) fn intact(file: &mut dyn ReadAt, size: u64, budget: u64) -> Option<bool> {
    let mut head = [0; 28];
    if size < 28 || file.read_at(0, &mut head).is_err() {
        return Some(false);
    }
    let mut base = 0;
    if head.starts_with(&[0xCE, 0xC0, 0xC0, 0x1E]) {
        let inside = u64::from(u32_at(&head, 6));
        if inside == 0 {
            return profiles_intact(file, size, budget);
        }
        base = inside + 4;
        if base + 28 > size || file.read_at(base, &mut head).is_err() {
            return Some(false);
        }
    }
    let [data, end, whole] = [12, 16, 24].map(|i| u64::from(u32_at(&head, i)));
    if !peg::MAGIC.contains(&&head[..4])
        || !(28..=peg::HEADER_MAX).contains(&data)
        || end <= data + 4
        || whole < end
    {
        return Some(false);
    }
    if base == 0 {
        return Some(whole == size);
    }
    let mut date = [0; 8];
    Some(
        whole >= end + 8
            && base + whole <= size
            && file.read_at(base + whole - 8, &mut date).is_ok()
            && text::days(f64::from_le_bytes(date)).is_some(),
    )
}

/// A profile SMP has no PEG. Its index points to the first tile and
/// carries a final entry giving the end of the last tile.
fn profiles_intact(file: &mut dyn ReadAt, size: u64, budget: u64) -> Option<bool> {
    if budget < 8 {
        return None;
    }
    let mut chunk = vec![0; size.min(1 << 16).min(budget) as usize];
    let mut at = 0;
    while at < size.min(peg::HEADER_MAX) {
        let n = (size - at).min(chunk.len() as u64) as usize;
        if n < 8 || file.read_at(at, &mut chunk[..n]).is_err() {
            return Some(false);
        }
        let Some(i) = find(&chunk[..n], b"SATRFACT") else {
            at += (n - 7) as u64;
            continue;
        };
        let base = at + i as u64;
        let mut head = [0; 192];
        if size - base < 192 || file.read_at(base, &mut head).is_err() {
            return Some(false);
        }
        let [index, data, count] = [36, 44, 168].map(|i| u64_at(&head, i));
        let Some(entries) = count.checked_add(1).and_then(|n| n.checked_mul(12)) else {
            return Some(false);
        };
        if data > size - base || count == 0 || index.checked_add(entries) != Some(data) {
            return Some(false);
        }
        // Bound the probe before allocating from an untrusted tile count.
        drop(chunk);
        if entries > peg::HEADER_MAX.min(budget) {
            return None;
        }
        let mut table = vec![0; entries as usize];
        return Some(
            file.read_at(base + index, &mut table).is_ok()
                && blob::products_fit(file, base, size - base, data, &mut table),
        );
    }
    Some(false)
}

#[test]
fn repair_abstains_when_the_index_exceeds_the_budget() {
    let mut file = vec![0u8; 200 + 192 + 129 * 12];
    let size = file.len() as u64;
    file[..4].copy_from_slice(&[0xCE, 0xC0, 0xC0, 0x1E]);
    let header = &mut file[200..];
    header[..8].copy_from_slice(b"SATRFACT");
    for (at, value) in [(36, 192u64), (44, size - 200), (168, 128)] {
        header[at..at + 8].copy_from_slice(&value.to_le_bytes());
    }
    assert_eq!(intact(&mut file, size, 129 * 12 - 1), None);
    assert_eq!(intact(&mut file, size, 129 * 12), Some(false));
}

#[test]
fn shared_tile_offsets_require_matching_nonzero_product_counts() {
    // Two descriptors followed by four packed vectors, one word each.
    let descriptor = [1, 1, 1f32.to_bits()];
    let mut tile = [descriptor; 2]
        .into_iter()
        .flatten()
        .chain([15; 4])
        .flat_map(u32::to_le_bytes)
        .collect::<Vec<_>>();
    let end = tile.len() as u64;
    for (counts, expected) in [
        ([2u32, 2, 2], true),
        ([0, 2, 0], true),
        ([0, 0, 0], true),
        ([1, 0, 2], false),
        ([2, 2, 1], false),
    ] {
        let mut table = [0; 48];
        for (entry, count) in table.chunks_exact_mut(12).zip(counts) {
            entry[..4].copy_from_slice(&count.to_le_bytes());
        }
        table[40..].copy_from_slice(&end.to_le_bytes());
        assert_eq!(
            blob::products_fit(&mut tile, 0, end, 0, &mut table),
            expected,
            "{counts:?}"
        );
    }
}
