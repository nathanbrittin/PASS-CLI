//! A `.wiff` that holds its own spectra (Analyst QS up to its 1.x files): each sample has a stream `Scan` with the blocks a later file keeps in its section of the
//! `.wiff.scan`, and there is no `SampleIdxTable`. The streams are laid one after the other as the `.wiff.scan` such a file never had, with the sample table that
//! goes with it, so that the rest of the reader sees an ordinary pair.

use super::SAMPLES;
use crate::error::Result;
use crate::ole::Ole;
use crate::readers::Limits;

/// Header of the stream `Scan`, before its first block.
const HEADER: usize = 32;
/// Bytes from the start of a section to the end of the stream header: `PAYLOAD_SKIP` less that header.
const PAD: usize = 12;
const _: () = assert!(super::scan::PAYLOAD_SKIP == (PAD + HEADER) as u64);
/// What the sample table adds to the start of a section (`idx::sections`).
const TABLE_LEAD: u32 = 20;

fn table_path() -> String {
    format!("{SAMPLES}SampleIdxTable")
}

/// The samples that keep their blocks in the container, in order; none when the file has a sample table (its blocks are in a `.wiff.scan`).
fn samples(ole: &Ole) -> Vec<u32> {
    if ole.has(&table_path()) {
        return Vec::new();
    }
    let number = |p: &str| {
        p.strip_prefix(SAMPLES)?
            .strip_prefix("Sample")?
            .strip_suffix("/Scan")?
            .parse::<u32>()
            .ok()
    };
    let mut v: Vec<u32> = ole.paths_list().filter_map(number).collect();
    crate::sortc::slice_ord(&mut v);
    v.dedup();
    v
}

/// True when the spectra are inside the `.wiff`.
fn holds_spectra(ole: &Ole) -> bool {
    !samples(ole).is_empty()
}

/// True for a `.wiff` copy cut so early that its sample table is not listed: whether its spectra were inside is unknown, and no `.wiff.scan` would open it.
/// A directory that is whole says that the file never had the table, whatever its streams lost.
pub(super) fn cut_early(ole: &Ole) -> bool {
    ole.tables_lost() && !ole.has(&table_path())
}

/// True when the `.wiff` of these bytes waits for no `.wiff.scan`: its spectra are inside, or it is cut so early that it is refused with or without one.
pub fn opens_alone(wiff: Vec<u8>, name: &str) -> bool {
    let len = wiff.len() as u64;
    match super::container_partial(Box::new(wiff), len, name, &Limits::held()) {
        Ok(ole) => holds_spectra(&ole) || cut_early(&ole),
        Err(e) => e.key == "err.file.wiffTruncated",
    }
}

/// The blocks of the container as the bytes of a `.wiff.scan`; the sample table that places them is added to `ole`. `None` for a file that needs its partner.
pub(super) fn scan_of(ole: &mut Ole, limits: &Limits) -> Result<Option<Vec<u8>>> {
    let ids = samples(ole);
    if ids.is_empty() {
        return Ok(None);
    }
    let (mut scan, mut table) = (Vec::<u8>::new(), vec![0u8; HEADER]);
    for id in ids {
        let Some(b) = ole.read(&format!("{SAMPLES}Sample{id}/Scan")) else {
            continue;
        };
        limits.fits((scan.len() + PAD + b.len()) as u64)?;
        // a sample with no block keeps its place in the table with position 0, as an injection that acquired nothing
        let at = match u32::try_from(scan.len()) {
            Ok(at) if b.len() > HEADER => at + TABLE_LEAD,
            _ => 0,
        };
        table.extend([id, at, 0, 0].iter().flat_map(|v| v.to_le_bytes()));
        if at > 0 {
            scan.resize(scan.len() + PAD, 0);
            scan.extend_from_slice(&b);
        }
    }
    ole.add_stream(table_path(), table);
    Ok(Some(scan))
}
