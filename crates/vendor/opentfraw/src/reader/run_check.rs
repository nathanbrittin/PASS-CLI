//! The run header against the streams around it. Nothing in the file guards its scan numbers and stream addresses, so junk over them reads as a smaller
//! file; the scan index lies whole between its own address and the next stream, and that is what says how many scans the run has. A header that disagrees is
//! made again from a sound index (`rebuild`); what the index cannot settle refuses the file (`check`).
use std::io::{Read, Seek};

use crate::error::{Error, Result};
use crate::reader::BinaryReader;
use crate::robust::{self, Warning};
use crate::run_header::RunHeader;
use crate::scan_event::ScanEventPreamble;
use crate::scan_index::ScanIndexEntry;

/// The scan count of a damaged run header made again from the index: when the bytes between the index and the next stream are a whole number of entries, not
/// the number declared, and each one is an entry a real run could write, the scan numbers (from 1, as every real file has them), the times, the m/z range and
/// the highest current of `rh` are set from them. `None` (nothing changed) when the header fits or the index cannot say it.
pub(super) fn rebuild<R: Read + Seek>(
    r: &mut BinaryReader<R>,
    rh: &mut RunHeader,
    version: u32,
    controllers: &[u64],
    declared: u32,
) -> Result<Option<Warning>> {
    let size = ScanIndexEntry::min_size_for_version(version);
    let file_len = r.length()?;
    let Some(next) = next_stream(rh, controllers).filter(|&a| a <= file_len) else {
        return Ok(None);
    };
    let bytes = next - rh.scan_index_addr;
    let scans = u32::try_from(bytes / size).unwrap_or(0);
    if scans == 0 || bytes % size != 0 || scans == declared {
        return Ok(None);
    }
    r.seek_to(rh.scan_index_addr)?;
    let mut index = Vec::with_capacity(scans as usize);
    for _ in 0..scans {
        index.push(ScanIndexEntry::read(r, version)?);
    }
    let (Some(first), Some(last)) = (index.first(), index.last()) else {
        return Ok(None);
    };
    let times = (first.start_time, last.start_time);
    if robust::plausible_index(&index, times, rh.data_addr, file_len).is_err() {
        return Ok(None);
    }
    let info = &mut rh.sample_info;
    (info.first_scan_number, info.last_scan_number) = (1, scans);
    (info.start_time, info.end_time) = times;
    info.low_mz = index.iter().map(|e| e.low_mz).fold(f64::INFINITY, f64::min);
    info.high_mz = index.iter().map(|e| e.high_mz).fold(0.0, f64::max);
    info.max_ion_current = index.iter().map(|e| e.total_current).fold(0.0, f64::max);
    Ok(Some(Warning::RunHeaderRebuilt { declared, scans }))
}

/// First version whose scan-event table has its number of events only in the run header.
const EVENTS_IN_HEADER: u32 = 64;

/// Checks a run header whose index (`index`, every entry it declares) was read whole: the index must end where the next stream starts and the event count
/// must not be zero over a table that holds an event per scan. `controllers` are the run-header addresses of the file.
pub(super) fn check<R: Read + Seek>(
    r: &mut BinaryReader<R>,
    rh: &RunHeader,
    version: u32,
    index: &[ScanIndexEntry],
    controllers: &[u64],
) -> Result<()> {
    let size = ScanIndexEntry::min_size_for_version(version);
    let scans = index.len() as u64;
    let end = rh.scan_index_addr.saturating_add(scans * size);
    let file_len = r.length()?;
    let next = next_stream(rh, controllers).unwrap_or(file_len);
    if end > next {
        return Err(misfit(format!(
            "{scans} scans declared, but the scan index holds {}",
            (next - rh.scan_index_addr) / size
        )));
    }
    if next.min(file_len).saturating_sub(end) >= size {
        r.seek_to(end)?;
        let after = ScanIndexEntry::read(r, version)?;
        if index.last().is_some_and(|last| goes_on(last, &after)) {
            return Err(misfit(format!(
                "{scans} scans declared, but the scan index goes on after them"
            )));
        }
    }
    let table = rh.scan_params_addr.min(file_len).saturating_sub(rh.scan_trailer_addr);
    let event = ScanEventPreamble::size_for_version(version) as u64;
    if version >= EVENTS_IN_HEADER && rh.ntrailer == 0 && table >= scans * event {
        return Err(misfit(format!(
            "no scan event declared, but their table holds {table} bytes"
        )));
    }
    Ok(())
}

/// Whether the schema of the scan trailer, which lies between the error log and the scan events, can be there.
pub(super) fn trailer_schema_fits(rh: &RunHeader) -> bool {
    rh.error_log_addr <= rh.scan_trailer_addr
}

/// The first address after the start of the scan index that another structure of the file has.
fn next_stream(rh: &RunHeader, controllers: &[u64]) -> Option<u64> {
    [
        rh.data_addr,
        rh.inst_log_addr,
        rh.error_log_addr,
        rh.unk_addr,
        rh.scan_trailer_addr,
        rh.scan_params_addr,
    ]
    .iter()
    .chain(controllers)
    .copied()
    .filter(|&a| a > rh.scan_index_addr)
    .min()
}

/// Whether the bytes after the last declared entry are the entry of one more scan: a later time and an ordered m/z range.
fn goes_on(last: &ScanIndexEntry, after: &ScanIndexEntry) -> bool {
    after.start_time.is_finite()
        && after.start_time > last.start_time
        // a run in minutes: bytes of another structure read as a number are mostly far from it
        && after.start_time - last.start_time < 1e4
        && after.low_mz.is_finite()
        && after.high_mz.is_finite()
        && after.low_mz >= 0.0
        && after.low_mz <= after.high_mz
}

fn misfit(check: String) -> Error {
    Error::RunHeaderMisfit { check }
}
