//! A copy of the right length whose end was never written: the disk gave the place and the bytes stayed zero. Such a file is read as the copy cut at its last
//! byte that is not zero, so every check for a cut (`robust`) says what is missing. A whole file can end with zeros too (the last fields of a trailer
//! record, some filling after it), so zeros count only where one of the structures an instrument always writes is blank from its first byte.
use std::io::{Read, Seek};

use super::*;

/// Whether the last of `n` trailer records of `size` bytes from `at` is blank. A quadrupole without trailer values writes one zero byte for each scan: no record.
pub(super) fn blank_record<R: Read + Seek>(r: &mut BinaryReader<R>, at: u64, n: u32, size: usize) -> Result<bool> {
    let (size, back) = (size as u64, r.position());
    let last = at.saturating_add(size.saturating_mul(u64::from(n.saturating_sub(1))));
    let end = zeros_from(r)?;
    r.seek_to(back)?;
    Ok(size >= FEWEST && end.is_some_and(|end| end <= last))
}

/// Fewer zeros than the smallest entry of a scan index blank no structure.
const FEWEST: u64 = 72;

/// First byte of the zeros at the end of the file; `None` when they are fewer than `FEWEST`.
pub(super) fn zeros_from<R: Read + Seek>(r: &mut BinaryReader<R>) -> Result<Option<u64>> {
    let len = r.length()?;
    let (mut end, mut size) = (len, FEWEST);
    while end > 0 {
        let n = size.min(end);
        r.seek_to(end - n)?;
        let b = r.read_bytes(n as usize)?;
        if let Some(last) = b.iter().rposition(|&x| x != 0) {
            end = end - n + last as u64 + 1;
            break;
        }
        end -= n;
        size = 1 << 16;
    }
    Ok((len - end >= FEWEST).then_some(end))
}

/// Whether the `n` bytes at `at` are all in the file and all 0.
fn zeros_at<R: Read + Seek>(r: &mut BinaryReader<R>, at: u64, n: u64, len: u64) -> Result<bool> {
    if at.saturating_add(n) > len {
        return Ok(false);
    }
    r.seek_to(at)?;
    Ok(r.read_bytes(n as usize)?.iter().all(|&b| b == 0))
}

/// Where the file stops, when the zeros at its end cover a run header, a row of a scan index or a scan event of a controller at `addrs`.
/// The end of the file is read only when one of these structures is blank: the head of a whole file is read without it. The reader is left anywhere.
pub(super) fn end_of_copy<R: Read + Seek>(r: &mut BinaryReader<R>, version: u32, addrs: &[u64]) -> Result<Option<u64>> {
    let len = r.length()?;
    let row = ScanIndexEntry::min_size_for_version(version);
    let event = ScanEventPreamble::size_for_version(version) as u64;
    // where the last of the blank structures starts
    let mut blank_from: Option<u64> = None;
    for &addr in addrs.iter().filter(|&&a| a != 0 && a < len) {
        r.seek_to(addr)?;
        // a structure past the end of the file is a plain cut, which the other checks already say
        let Ok(h) = RunHeader::read(r, version) else {
            continue;
        };
        // the last bytes of a header can be 0: its own address, near its end, never is
        if h.own_addr == 0 {
            blank_from = blank_from.max(Some(r.position() - 1));
            continue;
        }
        let scans = u64::from(compute_num_scans(
            h.sample_info.first_scan_number,
            h.sample_info.last_scan_number,
        ));
        // a detector writes its data and its index before its run header
        if scans == 0 || h.nsegs == 0 || h.scan_index_addr <= addr {
            continue;
        }
        let last_row = h.scan_index_addr.saturating_add((scans - 1).saturating_mul(row));
        if zeros_at(r, last_row, row, len)? {
            blank_from = blank_from.max(Some(last_row));
        }
        let (events, trailer) = (h.scan_trailer_addr, h.scan_params_addr);
        if events > addr && trailer > events.saturating_add(event) && zeros_at(r, trailer - event, event, len)? {
            blank_from = blank_from.max(Some(trailer - event));
        }
    }
    let Some(from) = blank_from else {
        return Ok(None);
    };
    // zeros in the middle of a file are damage of another kind
    Ok(zeros_from(r)?.filter(|&end| end <= from))
}
