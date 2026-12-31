//! The records of `MSScan.bin`, one per scan: the good ones, and how many are cut or damaged.

use super::{bad, record, Field, Layout, ScanRec, DATA_OFFSET_AT, HEADER_MIN};
use crate::error::{Error, Result};

/// The records of an `MSScan.bin`, the scans of a copy cut short that are left out, and the damaged records left out. `data_len`: size of the file that
/// holds the points of a record (`MSPeak.bin`, or `MSProfile.bin` for a profile), to check that every spectrum lies inside it. `scans`: how many scans the other files of the folder announce (`MSTS.xml`). A copy cut short keeps its whole
/// scans: fewer whole records than announced scans are a cut (a part of a record at the end is dropped only then), and so are the last records whose points lie
/// past the end of `MSPeak.bin`. A record with no time, or one before good ones with points outside `MSPeak.bin`, is damaged: left out and counted, the
/// others are read. A part of a record that no announced scan explains is an error (the layout does not fit the file).
pub fn parse(
    bytes: &[u8],
    layout: &Layout,
    data_len: impl Fn(&ScanRec) -> u64,
    scans: Option<usize>,
) -> Result<(Vec<ScanRec>, usize, usize)> {
    if bytes.len() < HEADER_MIN {
        return Err(bad(format!("MSScan.bin has {} bytes", bytes.len())));
    }
    let start = i32::from_le_bytes([
        bytes[DATA_OFFSET_AT],
        bytes[DATA_OFFSET_AT + 1],
        bytes[DATA_OFFSET_AT + 2],
        bytes[DATA_OFFSET_AT + 3],
    ]) as usize;
    let n = layout.record_len;
    let rest = bytes.len().saturating_sub(start);
    let whole = rest / n;
    let fragment = !rest.is_multiple_of(n);
    if start < DATA_OFFSET_AT + 4
        || start > bytes.len()
        || (fragment && !scans.is_some_and(|a| a > whole))
    {
        let seen = scans
            .filter(|s| *s > 0 && start <= bytes.len())
            .map(|s| {
                format!(
                    ", {s} scans announced: record size {:.2}",
                    (bytes.len() - start) as f64 / s as f64
                )
            })
            .unwrap_or_default();
        return Err(bad(format!(
            "MSScan.bin: {} bytes, records from {start}, a record of {n} bytes does not fit{seen}",
            bytes.len()
        )));
    }
    let mut out = Vec::new();
    out.try_reserve_exact(whole)
        .map_err(|_| Error::memory_budget())?;
    // records whose points lie inside MSPeak.bin and that have a time; the bad ones since the last good one: past the end (a cut when they are the
    // last ones) and with no time (damaged wherever they are)
    let (mut damaged, mut past, mut no_time) = (0, 0, 0);
    for (ordinal, r) in bytes[start..].chunks_exact(n).enumerate() {
        let rec = record(layout, ordinal, r);
        let inside = rec
            .offset
            .checked_add(rec.bytes as u64)
            .is_some_and(|e| e <= data_len(&rec));
        // a record of zeros is a sector lost in the copy, not a scan at time 0;
        // an impossible MS level or negative/multi-bit ScanType is likewise a corrupted record
        let bad_meta = !(0..=10).contains(&rec.level)
            || rec.scan_type < 0
            || (rec.scan_type > 0 && (rec.scan_type as u32).count_ones() > 1);
        if !rec.time_min.is_finite() || bad_meta || r.iter().all(|b| *b == 0) {
            no_time += 1;
        } else if !inside {
            past += 1;
        } else {
            damaged += past + no_time;
            (past, no_time) = (0, 0);
            out.push(rec);
        }
    }
    // the last record is told already when the file is cut or its last records are no scans
    let told = fragment || no_time > 0 || past > 0;
    damaged += usize::from(!told && drop_blank(&mut out, &bytes[start..start + whole * n], layout));
    let attese = scans.unwrap_or(0).max(whole + usize::from(fragment));
    let astray = crate::agilent::points_check::leave_out_of_time(&mut out);
    Ok((out, attese - whole + past, damaged + no_time + astray))
}

/// What a record says of the ions of its scan: zero in a scan without any.
const OF_IONS: [&str; 6] = [
    "TIC",
    "BasePeakMZ",
    "BasePeakValue",
    "SpectrumFormatID",
    "SpectrumOffset",
    "ByteCount",
];

/// Takes out the scan of the last record of `rows` when that ends blank.
fn drop_blank(out: &mut Vec<ScanRec>, rows: &[u8], layout: &Layout) -> bool {
    ends_blank(rows, layout) && out.pop().is_some()
}

/// The end of the last record of `rows` is blank (a disk that reserved the space first): it still has its time, and no place of its points. Its zeros go back over
/// `PointCount`, and it has a signal or lacks a setting (the mass range, the cycle) that every other record states. A scan without ions states them and has no signal.
fn ends_blank(rows: &[u8], layout: &Layout) -> bool {
    let n = layout.record_len;
    let Some((others, last)) = rows.len().checked_sub(n).map(|k| rows.split_at(k)) else {
        return false;
    };
    let zeros = last.iter().rev().take_while(|b| **b == 0).count();
    let Some(points) = layout.at("PointCount").filter(|f| n - zeros <= f.at) else {
        return false;
    };
    let astray = |r: &[u8]| {
        layout.int(r, "PointCount") == Some(0) && layout.real(r, "TIC").unwrap_or(0.0) > 0.0
    };
    let stated = |f: &Field| {
        let own = |r: &[u8]| r[f.at..f.at + f.kind.size()].iter().any(|b| *b != 0);
        others.chunks_exact(n).all(own)
    };
    let mut settings = layout
        .fields
        .iter()
        .filter(|f| (n - zeros..points.at).contains(&f.at) && !OF_IONS.contains(&f.name.as_str()));
    !others.is_empty()
        && (settings.any(stated) || (astray(last) && !others.chunks_exact(n).any(astray)))
}
