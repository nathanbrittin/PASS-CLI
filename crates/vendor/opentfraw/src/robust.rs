//! What `RawFileReader::open` does with a file that is not exactly as the format says: a version no real file has verified, a copy that stops early, a stream
//! that cannot be read. Each case opens the file as far as it is sound and says what was left out (`Warning`); a file with nothing sound in it is refused with
//! an error that names the structure, the format version and the byte where it stopped. Used by `reader.rs` and by mzLab's `raw.rs`/`rawlettore.rs`.

use crate::error::Error;
use crate::scan_format::ScanDataFormat;
use crate::scan_index::ScanIndexEntry;

/// The format versions whose layout has been checked against real files. Any other number, including the documented 8 whose layout the code
/// still knows, is refused (`Error::UnsupportedVersion`) until a real file verifies it: a layout read on trust would give values nobody checked.
pub const VERIFIED_VERSIONS: [u32; 6] = [57, 60, 62, 63, 64, 66];

/// First format version whose scan events put the polarity, mode, MS power, scan type and ionization codes where `ScanEventTable::implausible` reads them.
pub const FIRST_EVENT_LAYOUT: u32 = 57;

/// Versions a real file verified whose container is read with the layout of another one: (written, layout). Versions 47 and 50 (LCQ) hold the layout of 57 in
/// every structure up to the scan index; only their scan records (`scan_legacy`) and the length of their scan events differ. Version 17 has a container of its
/// own (`reader::first`), which gives the same structures. Version 61 (an LTQ Orbitrap of 2009) is read as 60.
pub const VERIFIED_AS: [(u32, u32); 4] = [(17, 57), (47, 57), (50, 57), (61, 60)];

/// The layout that reads a file which writes `found`: the number itself when a real file verified it, else the highest verified one below it (the lowest
/// verified one for a smaller number, 66 for anything above). A number no Xcalibur ever wrote (0 or above 100) has no layout.
pub fn layout_for(found: u32) -> Option<u32> {
    if VERIFIED_VERSIONS.contains(&found) {
        return Some(found);
    }
    if let Some((_, layout)) = VERIFIED_AS.iter().find(|(w, _)| *w == found) {
        return Some(*layout);
    }
    if !(1..=100).contains(&found) {
        return None;
    }
    Some(
        VERIFIED_VERSIONS
            .iter()
            .rev()
            .find(|v| **v < found)
            .copied()
            .unwrap_or(VERIFIED_VERSIONS[0]),
    )
}

/// Whether a real file verified the version the file writes (`found`) with the layout it is read with (`layout`).
pub fn is_verified(found: u32, layout: u32) -> bool {
    found == layout || VERIFIED_AS.contains(&(found, layout))
}

/// What `open` left out or assumed. Order of the file is kept; every entry is one line in `method/1.warnings`.
#[derive(Debug, Clone, PartialEq)]
pub enum Warning {
    /// The file ends inside the scan data: the scans that lie whole before byte `file_len` are in the index, the others are not.
    Truncated {
        file_len: u64,
        /// First byte of the first scan that is not whole.
        cut_at: u64,
        scans_declared: u32,
        scans_readable: u32,
    },
    /// The file writes a format version no real file verified: it was read with the layout of `read_as` and every check of the scan index and of a sample of
    /// scans (`sampled`) held.
    VersionGuessed { found: u32, read_as: u32, sampled: u32 },
    /// The Adler-32 of the head of the file (`head_checksum`) is not the one the header stores: the first 10 MiB were changed or cut after the file was written.
    /// The file is read as usual.
    HeaderChecksum { stored: u32, computed: u32 },
    /// The run header does not fit the scan index, which is whole: the scan numbers, times and m/z range come from the index (`scans`), not from the
    /// header (`declared` scans).
    RunHeaderRebuilt { declared: u32, scans: u32 },
    /// A structure that is not needed to list and read the scans could not be read; the file opens without it.
    Skipped {
        stage: &'static str,
        offset: u64,
        detail: String,
    },
}

impl Warning {
    /// One line of English for the method document and the diagnosis (`method/1.warnings`, "Copy diagnostics").
    pub fn text(&self) -> String {
        match self {
            Self::Truncated {
                file_len,
                cut_at,
                scans_declared,
                scans_readable,
            } => {
                // an offset past the end was read from a damaged index: it names no byte of the file, so it is not shown
                let next = scans_readable + 1;
                let start = if cut_at < file_len {
                    format!("starts at byte {cut_at}")
                } else {
                    "starts past the end of the file".to_string()
                };
                format!("File cut: {scans_readable} of {scans_declared} scans are whole before byte {file_len} (scan {next} {start})")
            }
            Self::VersionGuessed {
                found,
                read_as,
                sampled,
            } => format!(
                "Format version {found} is not verified: read with the layout of version {read_as}; the scan index and {sampled} sampled scans passed the checks"
            ),
            Self::HeaderChecksum { stored, computed } => format!(
                "Header checksum: the file stores {stored:#010x}, its first 10 MiB give {computed:#010x}; the head of the file was changed or cut, the scans are read as usual"
            ),
            Self::RunHeaderRebuilt { declared, scans } => format!(
                "Run header damaged: it declares {declared} scans and the scan index holds {scans}; the scan numbers, the times and the m/z range of the run come from the index"
            ),
            Self::Skipped {
                stage,
                offset,
                detail,
            } => format!("{stage} not read (byte {offset}): {detail}"),
        }
    }
}

/// Smallest packet of a scan in the packet layout (its header).
const PACKET_HEADER_BYTES: u64 = 40;

/// First byte after the record of scan `k`, as far as the index says.
/// Flat TSQ v63: the offset is already the end of the record. Flat TSQ v66: the record has `data_size` bytes. Packet layout (`data_size` is not a byte count there):
/// records follow each other, so the next scan starts where this one ends; the last one ends where the nearest stream after it starts (`streams`: the other
/// addresses of the run header), or after its header when no stream follows.
fn record_end(index: &[ScanIndexEntry], k: usize, format: ScanDataFormat, data_addr: u64, streams: &[u64]) -> u64 {
    let Some(e) = index.get(k) else {
        return 0;
    };
    let at = data_addr.saturating_add(e.offset);
    match format {
        ScanDataFormat::FlatV63 => at,
        ScanDataFormat::FlatV66 => at.saturating_add(u64::from(e.data_size)),
        ScanDataFormat::FixedPointV50 => at.saturating_add(crate::scan_legacy::bytes_after(e)),
        ScanDataFormat::PacketHeader => {
            let floor = at.saturating_add(PACKET_HEADER_BYTES);
            match index.get(k + 1) {
                Some(n) => data_addr.saturating_add(n.offset).max(floor),
                None => streams.iter().copied().filter(|&a| a >= floor).min().unwrap_or(floor),
            }
        }
    }
}

/// How many entries at the start of the index lie whole before `file_len`, and the first byte of the first one that does not (`None` when all do).
pub fn whole_prefix(
    index: &[ScanIndexEntry],
    format: ScanDataFormat,
    data_addr: u64,
    streams: &[u64],
    file_len: u64,
) -> (usize, Option<u64>) {
    for (k, e) in index.iter().enumerate() {
        if record_end(index, k, format, data_addr, streams) > file_len {
            return (k, Some(data_addr.saturating_add(e.offset)));
        }
    }
    (index.len(), None)
}

/// First byte after the start of the record of `e` that its own entry names (its header for the packet layout): data past the end of the file from it
/// cannot be read, whatever the entries around it say.
fn own_end(e: &ScanIndexEntry, format: ScanDataFormat, data_addr: u64) -> u64 {
    let at = data_addr.saturating_add(e.offset);
    match format {
        ScanDataFormat::FlatV63 => at,
        ScanDataFormat::FlatV66 => at.saturating_add(u64::from(e.data_size)),
        ScanDataFormat::FixedPointV50 => at.saturating_add(crate::scan_legacy::bytes_after(e)),
        ScanDataFormat::PacketHeader => at.saturating_add(PACKET_HEADER_BYTES),
    }
}

/// [`whole_prefix`] that tells a cut from one damaged entry: the index is kept up to the last entry that lies whole, so an entry pointing past the end among
/// sound ones loses its scan only (left in the index, listed in the third value, its data never read), while a cut loses the scans after it (the second
/// value is the first byte of the first scan past the cut).
pub fn kept_prefix(
    index: &[ScanIndexEntry],
    format: ScanDataFormat,
    data_addr: u64,
    streams: &[u64],
    file_len: u64,
) -> (usize, Option<u64>, Vec<u32>) {
    let (whole, cut_at) = whole_prefix(index, format, data_addr, streams, file_len);
    if cut_at.is_none() {
        return (whole, None, Vec::new());
    }
    let keep = (whole..index.len())
        .rev()
        .find(|&k| record_end(index, k, format, data_addr, streams) <= file_len)
        .map_or(whole, |k| k + 1);
    let damaged = (whole..keep)
        .filter(|&k| index.get(k).is_some_and(|e| own_end(e, format, data_addr) > file_len))
        .map(|k| k as u32)
        .collect();
    let cut_at = index.get(keep).map(|e| data_addr.saturating_add(e.offset));
    (keep, cut_at, damaged)
}

/// Length of the longest prefix of the index whose times are finite, not negative and never decrease. An index that the file cuts short is followed by bytes of
/// other structures that read as entries; they do not keep the order.
pub fn ordered_prefix(index: &[ScanIndexEntry]) -> usize {
    let mut last = 0.0f64;
    for (k, e) in index.iter().enumerate() {
        if !e.start_time.is_finite() || e.start_time < last {
            return k;
        }
        last = e.start_time;
    }
    index.len()
}

/// The entries of the index that no run wrote: those with zero bytes over their m/z range or their offset while other scans have them (only the first record
/// starts at 0, with the scans without data that come before it), and the fewest whose removal leaves the times finite and never falling, so one time that is too high does not condemn the scans after it.
/// A run may repeat a time.
pub fn misplaced(index: &[ScanIndexEntry]) -> Vec<u32> {
    let ranges = index.iter().any(|e| e.high_mz > 0.0);
    let offsets = index.iter().any(|e| e.offset > 0);
    // an empty scan takes no bytes: every scan up to the first one with data starts at 0
    let first = index.iter().position(|e| e.data_size > 0).unwrap_or(0);
    let blank = |k: usize, e: &ScanIndexEntry| (ranges && e.high_mz == 0.0) || (offsets && k > first && e.offset == 0);
    if ordered_prefix(index) == index.len() && !index.iter().enumerate().any(|(k, e)| blank(k, e)) {
        return Vec::new();
    }
    // the longest run of times that never falls: `ends[n]` is the entry with the lowest time that closes a run of n + 1 entries
    let mut ends: Vec<(f64, usize)> = Vec::new();
    let mut before: Vec<Option<usize>> = vec![None; index.len()];
    for (k, e) in index.iter().enumerate() {
        // a time of zero after a scan with a time is a field of zero bytes, also when as many scans follow it as come before
        let zeroed = e.start_time == 0.0 && ends.last().is_some_and(|&(t, _)| t > 0.0);
        if blank(k, e) || zeroed || !(e.start_time.is_finite() && e.start_time >= 0.0) {
            continue;
        }
        let n = ends.partition_point(|&(t, _)| t <= e.start_time);
        before[k] = n.checked_sub(1).map(|p| ends[p].1);
        match ends.get_mut(n) {
            Some(end) => *end = (e.start_time, k),
            None => ends.push((e.start_time, k)),
        }
    }
    let mut sound = vec![false; index.len()];
    let mut at = ends.last().map(|&(_, k)| k);
    while let Some(k) = at {
        sound[k] = true;
        at = before[k];
    }
    (0..index.len() as u32).filter(|&k| !sound[k as usize]).collect()
}

/// The checks that decide whether a guessed layout (`layout_for`) reads the scan index as the file wrote it: every time finite, not negative, rising and inside
/// the run header's range, every m/z range finite and ordered, every offset inside the file. The first that fails is named.
pub fn plausible_index(
    index: &[ScanIndexEntry],
    run: (f64, f64),
    data_addr: u64,
    file_len: u64,
) -> std::result::Result<(), String> {
    if !(run.0.is_finite() && run.1.is_finite() && run.0 <= run.1) {
        return Err("the run header range is not finite and ordered".into());
    }
    if ordered_prefix(index) != index.len() {
        return Err("the scan times are not finite and rising".into());
    }
    // the run range is minutes written by the instrument; allow the rounding of its own fields
    let slack = 0.01 + 1e-3 * run.1.abs();
    for (k, e) in index.iter().enumerate() {
        let n = k + 1;
        if e.start_time < run.0 - slack || e.start_time > run.1 + slack {
            return Err(format!("the time of scan {n} is outside the run range"));
        }
        let mz_ok = |v: f64| v.is_finite() && v >= 0.0;
        if !(mz_ok(e.low_mz) && mz_ok(e.high_mz) && e.low_mz <= e.high_mz) {
            return Err(format!("the m/z range of scan {n} is not ordered"));
        }
        if data_addr.saturating_add(e.offset) > file_len {
            return Err(format!("the offset of scan {n} is past the end of the file"));
        }
    }
    Ok(())
}

/// An error of a structure the file cannot do without, with the structure and the version in front of the reason. Errors that already say what is wrong
/// with the file as a whole (signature, version, a cut) pass through; a stream that ends inside the structure is a cut (`Error::Truncated`).
pub fn stage_error(stage: &'static str, version: u32, file_len: u64, e: Error) -> Error {
    match e {
        // The stream ended inside the structure: a cut file, whatever the structure.
        Error::UnexpectedEof { offset, needed } => Error::Truncated {
            stage,
            file_len,
            needed: offset.saturating_add(needed as u64),
            readable: 0,
            declared: 0,
        },
        // A fixed-size structure that the remaining bytes cannot hold is cut too (the reader checks the size before it reads).
        Error::AllocationTooLarge { offset, requested, .. }
            if matches!(stage, "FileHeader" | "RunHeader") && offset.saturating_add(requested) > file_len =>
        {
            Error::Truncated {
                stage,
                file_len,
                needed: offset.saturating_add(requested),
                readable: 0,
                declared: 0,
            }
        }
        Error::BadMagic(_)
        | Error::BadSignature(_)
        | Error::UnsupportedVersion(_)
        | Error::Truncated { .. }
        | Error::Stage { .. } => e,
        source => Error::Stage {
            stage,
            version,
            file_len,
            source: Box::new(source),
        },
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn entry(t: f64, offset: u64, size: u32) -> ScanIndexEntry {
        ScanIndexEntry {
            index: 0,
            scan_event: 1,
            scan_segment: 1,
            packet_type: 0,
            data_size: size,
            start_time: t,
            total_current: 0.0,
            base_intensity: 0.0,
            base_mz: 0.0,
            low_mz: 0.0,
            high_mz: 0.0,
            offset,
        }
    }

    #[test]
    fn whole_prefix_stops_at_the_first_scan_that_does_not_fit() {
        let ix: Vec<_> = (0..5).map(|k| entry(k as f64, k * 100, 100)).collect();
        let f = ScanDataFormat::PacketHeader;
        // the last record ends where the nearest later stream starts
        assert_eq!(whole_prefix(&ix, f, 1000, &[1500, 9999], 1500), (5, None));
        assert_eq!(whole_prefix(&ix, f, 1000, &[1500], 1499), (4, Some(1400)));
        assert_eq!(whole_prefix(&ix, f, 1000, &[1500], 1299), (2, Some(1200)));
        assert_eq!(whole_prefix(&ix, f, 1000, &[1500], 999), (0, Some(1000)));
        // no stream after the data: the last record is whole when its header is
        assert_eq!(whole_prefix(&ix, f, 1000, &[], 1440), (5, None));
        assert_eq!(whole_prefix(&ix, f, 1000, &[], 1439), (4, Some(1400)));
        // flat v63: the offset is the end of the record
        let flat: Vec<_> = (0..3).map(|k| entry(k as f64, (k + 1) * 50, 2)).collect();
        assert_eq!(
            whole_prefix(&flat, ScanDataFormat::FlatV63, 100, &[], 200),
            (2, Some(250))
        );
    }

    #[test]
    fn one_entry_past_the_end_among_sound_ones_is_damaged_not_a_cut() {
        let mut ix: Vec<_> = (0..5).map(|k| entry(k as f64, k * 100, 100)).collect();
        let f = ScanDataFormat::PacketHeader;
        // a sound file: nothing damaged, nothing cut
        assert_eq!(kept_prefix(&ix, f, 1000, &[1500], 1500), (5, None, vec![]));
        // a cut keeps its meaning: the scans past it are lost, none is damaged
        assert_eq!(kept_prefix(&ix, f, 1000, &[1500], 1299), (2, Some(1200), vec![]));
        // scan 2 points far past the end: only scan 2 is left without data (scan 1 starts where its own entry says)
        ix[2].offset = 1 << 40;
        assert_eq!(kept_prefix(&ix, f, 1000, &[1500], 1500), (5, None, vec![2]));
        // the first scan damaged: the file is not refused
        let mut first: Vec<_> = (0..3).map(|k| entry(k as f64, k * 100, 100)).collect();
        first[0].offset = 1 << 40;
        assert_eq!(kept_prefix(&first, f, 1000, &[1300], 1300), (3, None, vec![0]));
    }

    #[test]
    fn the_ordered_prefix_ends_where_the_times_stop_rising() {
        let ix = vec![entry(0.1, 0, 1), entry(0.2, 1, 1), entry(0.0, 2, 1)];
        assert_eq!(ordered_prefix(&ix), 2);
        assert_eq!(ordered_prefix(&ix[..2]), 2);
        assert_eq!(ordered_prefix(&[entry(f64::NAN, 0, 1)]), 0);
        assert_eq!(ordered_prefix(&[]), 0);
    }

    #[test]
    fn misplaced_names_the_blank_entries_and_the_fewest_that_break_the_order() {
        let times = |t: &[f64]| -> Vec<ScanIndexEntry> {
            t.iter()
                .enumerate()
                .map(|(k, &t)| entry(t, 10 * k as u64, 10))
                .collect()
        };
        assert!(misplaced(&[]).is_empty());
        // a repeated time and a first scan at time zero are sound
        assert!(misplaced(&times(&[0.0, 0.1, 0.1, 0.2])).is_empty());
        // zeros at the end, in the middle and one time that is too high
        assert_eq!(misplaced(&times(&[0.1, 0.2, 0.0, 0.0])), vec![2, 3]);
        assert_eq!(misplaced(&times(&[0.1, 0.2, 0.0, 0.3])), vec![2]);
        assert_eq!(misplaced(&times(&[0.1, 9.0, 0.2, 0.3])), vec![1]);
        assert_eq!(misplaced(&times(&[0.1, f64::NAN, -1.0, 0.3])), vec![1, 2]);
        // zeros over the range or the offset leave the times in order, and no run wrote them
        let mut ix = times(&[0.1, 0.2, 0.3, 0.4]);
        ix.iter_mut().for_each(|e| e.high_mz = 500.0);
        assert!(misplaced(&ix).is_empty());
        ix[0].high_mz = 0.0;
        ix[2].offset = 0;
        assert_eq!(misplaced(&ix), vec![0, 2]);
        // a run that starts with empty scans: they and the first scan with data start at 0, a later zero is still blank
        let sizes = [(0, 0), (0, 0), (0, 10), (10, 0), (10, 10), (20, 10)];
        let mut ix: Vec<_> = (0..6).map(|k| entry(0.1 * k as f64, sizes[k].0, sizes[k].1)).collect();
        assert!(misplaced(&ix).is_empty());
        ix[4].offset = 0;
        assert_eq!(misplaced(&ix), vec![4]);
    }

    #[test]
    fn plausible_index_names_the_first_check_that_fails() {
        let mut ix: Vec<_> = (0..4).map(|k| entry(k as f64 * 0.1, k * 100, 100)).collect();
        for e in &mut ix {
            e.high_mz = 500.0;
        }
        assert_eq!(plausible_index(&ix, (0.0, 0.3), 100, 1000), Ok(()));
        let e = plausible_index(&ix, (0.0, f64::NAN), 100, 1000).unwrap_err();
        assert!(e.contains("run header range"), "{e}");
        let e = plausible_index(&ix, (0.0, 0.2), 100, 1000).unwrap_err();
        assert!(e.contains("scan 4") && e.contains("run range"), "{e}");
        let e = plausible_index(&ix, (0.0, 0.3), 100, 350).unwrap_err();
        assert!(e.contains("offset of scan 4"), "{e}");
        ix[1].low_mz = 600.0;
        let e = plausible_index(&ix, (0.0, 0.3), 100, 1000).unwrap_err();
        assert!(e.contains("m/z range of scan 2"), "{e}");
        ix[1].low_mz = 0.0;
        ix[2].start_time = 0.0;
        let e = plausible_index(&ix, (0.0, 0.3), 100, 1000).unwrap_err();
        assert!(e.contains("rising"), "{e}");
    }

    #[test]
    fn the_layout_of_a_version_is_the_highest_verified_one_below_it() {
        assert_eq!(layout_for(66), Some(66));
        assert_eq!(layout_for(65), Some(64));
        assert_eq!(layout_for(62), Some(62));
        assert_eq!(layout_for(61), Some(60));
        assert_eq!(layout_for(58), Some(57));
        assert_eq!(layout_for(50), Some(57));
        assert_eq!(layout_for(8), Some(57));
        assert_eq!(layout_for(80), Some(66));
        assert_eq!(layout_for(0), None);
        assert_eq!(layout_for(101), None);
    }

    #[test]
    fn a_cut_offset_past_the_end_is_not_shown_as_a_byte() {
        let w = |cut_at| Warning::Truncated {
            file_len: 1000,
            cut_at,
            scans_declared: 9,
            scans_readable: 4,
        };
        assert!(w(900).text().ends_with("(scan 5 starts at byte 900)"));
        let far = w(1 << 62).text();
        assert!(far.ends_with("(scan 5 starts past the end of the file)"), "{far}");
        assert!(!far.contains(&(1u64 << 62).to_string()));
    }
}
