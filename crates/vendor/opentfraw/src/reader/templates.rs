//! The scan events of the method, one table for each segment, written after the error log. The quadrupoles (TSQ from the Quantum XLS on, ISQ, DSQ)
//! write no event per scan, the ion trap of a GC (ITQ) a blank one: the segment and the event of the scan index name one of these.
//!
//! Layout: a zero, the number of segments and, for each segment, the number of its events and the events as in the scan trailer.

use std::io::{Read, Seek};

use super::*;

/// The most segments, and events in a segment, that the scan index can name.
const MOST: u32 = 1 << 16;

/// The event of each scan of `index`, or `None` when the table is not there, holds what no instrument writes, or lacks the event of a scan.
pub(super) fn events<R: Read + Seek>(
    r: &mut BinaryReader<R>,
    version: u32,
    rh: &RunHeader,
    index: &[ScanIndexEntry],
) -> Option<ScanEventTable> {
    at_table(r, version, rh)?;
    table(r, version, index)
}

/// Every event of the method, whatever the scans name (a run with an event per scan numbers its rows by the trailer, not by the method).
pub(super) fn listed<R: Read + Seek>(r: &mut BinaryReader<R>, version: u32, rh: &RunHeader) -> Option<ScanEventTable> {
    at_table(r, version, rh)?;
    let mut all = ScanEventTable::with_capacity(0);
    for e in segments(r, version)?.into_iter().flatten() {
        all.push(e);
    }
    Some(all)
}

/// Puts `r` at the method's table: after the error log.
fn at_table<R: Read + Seek>(r: &mut BinaryReader<R>, version: u32, rh: &RunHeader) -> Option<()> {
    read_log(r, version, rh.error_log_addr, rh.sample_info.error_log_length).ok()?;
    if rh.sample_info.error_log_length == 0 {
        r.seek_to(rh.error_log_addr).ok()?;
    }
    Some(())
}

/// The table at the position of `r`. Its number of segments is its own: a run whose head counts seven can hold one, with the events of all.
fn table<R: Read + Seek>(r: &mut BinaryReader<R>, version: u32, index: &[ScanIndexEntry]) -> Option<ScanEventTable> {
    let table = segments(r, version)?;
    let mut out = ScanEventTable::with_capacity(index.len());
    for e in index {
        let event = table.get(usize::from(e.scan_segment))?.get(usize::from(e.scan_event))?;
        out.push(event.clone());
    }
    Some(out)
}

/// The events of each segment, or `None` when there is no table at the position of `r` or it holds what no instrument writes.
fn segments<R: Read + Seek>(r: &mut BinaryReader<R>, version: u32) -> Option<Vec<Vec<ScanEvent>>> {
    let mut segments = r.read_u32().ok()?;
    if segments == 0 {
        segments = r.read_u32().ok()?;
    }
    if !(1..=MOST).contains(&segments) {
        return None;
    }
    let sizes = if version >= 66 {
        [crate::scan_event::DESCRIBED_BODY; 3]
    } else {
        [0; 3]
    };
    let mut table = Vec::new();
    let mut seen = ScanEventTable::with_capacity(0);
    for _ in 0..segments {
        let n = r.read_u32().ok().filter(|n| *n <= MOST)?;
        let mut events = Vec::new();
        for _ in 0..n {
            let e = ScanEvent::read(r, version, sizes).ok()?;
            seen.push(e.clone());
            events.push(e);
        }
        table.push(events);
    }
    if !seen.implausible(robust::FIRST_EVENT_LAYOUT, version).is_empty() {
        return None;
    }
    Some(table)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::scan_event::described_tests::described_event;
    use std::io::Cursor;

    fn row(segment: u16, event: u16) -> ScanIndexEntry {
        ScanIndexEntry {
            index: 0,
            scan_event: event,
            scan_segment: segment,
            packet_type: 24,
            data_size: 2,
            start_time: 1.0,
            total_current: 10.0,
            base_intensity: 5.0,
            base_mz: 200.0,
            low_mz: 100.0,
            high_mz: 300.0,
            offset: 0,
        }
    }

    /// Two segments: one full scan, then two transitions. The same event number means another event in another segment.
    fn method(version: u32) -> Vec<u8> {
        let event = |power, q1: &[f64]| {
            let mut b = described_event(version, power, q1, 0, &[], "");
            b[4] = 1;
            b
        };
        let mut b = Vec::new();
        b.extend([0u32, 2, 1].iter().flat_map(|v| v.to_le_bytes()));
        b.extend(event(1, &[]));
        b.extend(2u32.to_le_bytes());
        b.extend(event(2, &[250.5]));
        b.extend(event(2, &[310.25]));
        b
    }

    #[test]
    fn each_scan_takes_the_event_its_index_row_names() {
        for version in [57, 64, 66] {
            let index = [row(0, 0), row(1, 1), row(1, 0), row(1, 1)];
            let mut r = BinaryReader::new(Cursor::new(method(version)));
            let t = table(&mut r, version, &index).unwrap();
            let q1: Vec<Option<f64>> = (0..t.len())
                .map(|k| t.get(k).unwrap().reactions.first().map(|x| x.precursor_mz))
                .collect();
            assert_eq!(q1, [None, Some(310.25), Some(250.5), Some(310.25)]);
        }
    }

    #[test]
    fn a_table_that_is_not_there_or_lacks_an_event_gives_none() {
        let read =
            |b: Vec<u8>, index: &[ScanIndexEntry]| table(&mut BinaryReader::new(Cursor::new(b)), 66, index).is_some();
        assert!(read(method(66), &[row(1, 1)]));
        assert!(!read(method(66), &[row(1, 2)]), "no such event");
        assert!(!read(method(66), &[row(2, 0)]), "no such segment");
        assert!(!read(vec![7; 400], &[row(0, 0)]), "no table");
        let mut cut = method(66);
        cut.truncate(cut.len() - 20);
        assert!(!read(cut, &[row(0, 0)]), "cut");
    }
}
