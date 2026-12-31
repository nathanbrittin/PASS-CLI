//! The second check of a guessed layout (`robust::layout_for`): the scans of a sample are decoded with it and must come out as spectra, as the index
//! check (`robust::plausible_index`) cannot see a layout that reads the index well and the scan records wrong.

use std::io::{Read, Seek};

use super::RawFileReader;
use crate::error::{Error, Result};
use crate::reader::BinaryReader;
use crate::robust::Warning;
use crate::scan_index::ScanIndexEntry;

/// The most scans decoded: the first, the last and the ones spread between.
const SAMPLE: usize = 50;

impl RawFileReader {
    /// The format version the file writes (`version` is the layout it is read with; the two differ for a version no real file verified).
    pub fn version_found(&self) -> u32 {
        self.header.found_version
    }

    /// Decodes a sample of scans with the guessed layout. All finite, in range and not empty of structure: the warning gets the number of scans sampled.
    /// A scan that does not decode, or a peak that is not a number, refuses the file as `Error::VersionGuess`.
    pub(super) fn check_guessed_layout<S: Read + Seek>(&mut self, source: &mut S) -> Result<()> {
        let found = self.header.found_version;
        if crate::robust::is_verified(found, self.version) {
            return Ok(());
        }
        let n = self.scan_index.len();
        let take = n.min(SAMPLE);
        let first = self.run_header.sample_info.first_scan_number;
        let fail = |check: String| Error::VersionGuess {
            found,
            read_as: self.version,
            check,
        };
        for j in 0..take {
            let k = if take > 1 { j * (n - 1) / (take - 1) } else { 0 };
            let number = first + k as u32;
            let peaks = self
                .read_scan_peaks(source, number)
                .map_err(|e| fail(format!("scan {number} does not decode: {e}")))?;
            // the peaks sit inside the m/z range the index names for the scan, up to the rounding of its fields
            let e = &self.scan_index[k];
            let slack = 1.0 + 1e-3 * e.high_mz;
            for p in &peaks {
                if !(p.mz.is_finite() && p.mz >= 0.0 && p.abundance.is_finite()) {
                    return Err(fail(format!("scan {number} holds a peak that is not a number")));
                }
                if p.mz < e.low_mz - slack || p.mz > e.high_mz + slack {
                    return Err(fail(format!(
                        "scan {number} holds a peak outside the m/z range of its index entry"
                    )));
                }
            }
        }
        for w in &mut self.warnings {
            if let Warning::VersionGuessed { sampled, .. } = w {
                *sampled = take as u32;
            }
        }
        Ok(())
    }
}

/// Whether the bytes at the start of a scan record are a packet header of the scan: its m/z range (two `f32` at 32 and 36) is the range its index entry
/// names. A sparse ion-trap scan is smaller than 100 bytes and still a packet (a header is 40 bytes); a flat TSQ record is not.
pub(super) fn packet_header_fits<R: Read + Seek>(r: &mut BinaryReader<R>, data_addr: u64, e: &ScanIndexEntry) -> bool {
    let at = r.position();
    let fits = (|| -> Result<bool> {
        r.seek_to(data_addr.saturating_add(e.offset))?;
        let h = r.read_bytes(40)?;
        let f = |i: usize| f64::from(f32::from_le_bytes([h[i], h[i + 1], h[i + 2], h[i + 3]]));
        let near = |a: f64, b: f64| (a - b).abs() <= 1e-3 * b.abs().max(1.0);
        Ok(e.high_mz > 0.0 && near(f(32), e.low_mz) && near(f(36), e.high_mz))
    })()
    .unwrap_or(false);
    let _ = r.seek_to(at);
    fits
}

/// The version the file writes and the layout it is read with, when they differ.
pub(super) fn guessed<R: Read + Seek>(r: &mut BinaryReader<R>) -> Option<(u32, u32)> {
    r.seek_to(2 + 18 + 16).ok()?;
    let found = r.read_u32().ok()?;
    let read_as = crate::robust::layout_for(found)?;
    (!crate::robust::is_verified(found, read_as)).then_some((found, read_as))
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    fn entry(low: f64, high: f64, offset: u64) -> ScanIndexEntry {
        ScanIndexEntry {
            index: 0,
            scan_event: 1,
            scan_segment: 0,
            packet_type: 0,
            data_size: 52,
            start_time: 0.0,
            total_current: 0.0,
            base_intensity: 0.0,
            base_mz: 0.0,
            low_mz: low,
            high_mz: high,
            offset,
        }
    }

    #[test]
    fn a_small_record_is_a_packet_when_its_header_names_the_range_of_its_entry() {
        let mut bytes = vec![0u8; 10];
        let mut packet = vec![0u8; 40];
        packet[32..36].copy_from_slice(&400.0f32.to_le_bytes());
        packet[36..40].copy_from_slice(&2000.0f32.to_le_bytes());
        bytes.extend(packet);
        let mut r = BinaryReader::new(Cursor::new(bytes));
        assert!(packet_header_fits(&mut r, 5, &entry(400.0, 2000.0, 5)));
        assert!(!packet_header_fits(&mut r, 5, &entry(100.0, 2000.0, 5)));
        // a record that holds peaks from the start, as a flat TSQ one does
        assert!(!packet_header_fits(&mut r, 0, &entry(400.0, 2000.0, 0)));
        // past the end of the file
        assert!(!packet_header_fits(&mut r, 5, &entry(400.0, 2000.0, 500)));
    }

    #[test]
    fn a_version_is_guessed_only_where_the_layout_differs_from_the_number() {
        let header = |v: u32| {
            let mut b = vec![0u8; 2 + 18 + 16];
            b.extend(v.to_le_bytes());
            BinaryReader::new(Cursor::new(b))
        };
        assert_eq!(guessed(&mut header(65)), Some((65, 64)));
        assert_eq!(guessed(&mut header(66)), None);
        // 50 is read with the layout of 57 as a verified alias: no guess
        assert_eq!(guessed(&mut header(50)), None);
        assert_eq!(guessed(&mut header(62)), None);
        assert_eq!(guessed(&mut header(0)), None);
    }
}
