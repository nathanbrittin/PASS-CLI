//! The scan records of the LCQ ion traps (format versions 47 and 50, the oldest mzLab reads, and version 63 of a Deca XP, whose index names packet type 15), of the
//! ITQ ion trap (type 15) and of the DSQ quadrupole (type 1) of a TRACE GC: a list of centroid peaks, eight bytes each, no packet header and no
//! profile. `data_size` of the index entry is the number of peaks and `offset` the start of the record, as in the packet layout.
//!
//! Peak: a `u32` whose upper three bytes are the mantissa of the intensity and whose lowest byte holds its scale and flags of the peak, then the m/z as
//! two `u16`: the integer part and the fraction in 1/65536. The scale of a trap is a base-8 exponent in the lowest three bits (0 in 99.7 % of the peaks, 1 or
//! 2 in the strongest ones: intensity = mantissa * 8^exponent); that of a DSQ is the top bit alone (intensity = mantissa * 256). Checked against msconvert on
//! the 1927 scans of `LCQ6896.RAW` (PXD000211), on a run of version 63 and on public runs of a DSQ II and an ITQ 900: every peak equal, m/z and intensity.
//!
//! A profile scan (packet type 14) has its points BEFORE the place its index row names, as the flat records of a triple quadrupole: a `u32` (0), `n`
//! intensities of four bytes (the top bit marks a measured point: one without it is no point), then `data_size` segment records of 20 bytes: `u32`, `f32` first m/z, `f32` last m/z, `f64` step. The
//! `u32` of the first record is the offset where the points start, that of the closing one their bytes. Point `i` is at `first + i * step`. Checked against
//! msconvert on a public run of an LCQ Deca (version 62); a scan of more than one segment was not seen and is not read.

use std::io::{Read, Seek, SeekFrom};

use crate::error::{Error, Result};
use crate::reader::BinaryReader;
use crate::scan_data::Peak;
use crate::scan_index::ScanIndexEntry;

/// The format versions this layout belongs to (read with the container layout of 57, `robust::VERIFIED_AS`).
pub const VERSIONS: [u32; 2] = [47, 50];

/// Bytes of one peak.
pub const PEAK_BYTES: u64 = 8;

/// The packet types the scan index gives these records in a file newer than `VERSIONS`: 15 on the LCQ, 1 on the single quadrupoles of a TRACE GC (DSQ).
pub const PACKET_TYPES: [u32; 2] = [QUADRUPOLE, 15];

/// The packet type of a profile scan of an LCQ.
pub const PROFILE: u32 = 14;

/// Bytes of a segment record of a profile scan.
pub const SEGMENT_BYTES: u64 = 20;

/// The packet type of a DSQ.
const QUADRUPOLE: u32 = 1;

/// What the mantissa of an intensity is multiplied by, from the lowest byte of the peak.
fn scale(packet_type: u32, low: u8) -> f64 {
    if packet_type == QUADRUPOLE {
        return if low & 0x80 == 0 { 1.0 } else { 256.0 };
    }
    8f64.powi(i32::from(low & 7))
}

/// Bytes of the record of `e` from the place its index row names: its peaks, or the segment records of a profile (the points are before them).
pub fn bytes_after(e: &ScanIndexEntry) -> u64 {
    let size = if e.packet_type == PROFILE {
        SEGMENT_BYTES
    } else {
        PEAK_BYTES
    };
    u64::from(e.data_size) * size
}

/// Whether the records of `index` have this layout: the packet type says so and each record starts where the one before ends (the points of a profile are
/// between the two, so its place is only after that end). More than half of the scans decide, so a damaged entry loses its own scan only.
pub(crate) fn is_peak_list(index: &[ScanIndexEntry]) -> bool {
    let typed = index
        .iter()
        .filter(|e| e.packet_type == PROFILE || PACKET_TYPES.contains(&e.packet_type))
        .count();
    let joined = index
        .windows(2)
        .filter(|w| match w[0].offset.checked_add(bytes_after(&w[0])) {
            Some(end) if w[1].packet_type == PROFILE => w[1].offset > end,
            end => end == Some(w[1].offset),
        })
        .count();
    2 * typed > index.len() && 2 * joined + 1 >= index.len()
}

/// The points of the profile scan of index row `e`, appended to `mz` and `int`: all the measured ones, zeros too.
/// Points that do not start where the segment record says are another layout: an error, not numbers that look like a spectrum.
pub fn read_step_profile_into<R: Read + Seek>(
    source: &mut R,
    data_addr: u64,
    e: &ScanIndexEntry,
    mz: &mut Vec<f64>,
    int: &mut Vec<f32>,
) -> Result<()> {
    // the numbers come from the file: saturate instead of overflowing on a damaged pair
    source.seek(SeekFrom::Start(data_addr.saturating_add(e.offset)))?;
    let mut r = BinaryReader::new(&mut *source);
    let start = r.read_u32()?;
    let (first, last) = (f64::from(r.read_f32()?), f64::from(r.read_f32()?));
    let step = r.read_f64()?;
    let len = r.read_u32()?;
    let sound = first > 0.0 && last >= first && last.is_finite() && step > 0.0 && step.is_finite();
    let from = e
        .offset
        .checked_sub(u64::from(len))
        // the record keeps the low 32 bits of the place
        .filter(|&at| sound && e.data_size == 2 && len >= 4 && at as u32 == start)
        .ok_or(Error::AddressOutOfRange(e.offset))?;
    source.seek(SeekFrom::Start(data_addr.saturating_add(from).saturating_add(4)))?;
    let mut r = BinaryReader::new(&mut *source);
    let len = r.block_len(u64::from(len / 4) - 1, 4)?;
    let bytes = r.read_bytes(len)?;
    let words = bytes
        .chunks_exact(4)
        .map(|c| u32::from_le_bytes([c[0], c[1], c[2], c[3]]));
    crate::scan_data::make_room(mz, words.len());
    crate::scan_data::make_room(int, words.len());
    for (i, w) in words.enumerate() {
        // msconvert leaves out a point without the mark; every point of the real runs has it
        if w >> 31 == 1 {
            mz.push(first + i as f64 * step);
            int.push((w & 0x7fff_ffff) as f32);
        }
    }
    Ok(())
}

/// The peaks of the record at `data_addr + offset`, `count` of them, whose index row says `packet_type`.
pub fn read_fixed_point_peaks<R: Read + Seek>(
    source: &mut R,
    data_addr: u64,
    offset: u64,
    count: u32,
    packet_type: u32,
) -> Result<Vec<Peak>> {
    if count == 0 {
        return Ok(Vec::new());
    }
    // both numbers come from the file: saturate instead of overflowing on a damaged pair
    source.seek(SeekFrom::Start(data_addr.saturating_add(offset)))?;
    let mut r = BinaryReader::new(&mut *source);
    let len = r.block_len(u64::from(count), PEAK_BYTES)?;
    let bytes = r.read_bytes(len)?;
    Ok(bytes
        .chunks_exact(PEAK_BYTES as usize)
        .map(|c| {
            let a = u32::from_le_bytes([c[0], c[1], c[2], c[3]]);
            let whole = u16::from_le_bytes([c[4], c[5]]);
            let frac = u16::from_le_bytes([c[6], c[7]]);
            Peak {
                mz: f64::from(whole) + f64::from(frac) / 65536.0,
                abundance: ((a >> 8) as f64 * scale(packet_type, c[0])) as f32,
            }
        })
        .collect())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    fn peak(mz_whole: u16, mz_frac: u16, intensity: u32) -> Vec<u8> {
        peak_exp(mz_whole, mz_frac, intensity, 0)
    }

    fn peak_exp(mz_whole: u16, mz_frac: u16, mantissa: u32, exponent: u32) -> Vec<u8> {
        let mut b = ((mantissa << 8) | exponent).to_le_bytes().to_vec();
        b.extend(mz_whole.to_le_bytes());
        b.extend(mz_frac.to_le_bytes());
        b
    }

    #[test]
    fn a_peak_is_an_intensity_in_the_upper_bytes_and_a_fixed_point_mz() {
        let mut data = vec![0u8; 5];
        data.extend(peak(454, 19804, 464_205));
        data.extend(peak(1000, 0, 3));
        let peaks = read_fixed_point_peaks(&mut Cursor::new(data), 2, 3, 2, 15).unwrap();
        assert_eq!(peaks.len(), 2);
        assert_eq!(peaks[0].mz, 454.302_185_058_593_75);
        assert_eq!(peaks[0].abundance, 464_205.0);
        assert_eq!((peaks[1].mz, peaks[1].abundance), (1000.0, 3.0));
    }

    #[test]
    fn the_lowest_byte_is_a_base_8_exponent_of_the_intensity() {
        let mut data = peak_exp(300, 0, 2_156_938, 1);
        data.extend(peak_exp(301, 0, 5, 2));
        let peaks = read_fixed_point_peaks(&mut Cursor::new(data), 0, 0, 2, 15).unwrap();
        assert_eq!(peaks[0].abundance, 17_255_504.0);
        assert_eq!(peaks[1].abundance, 320.0);
    }

    #[test]
    fn the_other_bits_of_the_lowest_byte_are_flags() {
        let read = |low, kind| {
            let data = peak_exp(300, 0, 1000, low);
            read_fixed_point_peaks(&mut Cursor::new(data), 0, 0, 1, kind).unwrap()[0].abundance
        };
        // an ITQ marks peaks with 0x20 and 0x40
        assert_eq!(
            (read(0x60, 15), read(0x41, 15), read(0x42, 15)),
            (1000.0, 8000.0, 64_000.0)
        );
        // a DSQ marks them with 2 to 16, and scales with the top bit
        assert_eq!((read(2, 1), read(20, 1), read(0x82, 1)), (1000.0, 1000.0, 256_000.0));
    }

    fn index(rows: &[(u32, u32, u64)]) -> Vec<ScanIndexEntry> {
        rows.iter()
            .map(|&(packet_type, data_size, offset)| ScanIndexEntry {
                index: 0,
                scan_event: 0,
                scan_segment: 0,
                packet_type,
                data_size,
                start_time: 0.0,
                total_current: 0.0,
                base_intensity: 0.0,
                base_mz: 0.0,
                low_mz: 0.0,
                high_mz: 0.0,
                offset,
            })
            .collect()
    }

    #[test]
    fn a_peak_list_is_told_by_its_packet_type_and_by_the_distance_of_its_records() {
        // a scan without peaks takes no room
        assert!(is_peak_list(&index(&[(15, 3, 0), (15, 0, 24), (15, 2, 24)])));
        assert!(is_peak_list(&index(&[(1, 3, 0), (1, 2, 24)])));
        assert!(!is_peak_list(&index(&[(0x12, 3, 0), (0x12, 2, 24)])));
        // one damaged entry in five
        assert!(is_peak_list(&index(&[
            (15, 1, 0),
            (15, 1, 8),
            (15, 1, 999),
            (15, 1, 24),
            (15, 1, 32),
            (15, 1, 40)
        ])));
        assert!(!is_peak_list(&index(&[(15, 3, 0), (15, 2, 40)])));
        assert!(!is_peak_list(&[]));
    }

    /// The mark of a measured point: a test value with it is a point without.
    const MARK: u32 = 0x8000_0000;

    /// A profile record at byte 10 of the data: a zero, the points, the two segment records; and its index row.
    fn steps(points: &[u32], start: u32) -> (Vec<u8>, ScanIndexEntry) {
        let mut b = vec![7u8; 10];
        b.extend([0u8; 4]);
        b.extend(points.iter().flat_map(|p| (p ^ MARK).to_le_bytes()));
        let offset = b.len() as u64;
        b.extend(start.to_le_bytes());
        b.extend([150.0f32.to_le_bytes(), 151.0f32.to_le_bytes()].concat());
        b.extend(0.25f64.to_le_bytes());
        b.extend((4 * points.len() as u32 + 4).to_le_bytes());
        b.extend([0xff; 16]);
        (b, index(&[(PROFILE, 2, offset)]).remove(0))
    }

    fn read_steps(data: &[u8], e: &ScanIndexEntry) -> Result<(Vec<f64>, Vec<f32>)> {
        let (mut mz, mut int) = (Vec::new(), Vec::new());
        read_step_profile_into(&mut Cursor::new(data), 0, e, &mut mz, &mut int)?;
        Ok((mz, int))
    }

    #[test]
    fn a_profile_has_its_points_before_the_place_of_the_index() {
        let (data, e) = steps(&[0, 30, 500, MARK | 2, 0], 10);
        let (mz, int) = read_steps(&data, &e).unwrap();
        assert_eq!(mz, [150.0, 150.25, 150.5, 151.0]);
        assert_eq!(int, [0.0, 30.0, 500.0, 0.0]);
        assert_eq!(bytes_after(&e), 40);
        // no points at all
        let (data, e) = steps(&[], 10);
        assert!(read_steps(&data, &e).unwrap().0.is_empty());
    }

    #[test]
    fn a_profile_of_another_layout_is_an_error() {
        let (data, mut e) = steps(&[1, 2, 3], 11);
        assert!(read_steps(&data, &e).is_err(), "starts elsewhere");
        let (mut data, sound) = steps(&[1, 2, 3], 10);
        let at = sound.offset as usize;
        e.data_size = 3;
        assert!(read_steps(&data, &e).is_err(), "more segments");
        assert!(read_steps(&data[..at + 20], &sound).is_err(), "cut");
        let mut far = sound.clone();
        far.offset = u64::MAX;
        assert!(read_steps(&data, &far).is_err(), "past the end");
        data[at + 20..at + 24].copy_from_slice(&u32::MAX.to_le_bytes());
        assert!(read_steps(&data, &sound).is_err(), "more points than bytes");
        let (mut data, sound) = steps(&[1, 2, 3], 10);
        data[at + 12..at + 20].copy_from_slice(&f64::NAN.to_le_bytes());
        assert!(read_steps(&data, &sound).is_err(), "no step");
    }

    #[test]
    fn profiles_and_peak_lists_of_one_run_are_told_together() {
        // points of 100 bytes before each profile's place
        let mixed = [(PROFILE, 2, 100), (15, 3, 140), (15, 0, 164), (PROFILE, 2, 264)];
        assert!(is_peak_list(&index(&mixed)));
        assert!(!is_peak_list(&index(&[(PROFILE, 2, 100), (PROFILE, 2, 90)])));
    }

    #[test]
    fn a_record_the_file_cannot_hold_is_an_error_not_an_allocation() {
        let data = peak(100, 0, 1);
        assert!(read_fixed_point_peaks(&mut Cursor::new(data.clone()), 0, 0, 3, 15).is_err());
        assert!(read_fixed_point_peaks(&mut Cursor::new(data), 0, 0, u32::MAX, 15).is_err());
        assert!(read_fixed_point_peaks(&mut Cursor::new(Vec::new()), u64::MAX, u64::MAX, 1, 15).is_err());
    }
}
