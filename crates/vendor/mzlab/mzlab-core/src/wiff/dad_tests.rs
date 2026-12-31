//! The DAD trace at one wavelength (no band: the channel nearest to it within half a step, the lower one of two equally near) and the TDC bin to m/z conversion.
#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation
)]
use super::super::tof_tokens::count_tof_block;
use super::*;

fn dad(wl: &[f64], step: f64) -> DadData {
    // one row, every channel holds its own wavelength so the trace says which channel was taken
    DadData {
        time_min: vec![0.0],
        twc_mau: vec![0.0],
        wavelengths_nm: wl.to_vec(),
        wl_start_nm: wl[0],
        wl_stop_nm: wl[wl.len() - 1],
        wl_step_nm: step,
        duration_min: 1.0,
        matrix_mau: wl.iter().map(|&w| w as f32).collect(),
    }
}

#[test]
fn no_band_takes_the_nearest_channel_within_half_a_step() {
    let d = dad(&[253.0, 255.0, 257.0], 2.0);
    // 254 is as near to 253 as to 255: the lower one
    assert_eq!(dad_wl_chrom(&d, 254.0, None, 0).unwrap().intensity, [253.0]);
    // 254.6 is nearer to 255 although 253 also lies within a step
    assert_eq!(dad_wl_chrom(&d, 254.6, None, 0).unwrap().intensity, [255.0]);
    // 256.1 is within half a step of 255 and of 257: 257 is nearer
    assert_eq!(dad_wl_chrom(&d, 256.1, None, 0).unwrap().intensity, [257.0]);
    assert!(dad_wl_chrom(&d, 259.5, None, 0).is_none());
    // the order of the channels does not change the tie
    let r = dad(&[257.0, 255.0, 253.0], 2.0);
    assert_eq!(dad_wl_chrom(&r, 254.0, None, 0).unwrap().intensity, [253.0]);
}

#[test]
fn a_band_averages_the_channels_inside_it() {
    let d = dad(&[253.0, 255.0, 257.0], 2.0);
    let c = dad_wl_chrom(&d, 255.0, Some(4.0), 0).unwrap();
    assert_eq!(c.intensity, [255.0]);
    let c = dad_wl_chrom(&d, 254.0, Some(2.0), 0).unwrap();
    assert_eq!(c.intensity, [254.0]);
}

#[test]
fn a_bin_before_t0_has_no_mz() {
    let t = TofSampleData {
        tdc_bin_time_ns: 0.5,
        initial_a: 2.0,
        initial_t0: 10.0,
        scan_calibration: Vec::new(),
        itc: Vec::new(),
        tdc_statistics_count: 0,
    };
    assert_eq!(t.bin_to_mz(0, 0), 0.0);
    assert_eq!(t.bin_to_mz(0, 20), 0.0);
    // (30 * 0.5 - 10) * 2 = 10: 100
    assert_eq!(t.bin_to_mz(0, 30), 100.0);
    let mz: Vec<f64> = (0..100).map(|b| t.bin_to_mz(0, b)).collect();
    assert!(mz.windows(2).all(|w| w[0] <= w[1]), "monotone");
}

#[test]
fn a_run_with_no_row_per_scan_reads_every_scan_with_its_one_calibration() {
    let mut t = TofSampleData {
        tdc_bin_time_ns: 0.5,
        initial_a: 2.0,
        initial_t0: 10.0,
        scan_calibration: Vec::new(),
        itc: Vec::new(),
        tdc_statistics_count: 0,
    };
    assert_eq!(t.calibration_of(0), Some((2.0, 10.0)));
    assert_eq!(t.calibration_of(7000), Some((2.0, 10.0)));
    // with rows the calibration of the run never stands in for a scan that has none of its own
    t.scan_calibration = vec![(3.0, 11.0, 0), (f64::NAN, 11.0, 0), (0.0, 11.0, 0)];
    assert_eq!(t.calibration_of(0), Some((3.0, 11.0)));
    assert_eq!([1, 2, 3].map(|i| t.calibration_of(i)), [None; 3]);
    t.scan_calibration.clear();
    t.initial_a = 0.0;
    assert_eq!(t.calibration_of(0), None);
}

#[test]
fn a_row_count_that_wraps_a_32_bit_length_does_not_fit() {
    // 32 + 8 * (2^29 + 1) is 40 in 32-bit arithmetic: the site would pass a check of 40 bytes that the app fails, then loop 2^29 times
    let n = (1usize << 29) + 1;
    assert!(span(32, 8, n).is_none_or(|v| v as u64 == 32 + 8 * n as u64));
    assert_eq!(span(32, 8, 3), Some(56));
    assert_eq!(span(0, 8, usize::MAX), None);
}

#[test]
fn every_tdc_token_moves_the_bin_and_keeps_its_count() {
    // header: marker, first bin 0, one byte the reader skips; then each token kind once
    let mut b = vec![0xff, 0xff, 0xff, 0xff, 0, 0, 0, 0, 0];
    b.push(0x01); // count 1 at point 0
    b.extend([0xfc, 3]); // skip 3 empty bins
    b.push(0x02); // count 2 at point 4
    b.extend([0xfd, 0x10, 0x00]); // skip 16 bins
    b.push(0x7e);
    b.extend(70_000u32.to_le_bytes()); // count 70 000 at point 21
    b.push(0x7d);
    b.extend(300u16.to_le_bytes()); // count 300 at point 22
    b.push(0xfe);
    b.extend(1u32.to_le_bytes()); // skip 1 bin
    b.extend([0x83, 0x03]); // skip 3 bins, count 3 at point 27
    b.push(0xff);
    // the point k of the block (empty bins counted) is at first_bin + step * (k + 1): k = 0, 4, 21, 22, 27
    assert_eq!(
        decode_tof_block(&b, 4).unwrap(),
        vec![(4, 1), (20, 2), (88, 70_000), (92, 300), (112, 3)]
    );
    assert_eq!(
        decode_tof_block(&b, 6).unwrap(),
        vec![(6, 1), (30, 2), (132, 70_000), (138, 300), (168, 3)]
    );
    assert_eq!(count_tof_block(&b, false, 1).unwrap(), 5);
    // a token outside the table and a count cut by the end of the block are errors
    assert!(decode_tof_block(&[0xff, 0xff, 0xff, 0xff, 0, 0, 0, 0, 0, 0x80], 4).is_err());
    assert!(decode_tof_block(&[0xff, 0xff, 0xff, 0xff, 0, 0, 0, 0, 0, 0x7e, 1], 4).is_err());
    assert!(count_tof_block(&[0xff, 0xff, 0xff, 0xff, 0, 0, 0, 0, 0, 0x80], false, 1).is_err());
    assert!(count_tof_block(&[0xff, 0xff, 0xff, 0xff, 0, 0, 0, 0, 0, 0x7e, 1], false, 1).is_err());
}

#[test]
fn a_block_whose_first_bins_are_a_run_has_its_first_token_at_byte_8() {
    let block = |tokens: &[u8]| {
        let mut b = vec![0xff, 0xff, 0xff, 0xff, 40, 0, 0, 0];
        b.extend_from_slice(tokens);
        b
    };
    // a run of 0x0181 empty bins: from byte 9 its bytes would be a run of one bin and a count of 1
    let long = block(&[0xfd, 0x81, 0x01, 0x05, 0x82, 0x06, 0xff, 0xff]);
    assert_eq!(
        decode_tof_block(&long, 10).unwrap(),
        vec![(40 + 10 * 385, 5), (40 + 10 * 388, 6)]
    );
    assert_eq!(count_tof_block(&long, false, 1).unwrap(), 2);
    // the second byte of a run is no token: 0x7e would take the next four bytes for one count of billions
    let short = block(&[0xfd, 0x7e, 0x00, 0x02, 0x03, 0x84, 0x04, 0xff]);
    assert_eq!(
        decode_tof_block(&short, 1).unwrap(),
        vec![(40 + 126, 2), (40 + 127, 3), (40 + 132, 4)]
    );
    // a run in one byte, a count at the first bin, and no ion at all
    assert_eq!(
        decode_tof_block(&block(&[0x83, 0x07, 0xff]), 1).unwrap(),
        vec![(43, 7)]
    );
    assert_eq!(
        decode_tof_block(&block(&[0x07, 0xff]), 1).unwrap(),
        vec![(40, 7)]
    );
    assert!(decode_tof_block(&block(&[0xff, 0xff]), 1)
        .unwrap()
        .is_empty());
}

#[test]
fn an_old_tdc_block_is_counted_as_it_is_decoded() {
    // no marker and no first bin; zeros fill the last bytes
    let b = [0x01, 0xfc, 3, 0x02, 0x83, 0x03, 0, 0];
    assert_eq!(
        decode_old_tof_block(&b, 1).unwrap(),
        vec![(1, 1), (5, 2), (9, 3)]
    );
    assert_eq!(count_tof_block(&b, true, 1).unwrap(), 3);
    // bytes after the filling are an error for both
    let bad = [0x01, 0, 0x02];
    assert!(decode_old_tof_block(&bad, 1).is_err() && count_tof_block(&bad, true, 1).is_err());
}

/// The tokens count ticks: a bin two ticks wide leaves one empty between two points, and does not stretch the time.
#[test]
fn an_old_tdc_block_with_a_wide_bin_counts_ticks() {
    let b = [0x81, 0x07, 0x81, 0x05, 0x83, 0x02, 0, 0];
    assert_eq!(
        decode_old_tof_block(&b, 2).unwrap(),
        vec![(2, 7), (4, 5), (8, 2)]
    );
    assert_eq!(count_tof_block(&b, true, 2).unwrap(), 3);
    // points between the bins: a layout never seen, refused by both
    assert!(decode_old_tof_block(&b, 4).is_err() && count_tof_block(&b, true, 4).is_err());
}

#[test]
fn fractional_wavelengths_get_distinct_ids() {
    let d = dad(&[253.0, 255.0, 257.0], 2.0);
    let id = |nm| dad_wl_chrom(&d, nm, Some(4.0), 0).unwrap().id;
    assert_ne!(id(254.1), id(254.4));
    assert_eq!(id(254.1), "DAD 254.1 nm");
    // an integer wavelength keeps its id
    assert_eq!(id(254.0), "DAD 254 nm");
}

#[test]
fn the_charge_is_the_one_of_the_ion_the_slot_names() {
    let slot = |mz: f64, n: u32| [&mz.to_le_bytes()[..], &n.to_le_bytes(), &[0; 20]].concat();
    let ion = |n: u32, mz: f64, z: u16| {
        let head = [&n.to_le_bytes()[..], &mz.to_le_bytes(), &[0; 4]].concat();
        [&head[..], &z.to_le_bytes(), &[0; 58]].concat()
    };
    let mass = 410.123456789_f64;
    let rounded = f64::from(mass as f32);
    let candidates = [vec![0; 32], ion(1, mass, 2), ion(3, mass, 4)].concat();
    assert_eq!(candidate_charge(&slot(mass, 1), 0, &candidates), Some(2));
    assert_eq!(candidate_charge(&slot(rounded, 1), 0, &candidates), Some(2));
    // A different double that rounds to the same float is not a stored float.
    assert_eq!(
        candidate_charge(&slot(rounded + 1e-9, 1), 0, &candidates),
        None
    );
    assert_eq!(candidate_charge(&slot(rounded, 2), 0, &candidates), None);
    let ex = [vec![0; 32], ion(1, 300.5, 0), ion(2, 410.25, 3)].concat();
    assert_eq!(candidate_charge(&slot(410.25, 2), 0, &ex), Some(3));
    // not known, a slot that took no ion, one past the list, another m/z, a list cut short
    assert_eq!(candidate_charge(&slot(300.5, 1), 0, &ex), None);
    assert_eq!(candidate_charge(&slot(0.0, 0), 0, &ex), None);
    assert_eq!(candidate_charge(&slot(410.25, u32::MAX), 0, &ex), None);
    assert_eq!(candidate_charge(&slot(300.5, 2), 0, &ex), None);
    assert_eq!(candidate_charge(&slot(410.25, 2), 0, &ex[..120]), None);
}
