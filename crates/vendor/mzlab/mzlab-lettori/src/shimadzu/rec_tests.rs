use super::*;

#[test]
fn gc_and_lc_records() {
    let mut r = vec![0u8; 32];
    r[20..22].copy_from_slice(&2u16.to_le_bytes());
    r[22..24].copy_from_slice(&2u16.to_le_bytes());
    for (mz, y) in [(2000u16, 7u16), (2100, 9)] {
        r.extend_from_slice(&mz.to_le_bytes());
        r.extend_from_slice(&y.to_le_bytes());
    }
    let f = gc_shape(&r, 20).expect("gc record");
    assert_eq!((f.w, f.npk, f.mrm), (2, 2, false));
    assert_eq!(point(&r, &f, 1), (2100, None, 9));
    assert!(gc_shape(&r[..r.len() - 1], 20).is_none());
    assert_eq!(offset(&[1, 0, 0, 0, 5, 0, 0, 0], 2), Some(vec![1, 5]));
    assert_eq!(offset(&[0; 7], 2), None);
    // the same two records walked with no index; a tail that is not whole ends the walk
    let mut raw = r.clone();
    raw.extend_from_slice(&r);
    assert_eq!(
        rebuild(&raw, true, 5),
        vec![0, r.len() as u64, raw.len() as u64]
    );
    assert_eq!(
        rebuild(&raw[..raw.len() - 1], true, 5),
        vec![0, r.len() as u64]
    );
    assert_eq!(rebuild(&raw, true, 1), vec![0, r.len() as u64]);
    assert_eq!(rebuild(&[0xFF; 100], true, 5), vec![0]);
}

/// A record of `Mass Raw Data` with the flags, the width code and the body given.
fn lc(flags: u8, code: u16, npk: u16, body: &[u8]) -> Vec<u8> {
    let mut r = vec![0u8; 64];
    r[44] = flags;
    r[52..54].copy_from_slice(&code.to_le_bytes());
    r[54..56].copy_from_slice(&npk.to_le_bytes());
    r.extend_from_slice(body);
    r
}

#[test]
fn the_width_code_1_is_an_intensity_of_4_bytes_whose_top_bit_is_a_mark() {
    let mut body = Vec::new();
    for (mz, y) in [(3000u16, 0x8000_0000 | 20_000_000u32), (3100, 5)] {
        body.extend_from_slice(&mz.to_le_bytes());
        body.extend_from_slice(&y.to_le_bytes());
    }
    let r = lc(0x41, 1, 2, &body);
    let f = lc_shape(&r).expect("a record of 4-byte intensities");
    assert_eq!(point(&r, &f, 0), (3000, None, 20_000_000));
    assert_eq!(point(&r, &f, 1), (3100, None, 5));
    // the walk with no index steps over it by its own length
    let twice = [r.clone(), r.clone()].concat();
    assert_eq!(
        rebuild(&twice, false, 3),
        vec![0, r.len() as u64, 2 * r.len() as u64]
    );
}

#[test]
fn the_flags_of_a_single_quadrupole_record_say_polarity_and_profile() {
    for (flags, pol) in [(0x41u8, 1), (0x45, -1), (0x51, 1), (0x55, -1), (0, 0)] {
        assert_eq!(lc_polarity(&lc(flags, 2, 0, &[])), pol, "{flags:#x}");
    }
    let mut p = lc(0x51, 0, 0, &[0u8; 40]);
    assert!(!is_profile(&p));
    p[60..64].copy_from_slice(&40u32.to_le_bytes()); // the number of bytes: not this layout
    assert!(!is_profile(&p));
    p[60..64].copy_from_slice(&20u32.to_le_bytes());
    assert!(is_profile(&p));
    // the walk with no index steps over a profile scan
    let twice = [p.clone(), p.clone()].concat();
    assert_eq!(rebuild(&twice, false, 3), vec![0, 104, 208]);
    p[44] = 0x41;
    assert!(!is_profile(&p));
}

/// A count above 2^24 that an `f32` holds is not kept as `f64`: the site would write that scan with other bytes.
#[test]
fn only_a_count_an_f32_cannot_hold_is_kept_wide() {
    let even = [5, (1 << 24) + 2];
    assert_eq!(crate::shimadzu::wide(even.into_iter()), None);
    let odd = [5, (1 << 24) + 1];
    assert_eq!(
        crate::shimadzu::wide(odd.into_iter()),
        Some(vec![5.0, 16_777_217.0])
    );
}
