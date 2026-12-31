use super::super::lccal::{Calibration, Miss, MASS_CAL_HEAD};
use super::super::lcprofile::{lzf, run_length, unpack};

/// The points a QqQ profile block gives: its axis, with the runs of zeros cut.
fn linear_points(
    raw: &[u8],
    n: usize,
    max_x: Option<f64>,
    step: Option<f64>,
) -> (Vec<f64>, Vec<f64>) {
    let (x, y) = super::linear_axis(raw, n, max_x, step);
    super::trim_zeros(&x, &y)
}

#[test]
fn run_length_skips_and_changes_width() {
    // header 4 bytes, −first = −2 (points 0 and 1 skipped), then width 4: 7; −(1<<2|1)−1: skip 1, width 2: 300
    let mut s = vec![0u8; 4];
    s.extend((-2i32).to_le_bytes());
    s.extend(7i32.to_le_bytes());
    s.extend((!(1i32 << 2 | 1)).to_le_bytes());
    s.extend(300i16.to_le_bytes());
    let y = run_length(&s, 6).unwrap();
    assert_eq!(y, vec![0, 0, 7, 0, 300, 0]);
}

#[test]
fn lzf_literal_and_back_reference() {
    // literal run of 3 bytes, then a back reference of length 4 at distance 3
    let s = [2u8, 1, 2, 3, 2 << 5, 2];
    assert_eq!(lzf(&s, 7).unwrap(), vec![1, 2, 3, 1, 2, 3, 1]);
    assert!(lzf(&s, 9).is_err());
}

/// The raw DEFLATE stream of `s`.
fn deflated(s: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(s.len() + 64);
    flate2::Compress::new(flate2::Compression::default(), false)
        .compress_vec(s, &mut out, flate2::FlushCompress::Finish)
        .unwrap();
    out
}

#[test]
fn a_profile_block_may_be_a_deflate_stream() {
    let noise = |n: i32| -> Vec<u8> {
        (0..n)
            .flat_map(|i| (i.wrapping_mul(1_103_515_245) >> 16).to_le_bytes())
            .collect()
    };
    // lengths that leave the end of the stream on either side of the last byte
    for n in 1..60 {
        let plain = noise(n * 37);
        assert_eq!(
            unpack(&deflated(&plain), plain.len()).unwrap(),
            plain,
            "{n}"
        );
    }
    let plain = noise(400);
    let s = deflated(&plain);
    // a block cut short, and one that holds more or fewer bytes than it declares
    assert!(unpack(&s[..s.len() - 4], plain.len()).is_err());
    assert!(unpack(&s, plain.len() - 4).is_err());
    assert!(unpack(&s, plain.len() + 4).is_err());
    // an LZF stream is still read as one
    assert_eq!(unpack(&[2, 5, 6, 7], 3).unwrap(), vec![5, 6, 7]);
}

fn mz(c: &Calibration, id: Option<i32>, i: Option<usize>, own: bool, t: f64) -> Result<f64, Miss> {
    Ok(c.law(id, i, own)?.mz(&[t]).unwrap()[0])
}

#[test]
fn the_powers_of_the_calibration_have_the_bits_of_powi() {
    let xml = |flags: u32| {
        let values: String = (0..flags.count_ones())
            .map(|k| {
                format!(
                    "<Value Number=\"{}\">{}</Value>",
                    k + 3,
                    1.0 / f64::from(k + 3)
                )
            })
            .collect();
        format!("<DefaultCalibration DefaultCalibrationID=\"1\"><Step Number=\"1\"><CalibrationFormula>Polynomial</CalibrationFormula><ValueUseFlags>{flags}</ValueUseFlags><Values><Value Number=\"1\">0</Value><Value Number=\"2\">9</Value>{values}</Values></Step></DefaultCalibration>")
    };
    for flags in [0b1011_1111u32, 0x8001_4005, u32::MAX] {
        let c = Calibration::parse(None, Some(xml(flags).as_bytes()));
        let times: Vec<f64> = (0..400).map(|k| 0.013 + f64::from(k) * 0.021).collect();
        let got = c.law(None, None, false).unwrap().mz(&times).unwrap();
        for (t, mz) in times.iter().zip(got) {
            let powers = (0..32).filter(|p| flags >> p & 1 == 1).zip(3..);
            let sum: f64 = powers.map(|(p, k)| 1.0 / f64::from(k) * t.powi(p)).sum();
            assert_eq!(mz.to_bits(), (0.0 - sum).to_bits(), "{flags:b} {t}");
        }
    }
}

#[test]
fn calibration_uses_the_scan_coefficients_and_never_others() {
    let xml = "<DefaultCalibration DefaultCalibrationID=\"1\"><Step Number=\"1\"><CalibrationFormula>Traditional</CalibrationFormula><ValueUseFlags>0</ValueUseFlags><Values><Value Number=\"1\">0.5</Value><Value Number=\"2\">2</Value></Values></Step><Step Number=\"2\"><CalibrationFormula>Polynomial</CalibrationFormula><ValueUseFlags>1</ValueUseFlags><Values><Value Number=\"1\">0</Value><Value Number=\"2\">100</Value><Value Number=\"3\">3</Value></Values></Step></DefaultCalibration>";
    // a scan without its own coefficients (MassCalOffset 0): the default, (0.5·(10−2))² − 3·10⁰ = 16 − 3
    let c = Calibration::parse(None, Some(xml.as_bytes()));
    assert_eq!(mz(&c, Some(1), None, false, 10.0), Ok(13.0));
    assert_eq!(mz(&c, None, None, false, 10.0), Ok(13.0));
    // one that has them and no MSMassCal.bin, or names a calibration that is not there: no m/z
    assert_eq!(mz(&c, Some(1), Some(0), true, 10.0), Err(Miss::NoRecord));
    assert_eq!(mz(&c, Some(2), None, false, 10.0), Err(Miss::NoDefault));
    let mut cal = vec![0u8; MASS_CAL_HEAD];
    cal.extend(10u32.to_le_bytes());
    for v in [1.0f64, 0.0, 0.0, 100.0, 1.0] {
        cal.extend(v.to_le_bytes());
    }
    cal.extend([0u8; 40]);
    // an emptied record (all zeros)
    cal.extend([0u8; 84]);
    let c = Calibration::parse(Some(&cal), Some(xml.as_bytes()));
    assert_eq!(mz(&c, Some(1), Some(0), true, 10.0), Ok(99.0));
    assert_eq!(mz(&c, Some(1), Some(1), true, 10.0), Err(Miss::NoRecord));
    assert_eq!(mz(&c, Some(1), Some(5), true, 10.0), Err(Miss::NoRecord));
}

#[test]
fn a_profile_of_16_million_points_does_not_fit_the_site() {
    use crate::budget::{points_fit, NATIVE_BUDGET_MB, WASM_BUDGET_MB};
    // the largest block the header may claim: 16 + 4 n bytes under 64 MB, a stored stream of 24 bytes
    let n = ((1usize << 26) - 16) / 4;
    let (site, app) = (WASM_BUDGET_MB << 20, NATIVE_BUDGET_MB << 20);
    assert_eq!(
        points_fit(n, super::PROFILE_POINT, site).unwrap_err().key,
        "error.memoryBudget"
    );
    assert!(points_fit(n, super::PROFILE_POINT, app).is_ok());
    // a profile of the size real Q-TOF scans have reads on both
    assert!(points_fit(400_000, super::PROFILE_POINT, site).is_ok());
}

pub(crate) fn visit(q1: f64, polarity: i32, time_min: f64) -> crate::agilent::scan::ScanRec {
    crate::agilent::scan::ScanRec {
        ordinal: 0,
        id: 1,
        method_id: 1,
        segment: 0,
        time_min,
        level: 1,
        scan_type: 256,
        tic: 0.0,
        base_mz: 0.0,
        base_value: 0.0,
        cycle: 1,
        ion_mode: 0,
        polarity,
        fragmentor: 0.0,
        collision_energy: None,
        mz_of_interest: q1,
        format: 3,
        offset: 0,
        bytes: 0,
        uncompressed: None,
        points: 1,
        max_y: 0.0,
        extra: Vec::new(),
    }
}

#[test]
fn a_qqq_profile_runs_on_the_measured_range_and_keeps_one_zero_beside_a_peak() {
    // 11 points, the step stored with a cut mantissa; intensities 0 0 3 0 0 0 0 5 6 0 0
    let mut raw = Vec::new();
    raw.extend(100.0f32.to_le_bytes());
    raw.extend(f32::from_bits(0.1f32.to_bits() & !0xff).to_le_bytes());
    for y in [0i32, 0, 3, 0, 0, 0, 0, 5, 6, 0, 0] {
        raw.extend(y.to_le_bytes());
    }
    let (x, y) = linear_points(&raw, 11, Some(101.0), None);
    assert_eq!(y, [0.0, 3.0, 0.0, 0.0, 5.0, 6.0, 0.0]);
    let at = |i: f64| f64::from((100.0 + i * 0.1) as f32);
    assert_eq!(
        x,
        [
            at(1.0),
            at(2.0),
            at(3.0),
            at(6.0),
            at(7.0),
            at(8.0),
            at(9.0)
        ]
    );
    // no measured range: the sampling period when it is the stored step before the cut, else the stored step
    let (z, _) = linear_points(&raw, 11, None, Some(0.1));
    assert_eq!(z, x);
    for step in [None, Some(0.25), Some(f64::NAN)] {
        let (z, _) = linear_points(&raw, 11, None, step);
        assert!(z[6] < x[6] && (z[6] - 100.9).abs() < 1e-3, "{step:?}");
    }
}

/// A centroid block of 8 bytes per point: every m/z, then every intensity.
fn split_block(mz: [f32; 3], y: [[u8; 4]; 3]) -> Vec<u8> {
    mz.iter()
        .map(|v| v.to_le_bytes())
        .chain(y)
        .flatten()
        .collect()
}

#[test]
fn a_qqq_centroid_block_is_every_mz_then_every_intensity() {
    let mz = [109.25f32, 150.25, 609.5];
    let x = vec![109.25, 150.25, 609.5];
    let ints = split_block(mz, [1630i32, 7, 20].map(i32::to_le_bytes));
    let real = split_block(mz, [1630.5f32, 7.25, 0.0].map(f32::to_le_bytes));
    let (whole, part) = (vec![1630.0, 7.0, 20.0], vec![1630.5, 7.25, 0.0]);
    // the largest intensity of the record says which number the intensities are, whatever the format suggests
    for hint in [true, false] {
        assert_eq!(
            super::split_points(&ints, 3, 1630.0, hint),
            (x.clone(), whole.clone())
        );
        assert_eq!(
            super::split_points(&real, 3, 1630.5, hint),
            (x.clone(), part.clone())
        );
    }
    // a record with no largest intensity: the format decides
    assert_eq!(super::split_points(&ints, 3, 0.0, true), (x.clone(), whole));
    assert_eq!(super::split_points(&real, 3, 0.0, false), (x, part));
}

#[test]
fn a_damaged_qqq_axis_is_not_trimmed_into_an_empty_scan() {
    let mut raw = Vec::new();
    raw.extend(f32::NAN.to_le_bytes());
    raw.extend(1.0f32.to_le_bytes());
    raw.extend([0u8; 12]);
    let (x, _) = super::linear_axis(&raw, 3, None, None);
    assert!(x.iter().any(|v| !v.is_finite()));
}

#[test]
fn a_qqq_profile_block_is_a_profile_but_one_point_keeps_the_q_tof_centroid_reading() {
    use crate::agilent::AgilentD;
    let mut r = visit(0.0, 1, 1.0);
    r.format = 2;
    (r.points, r.bytes) = (5, 8 + 4 * 5);
    assert!(AgilentD::is_linear_profile(&r));
    // 12 bytes is one point of a Q-TOF centroid (f64 flight time, f32 intensity), not a one-point profile
    (r.points, r.bytes) = (1, 12);
    assert!(!AgilentD::is_linear_profile(&r));
    (r.points, r.bytes) = (5, 5 * 12);
    assert!(!AgilentD::is_linear_profile(&r));
}
