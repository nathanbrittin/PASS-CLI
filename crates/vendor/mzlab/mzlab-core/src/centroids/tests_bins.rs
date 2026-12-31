//! Scans that keep one point per bin of a time-of-flight detector: the bin is found and the points of a peak are read as one. Invented ions and numbers.

use super::super::joined;
use super::super::tests_index::index_of;
use super::bin_of;
use crate::idxread::{Index, ReadAt};
use crate::mzml::Spectrum;
use crate::mzmlwrite::{Header, MzmlWriter};

const BIN: f64 = 1.6e-4;
const SCANS: usize = 30;
/// The points of a peak: one per bin, the third is the top.
const SHAPE: [f32; 5] = [0.06, 0.34, 1.0, 0.32, 0.06];
const SHAPE_SUM: f64 = 1.78;

/// The m/z of bin `j`: the square root of the m/z goes up by half of `BIN` each time.
fn mz_of(j: usize) -> f64 {
    let r = j as f64 * BIN / 2.0;
    r * r
}

/// The top bin and the height of the ions of every scan: 80 ions, the last one with a neighbour `beside` bins after it.
fn ions(beside: usize) -> Vec<(usize, f32)> {
    let mut v: Vec<_> = (0..80)
        .map(|k| (180_000 + 1777 * k, 100.0 * (1 + k % 7) as f32))
        .collect();
    v.push((v[79].0 + beside, 450.0));
    v
}

fn file(shape: &[f32], beside: usize) -> Index<Vec<u8>> {
    let mut w = MzmlWriter::new(Vec::new(), &Header::default()).unwrap();
    w.open_spectra(SCANS).unwrap();
    for t in 0..SCANS {
        let mut points: Vec<(usize, f32)> = Vec::new();
        for (top, h) in ions(beside) {
            // each scan sees the peaks a little lower or higher
            let h = h * (1.0 + 0.1 * (t % 3) as f32);
            points.extend(shape.iter().enumerate().map(|(i, s)| (top + i, s * h)));
        }
        points.sort_by_key(|p| p.0);
        let s = Spectrum {
            index: t,
            id: format!("scan={}", t + 1),
            level: 1,
            rt: t as f64 * 0.02,
            polarity: 1,
            filter: "TOFMS + ms".into(),
            mz: points.iter().map(|p| mz_of(p.0)).collect(),
            intensity: points.iter().map(|p| p.1).collect(),
            ..Default::default()
        };
        w.spectrum(&s).unwrap();
    }
    w.close_spectra().unwrap();
    index_of(&w.finish().unwrap())
}

/// The peaks of the MS1 section, read `step` points at a time.
fn peaks<R: ReadAt>(ix: &mut Index<R>, step: u64) -> Vec<(usize, f64, f64)> {
    let si = ix.section_of(1, Some(1)).unwrap();
    let n = ix.sections[si].n_peaks;
    let mut out = Vec::new();
    for a in (0..n).step_by(step as usize) {
        ix.each_peak(si, a, a + step, |p, mz, y| out.push((p, mz, y)))
            .unwrap();
    }
    out
}

#[test]
fn the_points_of_a_peak_are_read_as_one_with_their_sum() {
    let mut ix = file(&SHAPE, 40);
    assert!(ix.hr1());
    let bin = bin_of(&mut ix).unwrap();
    assert!((bin / BIN - 1.0).abs() < 0.01, "{bin}");
    let points = peaks(&mut ix, 1 << 20);
    assert_eq!(points.len(), SCANS * 81 * SHAPE.len());

    let mut own = joined(&mut ix, bin).unwrap();
    assert_eq!(bin_of(&mut own), None);
    let joined = peaks(&mut own, 1 << 20);
    assert_eq!(joined.len(), SCANS * 81);
    assert!(joined.windows(2).all(|w| w[0].1 <= w[1].1));
    for (k, (top, h)) in ions(40).into_iter().enumerate() {
        // the peaks come in order of m/z, so those of one ion are side by side
        let mut mine = joined[k * SCANS..(k + 1) * SCANS].to_vec();
        mine.sort_by_key(|p| p.0);
        for (t, (pos, mz, y)) in mine.into_iter().enumerate() {
            let sum = SHAPE_SUM * f64::from(h) * (1.0 + 0.1 * (t % 3) as f64);
            assert_eq!(pos, t);
            assert!((y / sum - 1.0).abs() < 1e-5, "{k} {t}: {y} {sum}");
            assert!((mz - mz_of(top + 2)).abs() < 0.1 * bin * mz.sqrt());
        }
    }

    drop(own);
    // the file itself is as it was
    assert_eq!(peaks(&mut ix, 1 << 20), points);
}

#[test]
fn ranges_side_by_side_give_each_peak_once() {
    let mut ix = file(&SHAPE, 6);
    let bin = bin_of(&mut ix).unwrap();
    let mut ix = joined(&mut ix, bin).unwrap();
    let whole = peaks(&mut ix, 1 << 20);
    for step in [1, 7, 150, 4096] {
        assert_eq!(peaks(&mut ix, step), whole, "{step}");
    }
}

#[test]
fn two_ions_a_few_bins_apart_stay_two() {
    let mut ix = file(&SHAPE, 6);
    let bin = bin_of(&mut ix).unwrap();
    let mut ix = joined(&mut ix, bin).unwrap();
    assert_eq!(peaks(&mut ix, 1 << 20).len(), SCANS * 81);
}

/// The search finds the peaks by their own m/z, not by that of the points they are made of.
#[test]
fn a_window_holds_the_peaks_with_their_mz_in_it() {
    let mut ix = file(&SHAPE, 40);
    let bin = bin_of(&mut ix).unwrap();
    let mut ix = joined(&mut ix, bin).unwrap();
    let si = ix.section_of(1, Some(1)).unwrap();
    let (top, h) = ions(40)[5];
    let half = 0.3 * bin * mz_of(top + 2).sqrt();
    let a = ix.search(si, mz_of(top + 2) - half, false).unwrap();
    let b = ix.search(si, mz_of(top + 2) + half, true).unwrap();
    assert_eq!((b - a) as usize, SCANS);
    let highest = ix.max_window(si, a, b).unwrap();
    assert_eq!(highest, ix.sum_window(si, a, b).unwrap());
    assert!((highest[0] / (SHAPE_SUM * f64::from(h)) - 1.0).abs() < 1e-5);
    // only the scans asked for
    let mut lut = vec![u32::MAX; SCANS];
    lut[4] = 0;
    let mut n = 0;
    ix.each_peak_for(si, &lut, |k, _, _| {
        assert_eq!(k, 0);
        n += 1;
    })
    .unwrap();
    assert_eq!(n, 81);
}

#[test]
fn a_peak_list_has_no_bin() {
    assert_eq!(bin_of(&mut file(&[1.0], 40)), None);
}
