//! The resolution read from the peaks and from the detector, on invented scans.
#![allow(clippy::unwrap_used)]
use super::super::read;
use super::*;
use crate::mzmlwrite::{MzmlWriter, Options};

/// Forty bell-shaped peaks, `width` wide at half height, sampled every `step`; `width` 0: pairs of centroids `step` apart.
fn scan(k: usize, width: f64, step: f64) -> Spectrum {
    let (mut mz, mut intensity) = (Vec::new(), Vec::new());
    for p in 0..60 {
        let top = 150.0 + 13.0 * f64::from(p) + 1e-4 * k as f64;
        let side = if width > 0.0 {
            (2.0 * width / step) as i32
        } else {
            1
        };
        for i in -side..=side {
            let d = f64::from(i) * step;
            mz.push(top + d);
            let y = if width > 0.0 {
                (-2.77 * (d / width).powi(2)).exp()
            } else {
                1.0
            };
            intensity.push((1000.0 * y) as f32);
        }
    }
    Spectrum {
        index: k,
        id: format!("scan={}", k + 1),
        level: 1,
        rt: 0.01 * k as f64,
        polarity: 1,
        profile: width > 0.0,
        mz,
        intensity,
        ..Spectrum::default()
    }
}

fn table(components: &[(&str, &str, &str)], width: f64, step: f64) -> Table {
    written(components, width, step, Options::default())
}

fn written(components: &[(&str, &str, &str)], width: f64, step: f64, o: Options) -> Table {
    let components = components
        .iter()
        .map(|(k, a, n)| (k.to_string(), a.to_string(), n.to_string()))
        .collect();
    let h = Header {
        components,
        ..Header::default()
    };
    let mut w = MzmlWriter::with_options(Vec::new(), &h, o).unwrap();
    for k in 0..20 {
        w.spectrum(&scan(k, width, step)).unwrap();
    }
    let mut data = w.finish().unwrap();
    let n = data.len() as u64;
    read(&mut data, n).unwrap()
}

const QUAD: (&str, &str, &str) = ("analyzer", "MS:1000081", "quadrupole");
const TRAP: (&str, &str, &str) = ("analyzer", "MS:1000264", "ion trap");

#[test]
fn sharp_profile_peaks_say_high_resolution_and_unit_ones_do_not() {
    for first in [&[QUAD][..], &[]] {
        let t = table(first, 0.02, 0.004);
        assert!(t.hr1 && t.rows.iter().all(|r| r.an == FROM_DATA));
        // a quadrupole sampled finely has close points too: the width decides
        for step in [0.1, 0.01] {
            assert!(!table(first, 0.6, step).hr1, "{step}");
        }
    }
}

/// A profile scan of a time of flight over a wide range takes more than 1 MB of text.
#[test]
fn a_time_of_flight_of_a_gc_is_high_resolution_at_low_mz() {
    let run = |width: f64, step: f64, cut: bool| {
        let mut w = MzmlWriter::new(Vec::new(), &Header::default()).unwrap();
        for k in 0..20 {
            let mut s = scan(k, width, step);
            // peaks from 45 to 163 in place of 150 to 917
            for (i, m) in s.mz.iter_mut().enumerate() {
                let p = (i / (s.intensity.len() / 60)) as f64;
                *m -= 105.0 + 11.0 * p;
            }
            if cut {
                // two peaks of three lose their left side, as in an export of the tallest points
                let n = s.intensity.len() / 60;
                let keep = |i: usize| (i / n).is_multiple_of(3) || i % n >= n / 2;
                let mut i = 0;
                s.mz.retain(|_| (keep(i), i += 1).0);
                i = 0;
                s.intensity.retain(|_| (keep(i), i += 1).0);
            }
            w.spectrum(&s).unwrap();
        }
        let mut data = w.finish().unwrap();
        let n = data.len() as u64;
        read(&mut data, n).unwrap().hr1
    };
    assert!(run(0.045, 0.009, false));
    assert!(run(0.045, 0.009, true));
    assert!(!run(0.3, 0.05, false));
    assert!(!run(0.3, 0.05, true));
}

#[test]
fn the_scans_of_a_run_with_large_ones_are_looked_at() {
    let plain = Options {
        livello: 0,
        ..Options::default()
    };
    let t = written(&[], 0.02, 0.000_07, plain);
    assert!(t.rows.iter().all(|r| r.end - r.start > 1 << 20));
    assert!(t.hr1 && t.rows.iter().all(|r| r.an == FROM_DATA));
}

#[test]
fn a_lone_quadrupole_is_looked_at_and_a_sharper_name_is_not() {
    assert!(table(&[QUAD], 0.0, 0.012).hr1);
    let low = table(&[QUAD], 0.0, 0.4);
    assert!(!low.hr1 && low.rows.iter().all(|r| r.an == "SQMS"));
    assert!(!table(&[TRAP], 0.0, 0.012).hr1);
    assert!(!table(&[QUAD, QUAD, QUAD], 0.0, 0.012).hr1);
}

/// msconvert writes the first analyzer of a Q-Orbitrap in an mzXML, and its detector.
#[test]
fn an_image_current_detector_names_the_analyzer() {
    let detector = ("detector", "MS:1000624", IMAGE_CURRENT);
    let t = table(&[QUAD, detector], 0.0, 0.4);
    assert!(t.hr1 && t.rows.iter().all(|r| r.an == "FTMS"));
    let multiplier = ("detector", "MS:1000253", "electron multiplier");
    assert!(!table(&[QUAD, multiplier], 0.0, 0.4).hr1);
}

/// `n` unit gaps, and `pairs` centroids `apart` from another one.
fn sparse(n: u32, pairs: u32, apart: f64) -> Spectrum {
    let mut mz: Vec<f64> = (0..n).map(|i| 100.0 + f64::from(i)).collect();
    mz.extend((0..pairs).map(|i| 100.0 + apart + 9.0 * f64::from(i)));
    mz.sort_by(f64::total_cmp);
    Spectrum {
        intensity: vec![1.0; mz.len()],
        mz,
        ..Spectrum::default()
    }
}

/// A centroider that joins the ions closer than 0.03 leaves a few near pairs in a time of flight; quadrupoles and traps have none.
#[test]
fn a_few_near_centroids_say_high_resolution() {
    let high = |n, pairs, apart| {
        let mut look = Look::default();
        look.add(&sparse(n, pairs, apart));
        look.high()
    };
    assert!(high(200, 7, 0.012) && high(200, 7, 0.06) && high(850, 6, 0.06) && high(3000, 6, 0.06));
    assert!(!high(200, 0, 0.06) && !high(200, 7, 0.3), "unit resolution");
    assert!(!high(850, 2, 0.06), "two chance pairs");
    assert!(!high(60, 6, 0.06), "too few points");
}

/// One ion written twice in every scan is one coincidence, however many scans repeat it.
#[test]
fn one_pair_in_every_scan_does_not_say_high_resolution() {
    let mut look = Look::default();
    for _ in 0..12 {
        look.add(&sparse(33, 1, 0.004));
    }
    assert!(look.near == 12 && !look.high());
}

/// Noise points thrown at random leave near pairs too, as many as their mean gap says.
#[test]
fn points_at_random_do_not_say_high_resolution() {
    let mut seed = 7u64;
    let mut any = move || {
        seed = seed
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (seed >> 33) as f64 / (1u64 << 31) as f64
    };
    // the last one is dense: a few points in a narrow range have more near gaps than `NEAR_CLEAR`
    for (n, wide) in [(30, 360.0), (45, 360.0), (60, 360.0), (15, 60.0)] {
        let mut look = Look::default();
        for _ in 0..40 {
            let mut mz: Vec<f64> = (0..n).map(|_| 120.0 + wide * any()).collect();
            mz.sort_by(f64::total_cmp);
            look.add(&Spectrum {
                intensity: vec![1.0; mz.len()],
                mz,
                ..Spectrum::default()
            });
        }
        let near = look.near;
        assert!(near >= 10 && !look.high(), "{n}: {near}");
    }
}

/// A dozen points per scan: the scans around the middle ones are looked at too.
#[test]
fn a_sparse_run_is_looked_at_for_longer() {
    let run = |apart: f64| {
        let mut w =
            MzmlWriter::with_options(Vec::new(), &Header::default(), Options::default()).unwrap();
        for k in 0..100 {
            let mut s = Spectrum {
                index: k,
                id: format!("scan={}", k + 1),
                level: 1,
                rt: 0.01 * k as f64,
                ..sparse(5, 1, apart)
            };
            // other ions in other scans
            s.mz.iter_mut().for_each(|m| *m += (k % 7) as f64);
            w.spectrum(&s).unwrap();
        }
        let mut data = w.finish().unwrap();
        let n = data.len() as u64;
        read(&mut data, n).unwrap().hr1
    };
    assert!(run(0.05));
    assert!(!run(0.4));
}

/// The points of a unit-resolution profile called centroid are near each other too: the width of the peaks decides.
#[test]
fn a_fine_unit_profile_called_centroid_stays_unit() {
    let high = |width: f64, step: f64| {
        let mut look = Look::default();
        for k in 0..12 {
            look.add(&Spectrum {
                profile: false,
                ..scan(k, width, step)
            });
        }
        look.high()
    };
    assert!(!high(0.6, 0.05) && !high(0.6, 0.03) && !high(0.6, 0.01));
    assert!(high(0.03, 0.005));
}
