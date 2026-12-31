//! Areas of invented peaks, alone and with another peptide on one fragment.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use super::super::assay::{Assay, Ion};
use super::super::peaks::Peaks;
use super::*;

const TURNS: usize = 41;
const APEX: f64 = 20.0;
const IONS: [(f64, f64); 5] = [
    (300.1, 1000.0),
    (400.2, 800.0),
    (500.3, 600.0),
    (600.4, 400.0),
    (700.5, 200.0),
];

fn bell(t: usize, at: f64) -> f64 {
    libm::exp(-0.5 * ((t as f64 - at) / 1.5).powi(2))
}

/// The areas, with `more` added to the first fragment and `floor` to all of them.
fn measured(more: impl Fn(usize) -> f64, floor: f64) -> Measured {
    let mut all = vec![];
    for (k, (mz, height)) in IONS.iter().enumerate() {
        for t in 0..TURNS {
            let y = height * bell(t, APEX) + floor + if k == 0 { more(t) } else { 0.0 };
            all.push((*mz as f32, y as f32, t as u32));
        }
    }
    let peaks = Peaks::of(all, TURNS);
    let rt: Vec<f64> = (0..TURNS).map(|t| t as f64 / 60.0).collect();
    let ions = IONS.iter().enumerate().map(|(k, (mz, h))| Ion {
        mz: *mz,
        decoy: *mz,
        share: (h / 1000.0) as f32,
        first: false,
        number: k as u8 + 3,
        charge: 1,
    });
    let assay = Assay {
        peptide: String::new(),
        sequence: String::new(),
        charge: 2,
        mz: 500.0,
        rt: None,
        proteins: vec![],
        ions: ions.collect(),
    };
    let scale = Scale {
        fragment: (10.0, 0.0),
        survey: (10.0, 0.0),
        half: 4,
        window: 1.0,
        spread: 1.0,
    };
    let place = Place {
        peaks: &peaks,
        rt: &rt,
        survey: None,
    };
    let asked = Asked {
        assay: &assay,
        decoy: false,
        rt: None,
    };
    place.measure(&asked, &scale, APEX as usize, &mut Work::default())
}

/// The whole of a peak with this height: 1.5 turns of 1 s.
fn whole(height: f64) -> f64 {
    height * 1.5 * (2.0 * std::f64::consts::PI).sqrt()
}

#[test]
fn the_area_is_that_of_the_peak_with_or_without_a_background() {
    for floor in [0.0, 100.0] {
        let m = measured(|_| 0.0, floor);
        for (a, (_, h)) in m.ions.iter().zip(IONS) {
            assert!((a.area / whole(h) - 1.0).abs() < 0.03, "{floor} {a:?}");
            assert!(a.cut < 0.02 && a.follows > 0.99, "{a:?}");
        }
    }
}

#[test]
fn another_peptide_on_a_fragment_is_cut_away_and_said() {
    let m = measured(|t| 3000.0 * bell(t, APEX + 4.5), 0.0);
    let (hit, clean) = (m.ions[0], m.ions[1]);
    assert!(hit.cut > 0.5 && hit.follows < 0.8, "{hit:?}");
    // what is left is near the truth, and the other fragments do not move
    assert!((hit.area / whole(1000.0) - 1.0).abs() < 0.35, "{hit:?}");
    assert!((clean.area / whole(800.0) - 1.0).abs() < 0.03, "{clean:?}");
}
