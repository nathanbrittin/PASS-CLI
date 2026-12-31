//! `/api/mdf` on a made-up file with three peaks of known defect (0.30, 0.95 and 0.62): each window keeps its own peaks, the whole range is the TIC.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use super::*;
use crate::idxread::Index;
use crate::json::{parse, Value};
use crate::mzml::Spectrum;
use crate::mzmlwrite::{Header, MzmlWriter};

/// Ten MS1 scans; peak 150.30 holds 10 counts, 250.95 holds 100 x (scan + 1) and 400.62 holds 1000.
fn mzidx() -> Vec<u8> {
    let mut w = MzmlWriter::new(
        Vec::new(),
        &Header {
            run: "r".into(),
            ..Default::default()
        },
    )
    .unwrap();
    w.open_spectra(10).unwrap();
    for i in 0..10 {
        let s = Spectrum {
            index: i,
            id: format!("scan={}", i + 1),
            level: 1,
            rt: 1.0 + i as f64 * 0.1,
            polarity: 1,
            filter: "FTMS + p ESI Full ms".into(),
            mz: vec![150.30, 250.95, 400.62],
            intensity: vec![10.0, 100.0 * (i + 1) as f32, 1000.0],
            ..Default::default()
        };
        w.spectrum(&s).unwrap();
    }
    w.close_spectra().unwrap();
    let b = w.finish().unwrap();
    let mut src = b.clone();
    let p = crate::upload::prepare(&mut src, b.len() as u64, "r.mzML").unwrap();
    crate::mzidx::build_mzml_to_vec(&p.table, &b, 64 << 20)
        .unwrap()
        .0
}

fn ask(q: &str) -> Result<Value> {
    let idx = mzidx();
    let n = idx.len() as u64;
    let mut r = Routes::new(Index::open(idx, n).unwrap());
    r.mdf_route(&Query::parse(q))
        .map(|t| parse(t.unwrap().as_bytes()).unwrap())
}

fn y(v: &Value) -> Vec<f64> {
    v.get("y")
        .unwrap()
        .arr()
        .iter()
        .map(|x| x.f64().unwrap())
        .collect()
}

#[test]
fn a_window_keeps_only_the_peaks_with_that_defect() {
    let v = ask("md=0.9-0.99").unwrap();
    assert_eq!(
        y(&v),
        (1..=10).map(|k| 100.0 * k as f64).collect::<Vec<_>>()
    );
    assert_eq!(
        y(&ask("md=0.2-0.4&mz0=100&mz1=200").unwrap()),
        vec![10.0; 10]
    );
    assert_eq!(y(&ask("md=0.6-0.65").unwrap()), vec![1000.0; 10]);
}

#[test]
fn the_whole_defect_range_is_the_tic_and_the_mass_range_cuts() {
    let all = y(&ask("md=0-0.999").unwrap());
    assert_eq!(all[0], 1110.0);
    assert_eq!(all[9], 2010.0);
    // 250.95 lies outside 300..500 and 150.30 outside it too: only 400.62 is left
    assert_eq!(
        y(&ask("md=0-0.999&mz0=300&mz1=500").unwrap()),
        vec![1000.0; 10]
    );
}

#[test]
fn a_level_without_scans_is_empty_and_a_bad_window_is_refused() {
    let v = ask("md=0.9-0.99&ms_level=2").unwrap();
    assert!(y(&v).is_empty());
    for q in [
        "md=0.99-0.9",
        "md=0.5",
        "md=1.2-1.5",
        "md=",
        "md=0.1-0.2&ms_level=0",
        "md=0.1-0.2&mz0=500&mz1=100",
    ] {
        assert!(ask(q).is_err(), "{q}");
    }
}
