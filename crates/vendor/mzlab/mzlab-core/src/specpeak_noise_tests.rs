//! Tests of the net-intensity floor of `spectrum get --peak auto`: a known apex over random noise lines at a high-resolution level keeps the ion
//! lines and drops the noise, the floor and what it dropped are in the answer, `min_net` sets it, and a unit-resolution level is left as it was.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use crate::idxread::Index;
use crate::json::{parse, Value};
use crate::mzml::Spectrum;
use crate::mzmlwrite::{Header, MzmlWriter};
use crate::routes::{Query, Routes};

const HEIGHT: f64 = 1000.0;
const FILTER: &str = "FTMS + c ESI Full ms2 250.3@hcd30.00 [50.00-500.00]";
/// Noise lines per scan, each 20 .. 60 counts, at random m/z in 200 .. 400 (no line meets another within the tolerance).
const NOISE: usize = 5;

fn gauss(t: f64) -> f64 {
    (HEIGHT * (-(t - 2.0).powi(2) / (2.0 * 0.05 * 0.05)).exp()).round()
}

/// A deterministic pseudo-random number in `[0, 1)`.
fn rnd(state: &mut u64) -> f64 {
    *state = state
        .wrapping_mul(6364136223846793005)
        .wrapping_add(1442695040888963407);
    (*state >> 11) as f64 / (1u64 << 53) as f64
}

/// 300 product-ion scans every 0.01 min: the ion at 100.3 and its isotope at 101.3003 (0.3 of it) rise with the peak at 2.0 min; `NOISE` random lines per scan.
fn routes(hr: bool) -> Routes<Vec<u8>> {
    let mut w = MzmlWriter::new(
        Vec::new(),
        &Header {
            run: "r".into(),
            ..Default::default()
        },
    )
    .unwrap();
    w.open_spectra(300).unwrap();
    let mut st = 12345u64;
    for i in 0..300 {
        let rt = 0.5 + i as f64 * 0.01;
        let rise = gauss(rt);
        let mut lines = vec![(100.3, rise), (101.3003, (0.3 * rise).round())];
        for _ in 0..NOISE {
            lines.push((
                200.0 + 200.0 * rnd(&mut st),
                (20.0 + 40.0 * rnd(&mut st)).round(),
            ));
        }
        lines.sort_by(|a, b| a.0.total_cmp(&b.0));
        let s = Spectrum {
            index: i,
            id: format!("scan={}", i + 1),
            level: 2,
            rt,
            polarity: 1,
            filter: if hr { FILTER.into() } else { String::new() },
            precursor: Some(250.3),
            mz: lines.iter().map(|l| l.0).collect(),
            intensity: lines.iter().map(|l| l.1 as f32).collect(),
            ..Default::default()
        };
        w.spectrum(&s).unwrap();
    }
    w.close_spectra().unwrap();
    let b = w.finish().unwrap();
    let mut src = b.clone();
    let p = crate::upload::prepare(&mut src, b.len() as u64, "r.mzML").unwrap();
    let idx = crate::mzidx::build_mzml_to_vec(&p.table, &b, 64 << 20)
        .unwrap()
        .0;
    let n = idx.len() as u64;
    Routes::new(Index::open(idx, n).unwrap())
}

fn ask(r: &mut Routes<Vec<u8>>, extra: &str) -> Value {
    let q = format!("rt0=1&rt1=3&level=2&precursor=250.3{extra}");
    parse(
        crate::rawinfo::handle(r, "/api/specpeak", &Query::parse(&q))
            .unwrap()
            .unwrap()
            .as_bytes(),
    )
    .unwrap()
}

fn mzs(v: &Value) -> Vec<f64> {
    v.get("mz")
        .unwrap()
        .arr()
        .iter()
        .map(|x| x.f64().unwrap())
        .collect()
}

#[test]
fn the_default_floor_keeps_the_ion_lines_and_drops_the_noise() {
    let mut r = routes(true);
    let v = ask(&mut r, "");
    assert_eq!(v.get("verdict").unwrap().str(), Some("peak"), "{v:?}");
    let mz = mzs(&v);
    assert_eq!(mz.len(), 2, "{mz:?}");
    assert!((mz[0] - 100.3).abs() < 1e-3 && (mz[1] - 101.3003).abs() < 1e-3);
    let f = v.get("net_floor").unwrap();
    assert_eq!(f.get("by").unwrap().str(), Some("default"));
    // the window holds about 23 scans of 5 noise lines each, none matched in the sides: the floor drops every one of them
    let dropped = f.get("dropped").unwrap().f64().unwrap();
    let n = v.get("n_scans").unwrap().f64().unwrap();
    assert_eq!(dropped, n * NOISE as f64, "{f:?}");
    assert!(f.get("floor_counts").unwrap().f64().unwrap() > 60.0);
}

#[test]
fn min_net_sets_the_floor_and_zero_gives_every_line() {
    let mut r = routes(true);
    let all = ask(&mut r, "&min_net=0");
    let n = all.get("n_scans").unwrap().f64().unwrap();
    assert_eq!(mzs(&all).len() as f64, 2.0 + n * NOISE as f64);
    let f = all.get("net_floor").unwrap();
    assert_eq!(
        (f.get("by").unwrap().str(), f.get("dropped").unwrap().f64()),
        (Some("set"), Some(0.0))
    );
    // 10 counts per scan of the window is far above any noise line (under 60 in total) and far under the ion lines
    let hi = ask(&mut r, "&min_net=10");
    assert_eq!(mzs(&hi).len(), 2, "{:?}", mzs(&hi));
    assert_eq!(
        hi.get("net_floor").unwrap().get("min_net").unwrap().f64(),
        Some(10.0)
    );
    let e = crate::rawinfo::handle(
        &mut r,
        "/api/specpeak",
        &Query::parse("rt0=1&rt1=3&level=2&precursor=250.3&min_net=-1"),
    )
    .unwrap_err();
    assert_eq!(e.key, "err.spec.peak");
}

#[test]
fn a_unit_resolution_level_has_no_floor_unless_it_is_set() {
    let mut r = routes(false);
    let v = ask(&mut r, "");
    assert!(v.get("net_floor").is_none(), "{v:?}");
    assert_eq!(
        v.get("cell").unwrap().get("kind").unwrap().str(),
        Some("nominal")
    );
    let s = ask(&mut r, "&min_net=1e9");
    assert!(mzs(&s).is_empty());
    assert!(s.get("net_floor").is_some());
}
