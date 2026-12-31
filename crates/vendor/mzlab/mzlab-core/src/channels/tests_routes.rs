//! Route tests of the channels engine (`api/channels`, `channel=`) on in-memory indexes.

use super::tests::*;
use super::*;
use crate::idxread::Index;
use crate::mzidx::build_mzml_to_vec;
use crate::mzml::Spectrum;
use crate::mzmlwrite::{Header, MzmlWriter};
use crate::routes::{Query, Routes};
use crate::upload::prepare;

/// An mzML (Thermo-style filter strings) of the cycles `(level, filter, precursor)`, one cycle every 0.1 min.
fn index(cycles: usize, scansioni: &[(u8, &str, Option<f64>)]) -> Routes<Vec<u8>> {
    let mut w = MzmlWriter::new(
        Vec::new(),
        &Header {
            run: "canali".into(),
            ..Default::default()
        },
    )
    .unwrap();
    w.open_spectra(cycles * scansioni.len()).unwrap();
    let mut i = 0;
    for c in 0..cycles {
        for (level, filter, prec) in scansioni {
            let rt = c as f64 * 0.1 + i as f64 * 1e-4;
            let mz = vec![100.0, 150.0, 222.0];
            // the signal at 150 belongs to the precursor 222, at 100 to the precursor 300
            let it = match prec {
                Some(p) if *p > 250.0 => vec![500.0, 10.0, 10.0],
                Some(_) => vec![10.0, 800.0 + c as f64, 10.0],
                None => vec![1.0, 2.0, 3.0],
            };
            w.spectrum(&Spectrum {
                index: i,
                id: format!("scan={}", i + 1),
                level: *level,
                rt,
                polarity: 1,
                filter: filter.to_string(),
                precursor: *prec,
                mz,
                intensity: it.iter().map(|x| *x as f32).collect(),
                ..Default::default()
            })
            .unwrap();
            i += 1;
        }
    }
    w.close_spectra().unwrap();
    let b = w.finish().unwrap();
    let mut src = b.clone();
    let p = prepare(&mut src, b.len() as u64, "c.mzML").unwrap();
    let idx = build_mzml_to_vec(&p.table, &b, 64 << 20).unwrap().0;
    let n = idx.len() as u64;
    Routes::new(Index::open(idx, n).unwrap())
}

const FULL: &str = "ITMS + c ESI Full ms [50.00-400.00]";
const MS2_A: &str = "ITMS + c ESI Full ms2 222.10@cid35.00 [50.00-250.00]";
/// A query value: the characters the parser of `Query` would read as something else.
fn enc(s: &str) -> String {
    s.replace('%', "%25")
        .replace(' ', "%20")
        .replace('+', "%2B")
        .replace('@', "%40")
        .replace('&', "%26")
}

const MS2_B: &str = "ITMS + c ESI Full ms2 300.20@cid35.00 [50.00-350.00]";

fn ask(r: &mut Routes<Vec<u8>>, path: &str, q: &str) -> String {
    r.handle(path, &Query::parse(q)).unwrap().unwrap()
}

#[test]
fn route_lists_the_channels_of_the_file() {
    let mut r = index(
        10,
        &[
            (1, FULL, None),
            (2, MS2_A, Some(222.1)),
            (2, MS2_B, Some(300.2)),
        ],
    );
    let v = crate::json::parse(ask(&mut r, "/api/channels", "k=0").as_bytes()).unwrap();
    assert_eq!(v.get("schema").and_then(|x| x.str()), Some("channels/1"));
    assert_eq!(
        v.get("kind")
            .and_then(|t| t.get("proposed"))
            .and_then(|x| x.str()),
        Some("lc-ms2-targeted")
    );
    let ids: Vec<&str> = v
        .get("channels")
        .unwrap()
        .arr()
        .iter()
        .map(|c| c.get("id").unwrap().str().unwrap())
        .collect();
    assert_eq!(
        ids,
        [
            "tic",
            "bpc",
            "ms:ITMS + c ESI Full ms",
            "ms:ITMS + ms2 222 @cid",
            "ms:ITMS + ms2 300 @cid"
        ]
    );
    let ms2 = &v.get("channels").unwrap().arr()[3];
    assert_eq!(ms2.get("n_points").unwrap().f64(), Some(10.0));
    assert_eq!(ms2.get("generator").unwrap().f64(), Some(2.0));
    assert_eq!(ms2.get("has_spectra").unwrap().bool(), Some(true));
}

#[test]
fn channel_of_a_key_is_the_filter_of_that_key_byte_for_byte() {
    let mut r = index(
        10,
        &[
            (1, FULL, None),
            (2, MS2_A, Some(222.1)),
            (2, MS2_B, Some(300.2)),
        ],
    );
    let key = enc("ITMS + c ESI Full ms");
    for kind in ["tic", "bpc"] {
        assert_eq!(
            ask(
                &mut r,
                "/api/chrom",
                &format!("k=0&kind={kind}&channel=ms:{key}")
            ),
            ask(&mut r, "/api/chrom", &format!("k=0&kind={kind}&filt={key}")),
        );
    }
    assert_eq!(
        ask(&mut r, "/api/scanlist", &format!("k=0&channel=ms:{key}")),
        ask(&mut r, "/api/scanlist", &format!("k=0&filt={key}"))
    );
    // an unknown channel says what is wrong
    let e = r
        .handle("/api/chrom", &Query::parse("k=0&channel=ms:nope"))
        .unwrap_err();
    assert_eq!(e.key, "err.channel.unknown");
}

#[test]
fn xic_inside_two_precursors_gives_different_traces() {
    let mut r = index(
        10,
        &[
            (1, FULL, None),
            (2, MS2_A, Some(222.1)),
            (2, MS2_B, Some(300.2)),
        ],
    );
    let trace = |r: &mut Routes<Vec<u8>>, q: &str| {
        crate::json::parse(ask(r, "/api/xic", q).as_bytes()).unwrap()
    };
    let ys = |v: &crate::json::Value| -> Vec<f64> {
        v.get("y")
            .unwrap()
            .arr()
            .iter()
            .map(|x| x.f64().unwrap())
            .collect()
    };
    let a = trace(
        &mut r,
        &format!(
            "k=0&mz=150&tol=0.5&channel=ms:{}",
            enc("ITMS + ms2 222 @cid")
        ),
    );
    let b = trace(
        &mut r,
        &format!(
            "k=0&mz=150&tol=0.5&channel=ms:{}",
            enc("ITMS + ms2 300 @cid")
        ),
    );
    let (ya, yb) = (ys(&a), ys(&b));
    assert_eq!((ya.len(), yb.len()), (10, 10));
    assert_eq!(ya[0], 800.0);
    assert!(yb.iter().all(|y| *y == 10.0));
    // the trace of the level adds both precursors in 20 scans
    let level = r.xic(150.0, 0.5, 2).unwrap();
    let level = crate::json::parse(level.as_bytes()).unwrap();
    assert_eq!(level.get("y").unwrap().arr().len(), 20);
    assert_ne!(ya, ys(&level));
    // the TIC channel adds every level
    let all =
        crate::json::parse(ask(&mut r, "/api/xic", "k=0&mz=150&tol=0.5&channel=tic").as_bytes())
            .unwrap();
    assert_eq!(all.get("y").unwrap().arr().len(), 30);
}

#[test]
fn tic_channel_joins_the_levels_in_time_order() {
    let mut r = index(5, &[(1, FULL, None), (2, MS2_A, Some(222.1))]);
    let v = crate::json::parse(ask(&mut r, "/api/chrom", "k=0&channel=tic").as_bytes()).unwrap();
    let rt: Vec<f64> = v
        .get("rt")
        .unwrap()
        .arr()
        .iter()
        .map(|x| x.f64().unwrap())
        .collect();
    assert_eq!(rt.len(), 10);
    assert!(rt.windows(2).all(|w| w[0] <= w[1]));
    // the old parameters stay as they were
    let old = crate::json::parse(ask(&mut r, "/api/chrom", "k=0&level=2").as_bytes()).unwrap();
    assert_eq!(old.get("rt").unwrap().arr().len(), 5);
}

#[test]
fn the_channels_are_built_again_only_when_the_file_says_something_new() {
    let mut r = index(3, &[(1, FULL, None)]);
    let chroms = vec![srm(0, 230.0, 162.0, 25.0, "")];
    r.pon_cromatogrammi("c.mzML", &chroms, &Facts::default());
    let first = r.canali();
    r.pon_cromatogrammi("c.mzML", &chroms, &Facts::default());
    assert!(std::sync::Arc::ptr_eq(&first, &r.canali()));
    // another name, another transition, another fact: each is a new list
    let lc = Facts {
        lc: Some(true),
        ..Facts::default()
    };
    let other = vec![srm(0, 231.0, 162.0, 25.0, "")];
    for (name, chroms, facts) in [
        ("d.mzML", &chroms, Facts::default()),
        ("d.mzML", &other, Facts::default()),
        ("d.mzML", &other, lc),
    ] {
        let before = r.canali();
        r.pon_cromatogrammi(name, chroms, &facts);
        assert!(!std::sync::Arc::ptr_eq(&before, &r.canali()));
    }
    assert!(r.canali().find("srm:231>162@25").is_some());
}

#[test]
fn a_transition_is_not_a_scan_route() {
    let mut r = index(3, &[(1, FULL, None)]);
    let chroms = vec![srm(0, 230.0, 162.0, 25.0, "")];
    r.pon_cromatogrammi("c.mzML", &chroms, &Facts::default());
    assert!(r.canali().find("srm:230>162@25").is_some());
    assert_eq!(
        r.handle("/api/chrom", &Query::parse("k=0&channel=srm:230>162@25"))
            .unwrap(),
        None
    );
}

#[test]
fn base_peak_trace_gives_the_mz_of_the_peak_of_each_point_only_when_asked() {
    let mut r = index(3, &[(1, FULL, None)]);
    let plain = ask(&mut r, "/api/chrom", "k=0&kind=bpc");
    assert!(!plain.contains("\"mz\""));
    // without a window the base peak of the scan; the response keeps its other keys
    let v =
        crate::json::parse(ask(&mut r, "/api/chrom", "k=0&kind=bpc&withmz=1").as_bytes()).unwrap();
    assert_eq!(
        v.get("mz").unwrap().arr().len(),
        v.get("rt").unwrap().arr().len()
    );
    assert!(v
        .get("mz")
        .unwrap()
        .arr()
        .iter()
        .all(|m| m.f64() == Some(222.0)));
    // a window that leaves out the global maximum has its own argmax, and the intensity matches the plain trace
    let w = crate::json::parse(
        ask(&mut r, "/api/chrom", "k=0&kind=bpc&withmz=1&mz0=90&mz1=160").as_bytes(),
    )
    .unwrap();
    assert!(w
        .get("mz")
        .unwrap()
        .arr()
        .iter()
        .all(|m| m.f64() == Some(150.0)));
    assert!(w
        .get("y")
        .unwrap()
        .arr()
        .iter()
        .all(|y| y.f64() == Some(2.0)));
    // a window with no peak has no m/z, never 0
    let e = crate::json::parse(
        ask(
            &mut r,
            "/api/chrom",
            "k=0&kind=bpc&withmz=1&mz0=300&mz1=400",
        )
        .as_bytes(),
    )
    .unwrap();
    assert!(e.get("mz").unwrap().arr().iter().all(|m| m.is_null()));
    // the TIC has no base peak
    assert!(!ask(&mut r, "/api/chrom", "k=0&kind=tic&withmz=1").contains("\"mz\""));
}

#[test]
fn base_peak_mz_survives_the_channel_and_all_levels_paths() {
    let mut r = index(2, &[(1, FULL, None), (2, MS2_A, Some(222.1))]);
    for q in ["k=0&kind=bpc&withmz=1&channel=bpc", "k=0&kind=bpc&withmz=1"] {
        let v = crate::json::parse(ask(&mut r, "/api/chrom", q).as_bytes()).unwrap();
        let (rt, mz) = (v.get("rt").unwrap().arr(), v.get("mz").unwrap().arr());
        assert_eq!(rt.len(), mz.len(), "{q}");
        assert!(mz.iter().all(|m| !m.is_null()), "{q}");
    }
}

#[test]
fn withmz_never_changes_the_intensities_of_the_plain_trace() {
    let mut r = index(2, &[(1, FULL, None)]);
    for w in ["mz0=90&mz1=160", "mz0=300&mz1=400", ""] {
        let q = format!("k=0&kind=bpc&{w}");
        let plain = crate::json::parse(ask(&mut r, "/api/chrom", &q).as_bytes()).unwrap();
        let with =
            crate::json::parse(ask(&mut r, "/api/chrom", &format!("{q}&withmz=1")).as_bytes())
                .unwrap();
        let ys = |v: &crate::json::Value| {
            v.get("y")
                .unwrap()
                .arr()
                .iter()
                .map(|x| x.f64())
                .collect::<Vec<_>>()
        };
        assert_eq!(ys(&plain), ys(&with), "{w}");
    }
}

#[test]
fn a_file_of_ms1_scans_named_as_an_infusion_is_typed_ms1_infusion() {
    let scans: Vec<Scan> = (0..30).map(|i| scan(1, i as f64 * 0.02, &[])).collect();
    let typed = |name: &str| {
        Channels::da(&scans, &[], &Facts::default(), name)
            .experiment
            .proposed
    };
    assert_eq!(typed("syringe_3.mzML"), "ms1-infusion");
    assert_eq!(typed("sofia_3.mzML"), "lc-full");
}
