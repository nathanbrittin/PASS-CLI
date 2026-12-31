//! Tests of `rawcomp`: a synthetic peak of M with a +22 and a +17 companion that follow it and an unrelated ion at +1 that does not; the relations, the
//! user list, the cross-file correlation and the refusals with their keys.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use super::*;
use crate::idxread::Index;
use crate::json::{parse, Value};
use crate::mzml::Spectrum;
use crate::mzmlwrite::{Header, MzmlWriter};
use crate::rawcomp_found::{across, Nets};

/// Ions per scan of a Gaussian of height `a` at scan `c` (sigma 4 scans).
fn g(a: f64, c: f64, i: usize) -> f32 {
    (a * (-((i as f64 - c) / 4.0).powi(2) / 2.0).exp()).round() as f32 * 200.0
}

/// 160 MS1 scans every 0.02 min from 1.0 min (200 cps per ion). M at 200.07 (height `m` ions, apex scan 80 = 2.6 min), its +22 and +17 companions
/// (40 % and 16 % of M) on the same profile, an unrelated ion at +1 that flickers (0 and 3 ions on alternate scans) over the peak, one ion per scan at 300 everywhere.
fn mzidx(m: f64) -> Vec<u8> {
    mzidx_of(m, "", |_| 1)
}

/// `mzidx` with a scan filter and the polarity of each scan.
fn mzidx_of(m: f64, filter: &str, polarity: fn(usize) -> i8) -> Vec<u8> {
    let mut w = MzmlWriter::new(
        Vec::new(),
        &Header {
            run: "r".into(),
            ..Default::default()
        },
    )
    .unwrap();
    w.open_spectra(160).unwrap();
    for i in 0..160 {
        let s = Spectrum {
            index: i,
            id: format!("scan={}", i + 1),
            level: 1,
            rt: 1.0 + i as f64 * 0.02,
            polarity: polarity(i),
            filter: filter.into(),
            mz: vec![200.07, 201.07, 217.07, 222.07, 300.0],
            intensity: vec![
                g(m, 80.0, i),
                if (72..88).contains(&i) {
                    (i % 2) as f32 * 600.0
                } else {
                    0.0
                },
                g(m * 0.16, 80.0, i),
                g(m * 0.4, 80.0, i),
                200.0,
            ],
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

fn answer(idx: Vec<u8>, query: &str) -> Result<Value> {
    let n = idx.len() as u64;
    let mut r = Routes::new(Index::open(idx, n).unwrap());
    let t = crate::rawinfo::handle(&mut r, "/api/rawcomp", &Query::parse(query))?.unwrap();
    Ok(parse(t.as_bytes()).unwrap())
}

const Q: &str = "mz=200.07&rt=2.4,2.8";

fn rows(v: &Value) -> Vec<(i64, String, String, Vec<String>)> {
    v.get("result")
        .unwrap()
        .get("rows")
        .unwrap()
        .arr()
        .iter()
        .map(|r| {
            (
                r.get("mz").unwrap().f64().unwrap() as i64,
                r.get("verdict").unwrap().str().unwrap().to_string(),
                r.get("relation").unwrap().str().unwrap().to_string(),
                r.get("relation_set")
                    .unwrap()
                    .arr()
                    .iter()
                    .map(|x| x.str().unwrap().to_string())
                    .collect(),
            )
        })
        .collect()
}

#[test]
fn the_plus_22_and_plus_17_ions_are_companions_and_the_plus_1_ion_is_not() {
    let v = answer(mzidx(50.0), Q).unwrap();
    let res = v.get("result").unwrap();
    assert_eq!(
        res.get("m").unwrap().get("verdict").unwrap().str(),
        Some("peak")
    );
    let got = rows(&v);
    assert_eq!(
        got,
        vec![
            (
                217,
                "companion".into(),
                "adduct_nh4".into(),
                vec!["adduct_nh4".into()]
            ),
            (
                222,
                "companion".into(),
                "adduct_na".into(),
                vec!["adduct_na".into()]
            ),
        ]
    );
    let r0 = &res.get("rows").unwrap().arr()[1];
    assert!(r0.get("r").unwrap().f64().unwrap() > 0.95);
    assert_eq!(r0.get("delta_da").unwrap().f64(), Some(22.0));
    assert_eq!(r0.get("apex_shift_scans").unwrap().f64(), Some(0.0));
    let ratio = r0.get("ratio_to_m").unwrap().f64().unwrap();
    assert!((ratio - 0.4).abs() < 0.02, "{ratio}");
    // the range of the default question: M - 100 to 2M + 50
    assert_eq!(res.get("mz_range").unwrap().arr().len(), 2);
    assert_eq!(res.get("mz_range").unwrap().arr()[0].f64(), Some(100.0));
    assert_eq!(res.get("mz_range").unwrap().arr()[1].f64(), Some(450.0));
    let table = v.get("relations").unwrap().get("table").unwrap().arr();
    assert!(table
        .iter()
        .any(|t| t.get("name").unwrap().str() == Some("dimer_2m_na")));
}

#[test]
fn several_fitting_relations_are_all_kept_never_one_forced() {
    let v = answer(mzidx(50.0), &format!("{Q}&rel=na:22,other:22,water:-18")).unwrap();
    let got = rows(&v);
    assert_eq!(got[1].0, 222);
    assert_eq!(got[1].2, "ambiguous");
    assert_eq!(got[1].3, vec!["na".to_string(), "other".to_string()]);
    // the user list replaced the default adducts: +17 has no name now
    assert_eq!(got[0].2, "unknown");
    let table = v.get("relations").unwrap().get("table").unwrap().arr();
    assert_eq!(
        table.last().unwrap().get("source").unwrap().str(),
        Some("list")
    );
}

#[test]
fn an_ion_at_m_plus_1_that_does_not_follow_m_is_never_an_isotope() {
    // even with every floor at -1 the +1 row has no isotope name
    let v = answer(
        mzidx(50.0),
        &format!("{Q}&min_r=-1&weak_r=-1&max_shift_scans=100"),
    )
    .unwrap();
    let got = rows(&v);
    let plus1 = got.iter().find(|r| r.0 == 201).unwrap();
    assert!(plus1.3.is_empty(), "{plus1:?}");
}

#[test]
fn across_files_the_net_counts_are_correlated_where_m_is_a_peak() {
    let n = |m: f64, b: f64, peak: bool| Nets {
        m_peak: peak,
        m_net: m,
        bins: vec![(222, b), (217, 5.0)],
        kept: vec![217, 222],
    };
    let a = across(
        &[
            n(100.0, 40.0, true),
            n(200.0, 80.0, true),
            n(300.0, 121.0, true),
            n(10.0, 900.0, false),
        ],
        &[222, 217],
    );
    assert_eq!(a[0].n_files, 3);
    assert!(a[0].r.unwrap() > 0.99);
    // a constant bin has no correlation
    assert_eq!(a[1].r, None);
    let j = crate::rawcomp_json::across_json(&a);
    assert!(j.starts_with("[{\"mz\":222,\"n_files\":3,\"r_across_files\":"));
}

#[test]
fn bad_asks_are_refused() {
    for bad in [
        "mz=0&rt=2,3",
        "mz=200&rt=3,2",
        "mz=200&rt=2",
        "mz=200&rt=2,3&min_r=2",
        "mz=200&rt=2,3&weak_r=0.9",
        "mz=200&rt=2,3&min_points=0",
        "mz=200&rt=2,3&mz_range=300,200",
    ] {
        assert_eq!(
            answer(mzidx(5.0), bad).unwrap_err().key,
            "err.raw.companions.param",
            "{bad}"
        );
    }
    assert_eq!(
        answer(mzidx(5.0), "mz=200&rt=2,3&mz_range=1,5000")
            .unwrap_err()
            .key,
        "err.raw.companions.range"
    );
    assert_eq!(
        answer(mzidx(5.0), "mz=200&rt=2,3&rel=x:0").unwrap_err().key,
        "err.raw.companions.list"
    );
    let v = answer(mzidx(5.0), "mz=200.07&rt=2.4,2.8&ms_level=2").unwrap();
    assert_eq!(
        v.get("result")
            .unwrap()
            .get("m")
            .unwrap()
            .get("verdict")
            .unwrap()
            .str(),
        Some("no_data")
    );
}

/// The relations follow the ions of the file: no adducts and no dimers in electron ionization, the ESI- table when every scan is negative (#7567).
#[test]
fn the_relations_are_those_of_the_ions_of_the_file() {
    let ask = |idx: Vec<u8>, q: &str| {
        let v = answer(idx, q).unwrap();
        let t = v.get("relations").unwrap();
        let of = |k: &str| t.get(k).and_then(Value::str).unwrap_or("").to_string();
        let table: Vec<String> = t
            .get("table")
            .unwrap()
            .arr()
            .iter()
            .map(|r| r.get("name").unwrap().str().unwrap().to_string())
            .collect();
        let set: Vec<String> = rows(&v).into_iter().map(|r| r.2).collect();
        (of("polarity"), of("ionization"), table.join(" "), set)
    };
    let (pol, ion, table, set) = ask(mzidx_of(50.0, "EI Scan", |_| 1), Q);
    assert_eq!((pol.as_str(), ion.as_str()), ("+", "EI"));
    assert_eq!(
        table,
        "isotope_m1 isotope_m2 loss_nh3 loss_h2o loss_co loss_c2h2o loss_co2 loss_hcooh"
    );
    assert_eq!(set, ["unknown", "unknown"]);
    // a list of the user is kept, still without dimers
    let (_, _, table, set) = ask(
        mzidx_of(50.0, "EI Scan", |_| 0),
        "mz=200.07&rt=2.4,2.8&rel=mine:22",
    );
    assert_eq!(table, "isotope_m1 isotope_m2 mine");
    assert_eq!(set, ["unknown", "mine"]);

    let (pol, ion, table, _) = ask(mzidx_of(50.0, "", |_| -1), Q);
    assert_eq!((pol.as_str(), ion.as_str()), ("-", ""));
    assert!(table.contains("adduct_formate") && !table.contains("adduct_na"));
    // both polarities, or none stated: the ESI+ table, as before
    for p in [|i: usize| if i.is_multiple_of(2) { 1 } else { -1 }, |_| 0] {
        let (pol, _, table, _) = ask(mzidx_of(50.0, "", p), Q);
        assert!(pol == "+" && table.contains("adduct_na") && table.contains("dimer_2m_h"));
    }
}

#[test]
fn the_default_range_of_a_heavy_ion_is_cut_to_what_is_allowed() {
    let ask = |q: &str| Ask::of(&Query::parse(q)).map(|a| (a.lo, a.hi, a.dimers()));
    assert_eq!(ask("mz=700.2&rt=1,2").unwrap(), (600, 1450, true));
    assert_eq!(ask("mz=1800.4&rt=1,2").unwrap(), (1700, 3199, false));
    assert!(ask("mz=1800.4&rt=1,2&mz_range=1700,3650").is_err());
}
