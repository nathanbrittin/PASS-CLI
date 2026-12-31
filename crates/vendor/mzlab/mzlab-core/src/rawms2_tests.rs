//! Tests of `rawms2` on a synthetic index with two precursors: an MS1 scan and two product-ion scans per cycle; the products of the first precursor
//! follow its MS1 peak, the second precursor's product is steady. The grouping, the tolerance, the spectrum with its losses, the XIC verdicts and
//! the correlation to the precursor, and the refusals with their keys.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use super::*;
use crate::idxread::Index;
use crate::json::{parse, Value};
use crate::mzml::Spectrum;
use crate::mzmlwrite::{Header, MzmlWriter};

const P1: f64 = 250.3;
const P2: f64 = 320.1;

/// The height in ions (200 cps each) of the first precursor's peak at cycle `i`: a peak of 30 ions at 4.0 min.
fn ions(i: usize) -> f64 {
    let t = 1.0 + i as f64 * 0.03;
    (30.0 * (-((t - 4.0) / 0.15).powi(2) / 2.0).exp()).round()
}

fn mzidx() -> Vec<u8> {
    let mut w = MzmlWriter::new(
        Vec::new(),
        &Header {
            run: "r".into(),
            ..Default::default()
        },
    )
    .unwrap();
    w.open_spectra(600).unwrap();
    let mut k = 0;
    for i in 0..200 {
        let rt = 1.0 + i as f64 * 0.03;
        let n = ions(i);
        let mut s = |level: u8, rt: f64, prec: Option<f64>, mz: Vec<f64>, y: Vec<f32>| {
            w.spectrum(&Spectrum {
                index: k,
                id: format!("scan={}", k + 1),
                level,
                rt,
                polarity: 1,
                precursor: prec,
                mz,
                intensity: y,
                ..Default::default()
            })
            .unwrap();
            k += 1;
        };
        s(
            1,
            rt,
            None,
            vec![150.3, P1],
            vec![200.0, (n * 400.0) as f32],
        );
        s(
            2,
            rt + 0.01,
            Some(P1),
            vec![206.3, 232.3],
            vec![(n * 200.0) as f32, (n * 400.0) as f32],
        );
        s(
            2,
            rt + 0.02,
            Some(P2 + if i % 2 == 0 { 0.05 } else { -0.05 }),
            vec![302.1],
            vec![400.0],
        );
    }
    w.close_spectra().unwrap();
    let b = w.finish().unwrap();
    let mut src = b.clone();
    let p = crate::upload::prepare(&mut src, b.len() as u64, "r.mzML").unwrap();
    crate::mzidx::build_mzml_to_vec(&p.table, &b, 64 << 20)
        .unwrap()
        .0
}

fn route(query: &str) -> crate::Result<Value> {
    let idx = mzidx();
    let n = idx.len() as u64;
    let mut r = Routes::new(Index::open(idx, n).unwrap());
    let t = crate::rawinfo::handle(&mut r, "/api/rawms2", &Query::parse(query))?.unwrap();
    Ok(parse(t.as_bytes()).unwrap())
}

fn num(v: &Value, k: &str) -> f64 {
    v.get(k)
        .and_then(|x| x.f64())
        .unwrap_or_else(|| panic!("no {k} in {v:?}"))
}

#[test]
fn list_groups_the_scans_by_precursor_within_the_tolerance() {
    let v = route("op=list").unwrap();
    let rows = v.get("rows").unwrap().arr();
    assert_eq!(rows.len(), 2, "{v:?}");
    assert_eq!(num(&rows[0], "precursor_mz"), P1);
    assert_eq!(num(&rows[0], "n_scans"), 200.0);
    // the second precursor wanders by 0.1 Da: one group at unit tolerance, its spread kept
    assert_eq!(num(&rows[1], "precursor_min"), 320.05);
    assert_eq!(num(&rows[1], "precursor_max"), 320.15);
    assert_eq!(num(&rows[1], "tic_median"), 400.0);
    let tol = v.get("tolerance").unwrap();
    assert_eq!(tol.get("source").unwrap().str(), Some("unit"));
    assert_eq!(num(tol, "value"), 0.5);
    assert_eq!(num(v.get("summary").unwrap(), "n_precursors"), 2.0);
    assert!(rows[0]
        .get("channel")
        .unwrap()
        .str()
        .unwrap()
        .starts_with("ms:"));
    // a tighter tolerance splits the wandering precursor; a window keeps only its scans
    assert_eq!(
        route("op=list&tol=0.05")
            .unwrap()
            .get("rows")
            .unwrap()
            .arr()
            .len(),
        3
    );
    assert_eq!(
        route("op=list&ppm=10")
            .unwrap()
            .get("tolerance")
            .unwrap()
            .get("source")
            .unwrap()
            .str(),
        Some("user")
    );
    let w = route("op=list&rt=1,1.5").unwrap();
    assert_eq!(num(&w.get("rows").unwrap().arr()[0], "n_scans"), 17.0);
}

#[test]
fn spectrum_reads_only_the_scans_of_its_precursor_and_names_the_losses() {
    let v = route(&format!("op=spectrum&precursor={P1}&rt=3.5,4.5")).unwrap();
    let rows = v.get("rows").unwrap().arr();
    // 302.1 belongs to the other precursor: never in this spectrum
    assert!(rows.iter().all(|r| num(r, "mz") != 302.0), "{rows:?}");
    assert_eq!(num(&rows[0], "mz"), 232.0);
    assert_eq!(num(&rows[0], "share"), 100.0);
    assert_eq!(num(&rows[0], "loss_da"), 18.0);
    assert_eq!(rows[0].get("loss_name").unwrap().str(), Some("H2O"));
    assert_eq!(rows[1].get("loss_name").unwrap().str(), Some("CO2"));
    assert_eq!(num(&rows[1], "share"), 50.0);
    let s = v.get("summary").unwrap();
    assert_eq!(num(s, "n_scans"), 33.0);
    let found: Vec<&str> = s
        .get("losses_found")
        .unwrap()
        .arr()
        .iter()
        .map(|x| x.str().unwrap())
        .collect();
    assert_eq!(found, ["H2O", "CO2"]);
    // the evidence of `spectrum get --sum` counts the same scans
    assert_eq!(num(v.get("sum_evidence").unwrap(), "n_scans"), 33.0);
    // the ion counts: 200 cps per ion
    assert!(rows[0].get("counts").unwrap().f64().is_some());
}

#[test]
fn xic_judges_each_product_and_correlates_it_with_the_precursor() {
    let v = route(&format!(
        "op=xic&precursor={P1}&product=232.3,302.1&rt=3.6,4.4"
    ))
    .unwrap();
    let rows = v.get("rows").unwrap().arr();
    assert_eq!(
        rows[0].get("verdict").unwrap().str(),
        Some("peak"),
        "{:?}",
        rows[0]
    );
    assert!(num(&rows[0], "r_to_precursor") > 0.95, "{:?}", rows[0]);
    // the other precursor's product is not in these scans
    assert_eq!(
        rows[1].get("verdict").unwrap().str(),
        Some("nothing"),
        "{:?}",
        rows[1]
    );
    assert!(rows[1].get("r_to_precursor").unwrap().is_null());
    assert_eq!(num(v.get("summary").unwrap(), "products_with_peak"), 1.0);
}

#[test]
fn the_points_of_a_trace_are_those_of_the_precursors_scans_inside_the_window() {
    let q = format!("op=xic&precursor={P1}&product=232.3,206.3&rt=3.6,4.4&da=0.0004");
    let plain = route(&q).unwrap();
    assert!(plain.get("points").is_none());
    let v = route(&format!("{q}&points=1")).unwrap();
    let list = |v: &Value| -> Vec<f64> { v.arr().iter().filter_map(Value::f64).collect() };
    let p = v.get("points").unwrap();
    let rt = list(p.get("rt").unwrap());
    let want: Vec<(f64, f64)> = (0..200)
        .map(|i| (1.0 + i as f64 * 0.03 + 0.01, ions(i)))
        .filter(|(t, _)| *t >= 3.6 && *t <= 4.4)
        .collect();
    assert_eq!(rt.len(), want.len());
    let y: Vec<Vec<f64>> = p.get("y").unwrap().arr().iter().map(list).collect();
    assert_eq!(y.len(), 2);
    for (k, (t, n)) in want.iter().enumerate() {
        assert!((rt[k] - t).abs() < 1e-3);
        assert_eq!((y[0][k], y[1][k]), (n * 400.0, n * 200.0));
    }
    // the MS1 trace of the precursor, then the one of the ion named
    let ms1 = |v: &Value| {
        list(
            v.get("points")
                .unwrap()
                .get("ms1")
                .unwrap()
                .get("y")
                .unwrap(),
        )
    };
    assert!(ms1(&v).iter().any(|&a| a >= 11_000.0));
    let named = route(&format!("{q}&points=1&ion=150.3")).unwrap();
    assert_eq!(num(&named, "ion"), 150.3);
    assert!(ms1(&named).iter().all(|&a| a == 200.0));
}

#[test]
fn an_unknown_precursor_names_the_nearest_and_bad_values_are_refused() {
    let e = route("op=spectrum&precursor=400").unwrap_err();
    assert_eq!(e.key, "err.raw.ms2.precursor");
    assert!(e.to_json().contains("320.1, 250.3"), "{}", e.to_json());
    for q in [
        "op=bad",
        "op=spectrum",
        "op=list&tol=0.5&ppm=5",
        "op=list&rt=5,4",
        "op=spectrum&precursor=250.3&bin=0.2",
        "op=xic&precursor=250.3&rt=3,4",
    ] {
        assert_eq!(route(q).unwrap_err().key, "err.raw.ms2.param", "{q}");
    }
    assert_eq!(
        route("op=xic&precursor=250.3&product=232.3")
            .unwrap_err()
            .key,
        "err.raw.xic.param"
    );
}

#[test]
fn where_gives_the_apex_the_scans_above_the_noise_and_the_ms2_scans() {
    let v = route("op=where&mz=250.3").unwrap();
    let r = &v.get("rows").unwrap().arr()[0];
    assert_eq!(r.get("found").unwrap().bool(), Some(true), "{v:?}");
    // the peak of 30 ions is at 4.0 min: cycle 100 (1.0 + 100 * 0.03), 30 ions x 400
    assert!((num(r, "apex_rt") - 4.0).abs() < 0.05, "{v:?}");
    assert_eq!(num(r, "apex_intensity"), 12000.0);
    assert!(num(r, "n_scans_above") > 5.0 && num(r, "n_scans_above") < 40.0);
    assert_eq!(num(r, "n_ms1_scans"), 200.0);
    // every cycle fragments this precursor, 0.01 min after the MS1 scan: the nearest to the apex is the one of its cycle
    assert_eq!(num(r, "ms2_count"), 200.0);
    assert!((num(r, "ms2_first_rt") - 1.01).abs() < 1e-9);
    assert!((num(r, "ms2_nearest_rt") - num(r, "apex_rt")).abs() <= 0.02);
    let tol = v.get("tolerance").unwrap();
    assert_eq!(tol.get("source").unwrap().str(), Some("unit"));
    assert_eq!(num(tol, "value"), 0.5);
    assert_eq!(
        v.get("summary").unwrap().get("verdict").unwrap().str(),
        Some("found")
    );
}

#[test]
fn where_lists_a_flat_trace_and_an_empty_mass_as_not_found() {
    // 150.3 is a steady 200 in every scan: its top does not pass 3 x the median
    let flat = route("op=where&mz=150.3").unwrap();
    let r = &flat.get("rows").unwrap().arr()[0];
    assert_eq!(r.get("found").unwrap().bool(), Some(false), "{flat:?}");
    assert_eq!(num(r, "ms2_count"), 0.0);
    let none = route("op=where&mz=500&ppm=5").unwrap();
    let r = &none.get("rows").unwrap().arr()[0];
    assert_eq!(r.get("found").unwrap().bool(), Some(false));
    assert!(r.get("apex_rt").unwrap().is_null());
    assert_eq!(num(none.get("tolerance").unwrap(), "value"), 5.0);
    assert_eq!(
        none.get("tolerance").unwrap().get("source").unwrap().str(),
        Some("user")
    );
    // a precursor within 0.05 Da of the second group, found by a narrow tolerance
    let p2 = route("op=where&mz=320.1&tol=0.06").unwrap();
    assert_eq!(num(&p2.get("rows").unwrap().arr()[0], "ms2_count"), 200.0);
    // no MS1 peak there: not found, no apex, and the first MS2 scan stands for the nearest
    let r = &p2.get("rows").unwrap().arr()[0];
    assert_eq!(r.get("found").unwrap().bool(), Some(false));
    assert!(r.get("apex_rt").unwrap().is_null());
    assert!((num(r, "ms2_nearest_rt") - 1.02).abs() < 1e-9, "{r:?}");
    assert_eq!(route("op=where").unwrap_err().key, "err.raw.ms2.param");
}

/// Precursors each close to the next (a dense DDA run) do not chain into one group: no group is wider than twice the tolerance, and each precursor is found.
#[test]
fn a_chain_of_close_precursors_is_cut_into_groups() {
    // 40 precursors 0.3 apart (tolerance 0.5), with a wider step of 0.45 after every fourth
    let mut p = 400.0;
    let ps: Vec<(f64, usize)> = (0..40)
        .map(|i| {
            p += if i % 4 == 0 { 0.45 } else { 0.3 };
            (p, i)
        })
        .collect();
    let tol = Tol::Da(0.5);
    let mut a = 0;
    let mut n = 0;
    while a < ps.len() {
        let b = cut(&ps, a, ps.len(), tol);
        assert!(ps[b - 1].0 - ps[a].0 <= 1.0 + 1e-9);
        assert_eq!(b - a, 4, "cut at the widest step");
        (a, n) = (b, n + 1);
    }
    assert_eq!(n, 10);
}

/// `op=list` on the file of `mzidx` with the analyzer code `an` on every scan.
fn list_on(an: &str) -> Value {
    let idx = mzidx();
    let n = idx.len() as u64;
    let mut ix = Index::open(idx, n).unwrap();
    for s in std::sync::Arc::make_mut(&mut ix.scans) {
        s.an = Some(an.into());
    }
    let q = Query::parse("op=list");
    let t = crate::rawinfo::handle(&mut Routes::new(ix), "/api/rawms2", &q);
    parse(t.unwrap().unwrap().as_bytes()).unwrap()
}

#[test]
fn every_high_resolution_code_of_the_index_groups_in_ppm() {
    for an in ["FTMS", "TOFMS", "ASTMS", "HRMS"] {
        let v = list_on(an);
        let tol = v.get("tolerance").unwrap();
        assert_eq!(tol.get("source").unwrap().str(), Some("analyzer"), "{an}");
        // the two values of the wandering precursor are two ions here
        assert_eq!(v.get("rows").unwrap().arr().len(), 3, "{an}");
    }
    for an in ["ITMS", "TQMS"] {
        assert_eq!(list_on(an).get("rows").unwrap().arr().len(), 2, "{an}");
    }
}
