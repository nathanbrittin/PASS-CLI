//! EMS and EPI scans written the way the instrument writes them (counts x 1000 / step time in ms x reference / fill time) with a known count: the
//! ion scale of `raw xic` and `trace xic` gives that count for a fixed and for a dynamic fill time, whatever `fill_ms` the caller states.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use crate::idxread::Index;
use crate::json::{parse, Value};
use crate::mzml::Spectrum;
use crate::mzmlwrite::{Header, MzmlWriter, SpectrumExtra};
use crate::routes::{Query, Routes};

/// Cps of one ion in a scan filled for `REF`: a mass step of 0.08 ms.
const S: f64 = 12_500.0;
const REF: f64 = 20.0;
/// The times of a dynamic fill; the longest gives the smallest cps per ion.
const DYNAMIC: [f64; 5] = [20.0, 7.3917, 0.5, 133.3333, 41.07];

/// Ions at m/z 250.3 in scan `i`: a peak of 45 ions over five scans.
fn ions(i: usize) -> f64 {
    [5.0, 10.0, 15.0, 10.0, 5.0]
        .get(i.wrapping_sub(85))
        .copied()
        .unwrap_or(0.0)
}

/// The times of a dynamic fill for scans of a steady ion current: the count is the current x the time over `REF`.
const TIMES: [f64; 3] = [20.0, 40.0, 80.0];

/// Scans of one ion current filled for different times, named EMS or EPI as the reader names them: the intensities are those of the current.
fn steady(level: u8, times: [f64; 3]) -> Vec<u8> {
    write(level, |i| {
        let t = times[i % 3];
        (Some(t), t / REF)
    })
}

/// The same ions in every scan, whatever its fill time.
fn file(level: u8, fill: impl Fn(usize) -> Option<f64>) -> Vec<u8> {
    write(level, |i| (fill(i), 1.0))
}

/// 200 scans of `level` every 0.02 min, filled for `fill(i).0` ms (`None`: the file does not say, the scan is scaled for `REF`), each with `fill(i).1` times
/// the ions of `ions` and of two steady masses.
fn write(level: u8, fill: impl Fn(usize) -> (Option<f64>, f64)) -> Vec<u8> {
    let head = Header {
        run: "r".into(),
        ..Default::default()
    };
    let mut w = MzmlWriter::new(Vec::new(), &head).unwrap();
    w.open_spectra(200).unwrap();
    for i in 0..200 {
        let (t, times) = fill(i);
        let cps = |n: f64| (n * times * S * REF / t.unwrap_or(REF)) as f32;
        let s = Spectrum {
            index: i,
            id: format!("scan={}", i + 1),
            level,
            rt: 1.0 + i as f64 * 0.02,
            polarity: 1,
            precursor: (level > 1).then_some(400.0),
            mz: vec![150.3, 190.1, 250.3],
            intensity: vec![
                cps((1 + i % 3) as f64),
                cps((2 + i % 5) as f64),
                cps(ions(i)),
            ],
            ..Default::default()
        };
        let extra = SpectrumExtra {
            fill_ms: t,
            params: vec![(
                "analyst scan type".into(),
                if level > 1 { "EPI" } else { "EMS" }.into(),
            )],
            ..Default::default()
        };
        w.spectrum_with(&s, &extra).unwrap();
    }
    w.close_spectra().unwrap();
    let b = w.finish().unwrap();
    let mut src = b.clone();
    let p = crate::upload::prepare(&mut src, b.len() as u64, "r.mzML").unwrap();
    crate::mzidx::build_mzml_to_vec(&p.table, &b, 64 << 20)
        .unwrap()
        .0
}

fn routes(idx: Vec<u8>) -> Routes<Vec<u8>> {
    let n = idx.len() as u64;
    Routes::new(Index::open(idx, n).unwrap())
}

fn ask(idx: &[u8], path: &str, q: &str) -> Value {
    let mut r = routes(idx.to_vec());
    let t = crate::rawinfo::handle(&mut r, path, &Query::parse(q))
        .unwrap()
        .unwrap();
    parse(t.as_bytes()).unwrap()
}

fn num(v: &Value, k: &str) -> f64 {
    v.get(k).unwrap().f64().unwrap()
}

fn evidence(v: &Value) -> String {
    let c = v.get("ion_scale_choice").unwrap();
    c.get("evidence").unwrap().str().unwrap().to_string()
}

#[test]
fn a_known_count_comes_back_with_a_fixed_and_a_dynamic_fill_time() {
    let dynamic = |i: usize| Some(DYNAMIC[i % 5]);
    for (kind, level) in [("ems", 1u8), ("epi", 2)] {
        for (idx, changes) in [
            (file(level, |_| Some(REF)), false),
            (file(level, |_| None), false),
            (file(level, dynamic), true),
        ] {
            let mut same: Option<Value> = None;
            for fill in ["", "&fill_ms=20", "&fill_ms=3"] {
                let what = format!("{kind} {changes} {fill}");
                let q = format!("ions=1&scan_type={kind}&ms_level={level}{fill}");
                let t = ask(&idx, "/api/xicions", &format!("mz=250.3&tol=0.5&{q}"));
                let scale = t.get("ion_scale").unwrap().clone();
                assert_eq!(scale.get("fill_ref_ms").is_some(), changes, "{what}");
                assert_eq!(scale.get("field").unwrap().str(), Some("ion_quantum"));
                assert!(evidence(&t).contains("a fill_ms given does not change the ions"));
                let got = t.get("traces").unwrap().arr()[0].get("ions").unwrap().arr();
                assert_eq!(got.len(), 200);
                for (i, x) in got.iter().enumerate() {
                    let x = x.f64().unwrap();
                    assert!(
                        (x - ions(i)).abs() < 0.01 * ions(i).max(1.0),
                        "{what} {i}: {x}"
                    );
                }
                match &same {
                    None => same = Some(scale),
                    Some(s) => assert_eq!(*s, scale, "{what}"),
                }
            }
        }
    }
}

/// `raw xic` counts the ions of a window, with `--ions` and without, scan by scan: a longer fill holds more of them for the same intensity.
#[test]
fn a_window_counts_the_ions_of_its_scans_with_and_without_the_ion_scale() {
    for (kind, level) in [("ems", 1u8), ("epi", 2)] {
        for times in [[REF; 3], TIMES] {
            let idx = steady(level, times);
            let want: f64 = (0..200).map(|i| ions(i) * times[i % 3] / REF).sum();
            let changes = times == TIMES;
            for more in ["", "&ions=1", "&ions=1&fill_ms=3"] {
                let what = format!("{kind} {changes} {more}");
                let q = format!("mz=250.3,190.1&rt=2.5,3.0&ms_level={level}{more}");
                let v = ask(&idx, "/api/rawxic", &q);
                let rows = v.get("rows").unwrap().arr();
                let row = &rows[0];
                assert_eq!(num(row, "counts_net"), want, "{what}");
                assert_eq!(row.get("verdict").unwrap().str(), Some("peak"), "{what}");
                // the numbers of the trace itself stay in cps
                assert_eq!(
                    num(row, "height"),
                    num(
                        &ask(&steady(level, [REF; 3]), "/api/rawxic", &q)
                            .get("rows")
                            .unwrap()
                            .arr()[0],
                        "height"
                    )
                );
                // a steady background gives no net count, though its scans hold different numbers of ions
                assert_ne!(
                    rows[1].get("verdict").unwrap().str(),
                    Some("peak"),
                    "{what}"
                );
                let quantum = v.get("ion_quantum").unwrap();
                assert!(
                    (num(quantum, "cps") * times.iter().fold(0.0, |a: f64, b| a.max(*b)) / REF / S
                        - 1.0)
                        .abs()
                        < 1e-6,
                    "{what}"
                );
                assert_eq!(quantum.get("fill_ref_ms").is_some(), changes, "{what}");
                if !more.is_empty() {
                    assert_eq!(num(row, "ions_net"), want, "{what}");
                    assert!(
                        (num(row, "cps_net") - 45.0 * S).abs() < 0.2 * 45.0 * S,
                        "{what}: {row:?}"
                    );
                }
            }
        }
    }
}

/// The filter of `smooth` runs along ions, not along intensities that are worth a different number of ions in each scan.
#[test]
fn a_smoothed_trace_is_the_filter_of_the_ions() {
    let q = "mz=250.3&tol=0.5&ions=1&scan_type=ems&smooth=3";
    let ions_of = |idx: Vec<u8>| -> Vec<f64> {
        let v = ask(&idx, "/api/xicions", q);
        let t = v.get("traces").unwrap().arr()[0].get("ions").unwrap();
        t.arr().iter().map(|x| x.f64().unwrap()).collect()
    };
    let fixed = ions_of(file(1, |_| Some(REF)));
    let dynamic = ions_of(file(1, |i| Some(DYNAMIC[i % 5])));
    assert!(fixed[87] > 0.0);
    for (a, b) in fixed.iter().zip(&dynamic) {
        assert!((a - b).abs() < 0.05, "{a} {b}");
    }
}

/// The time of a mass step can be stated: the scan time shared by the steps of the range, as for a Q1 scan.
#[test]
fn the_step_time_of_a_trap_scan_can_be_stated() {
    // 500 Da in steps of 0.08 Da at 1000 Da/s: 0.08 ms a step
    let q =
        "mz=250.3&rt=2.5,3.0&ions=1&scan_type=ems&scan_s=0.5&step_da=0.08&mass_lo=100&mass_hi=600";
    let v = ask(&file(1, |_| Some(REF)), "/api/rawxic", q);
    let s = v.get("ion_scale").unwrap();
    assert_eq!(s.get("source").unwrap().str(), Some("method"));
    assert_eq!(s.get("agree"), Some(&Value::Bool(true)));
    assert_eq!(num(&v.get("rows").unwrap().arr()[0], "ions_net"), 45.0);
}

/// Times that change and scans without one: no count rather than a wrong one.
#[test]
fn no_ions_are_given_where_the_count_is_not_known() {
    let some = file(1, |i| (i % 7 > 0).then(|| DYNAMIC[i % 5]));
    let v = ask(
        &some,
        "/api/rawxic",
        "mz=250.3&rt=2.5,3.0&ions=1&scan_type=ems",
    );
    assert_eq!(v.get("ion_scale"), Some(&Value::Null));
    let flags = v.get("rows").unwrap().arr()[0].get("flags").unwrap();
    assert!(flags.arr().iter().any(|f| f.str() == Some("no_quantum")));
    assert!(evidence(&v).starts_with("none: "));

    let ems = crate::ionscale::ScanKind::Ems;
    let ask = (Some(ems), Default::default());
    let mut r = routes(some);
    let s = r.file_ion_scale(&ask, 1).unwrap();
    assert!(s.factor.is_none() && s.exposure.is_none());
    assert!(s.members().contains("none: "), "{}", s.members());
    assert!(r.uncounted(1, ems, None).unwrap());
}

/// The area and the height of a peak found in cps, in ions: the area counts each scan with its own time, the height with that of the apex.
#[test]
fn a_peak_in_cps_becomes_the_ions_of_its_scans() {
    let ask = (Some(crate::ionscale::ScanKind::Ems), Default::default());
    for times in [[REF; 3], TIMES] {
        let mut r = routes(steady(1, times));
        let s = r.file_ion_scale(&ask, 1).unwrap();
        assert_eq!(s.exposure.is_some(), times == TIMES);
        let rt: Vec<f64> = (0..200).map(|i| 1.0 + i as f64 * 0.02).collect();
        let y: Vec<f64> = (0..200).map(|i| ions(i) * S).collect();
        let span = (rt[84], rt[90]);
        let (over, apex) = s.exposure.map_or((1.0, 1.0), |e| e.of_peak(&rt, &y, span));
        let sec = s.factor.unwrap().seconds;
        let area = y.iter().sum::<f64>() * 1.2;
        let p =
            crate::quant_ions::peak_ions(&rt, &y, span, area, 15.0 * S, (sec * over, sec * apex));
        let held = |i: usize| ions(i) * times[i % 3] / REF;
        let want: f64 = (0..200).map(held).sum();
        assert!((p.area.unwrap() - want).abs() < 0.02, "{p:?} {want}");
        assert!((p.height - held(87)).abs() < 0.02, "{p:?}");
    }
}

#[path = "ionfill_routes_tests.rs"]
mod routes_tests;
