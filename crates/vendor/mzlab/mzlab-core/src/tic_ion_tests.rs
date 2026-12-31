//! `/api/tic_ion` on invented runs: a strong constant ion and a weaker one that elutes; where nothing elutes; the ends of a run; both resolutions.

use super::{ion_rises, tic_rises, Rise, Zones};
use crate::json::{self, Value};
use crate::mzml::Spectrum;
use crate::mzmlwrite::{Header, MzmlWriter};
use crate::routes::{Query, Routes};

const SCANS: usize = 200;
/// Minutes between two scans.
const STEP: f64 = 0.02;

fn gauss(t: f64, at: f64) -> f64 {
    (-((t - at) / 0.05).powi(2) / 2.0).exp()
}

/// A background ion at 1000 counts with a small ripple, an ion of 600 at 2 min and one of 300 at 0.02 min, the start of the run.
fn run(ions: [f64; 3], analyzer: &str) -> Vec<u8> {
    let mut w = MzmlWriter::new(Vec::new(), &Header::default()).unwrap();
    w.open_spectra(SCANS).unwrap();
    for i in 0..SCANS {
        let t = STEP * i as f64;
        let ripple = [3.0, -5.0, 1.0, 4.0, -2.0, 0.0, -4.0][i % 7];
        let y = [
            1000.0 + ripple,
            600.0 * gauss(t, 2.0),
            300.0 * gauss(t, 0.02),
        ];
        let mut p: Vec<(f64, f64)> = ions.into_iter().zip(y).filter(|p| p.1 > 0.5).collect();
        p.sort_by(|a, b| a.0.total_cmp(&b.0));
        let s = Spectrum {
            index: i,
            id: format!("scan={}", i + 1),
            level: 1,
            rt: t,
            filter: format!("{analyzer} + c ESI Full ms [100.0000-900.0000]"),
            mz: p.iter().map(|p| p.0).collect(),
            intensity: p.iter().map(|p| p.1 as f32).collect(),
            ..Spectrum::default()
        };
        w.spectrum(&s).unwrap();
    }
    w.close_spectra().unwrap();
    w.finish().unwrap()
}

fn ask(file: &[u8], queries: &[&str]) -> Vec<Value> {
    let mut src = file.to_vec();
    let p = crate::upload::prepare(&mut src, file.len() as u64, "run.mzML").unwrap();
    let idx = crate::mzidx::build_mzml_to_vec(&p.table, file, 64 << 20)
        .unwrap()
        .0;
    let n = idx.len() as u64;
    let mut r = Routes::new(crate::idxread::Index::open(idx, n).unwrap());
    queries
        .iter()
        .map(|q| {
            let t = r
                .mzml_route("/api/tic_ion", &Query::parse(q), &mut src)
                .unwrap()
                .unwrap();
            json::parse(t.as_bytes()).unwrap()
        })
        .collect()
}

fn mz(v: &Value) -> Option<f64> {
    v.get("ion").unwrap().get("mz").and_then(Value::f64)
}

#[test]
fn the_ion_that_elutes_is_named_and_not_the_stronger_background() {
    let f = run([300.1234, 412.2345, 251.0505], "FTMS");
    let a = ask(&f, &["rt=2", "rt=2.03", "rt=0", "rt=1", "rt=99"]);
    assert_eq!(mz(&a[0]), Some(412.2345));
    assert_eq!(mz(&a[1]), Some(412.2345));
    assert_eq!(a[0].get("sid").unwrap().f64(), Some(100.0));
    assert!(a[0].get("none").unwrap().is_null());
    // the start of the run has one side only
    assert_eq!(mz(&a[2]), Some(251.0505));
    assert_eq!(a[3].get("none").unwrap().str(), Some("tic"));
    assert_eq!((mz(&a[3]), mz(&a[4])), (None, None));
}

#[test]
fn in_low_resolution_an_ion_is_its_nominal_mass() {
    let f = run([300.1, 412.8, 251.0], "ITMS");
    let a = ask(&f, &["rt=2&hr=0", "rt=1&hr=0"]);
    // 412.8 is the first point of the nominal mass 413
    assert_eq!(mz(&a[0]), Some(412.8));
    assert_eq!(mz(&a[1]), None);
}

#[test]
fn a_level_without_scans_has_no_ion() {
    let f = run([300.1234, 412.2345, 251.0505], "FTMS");
    let a = ask(&f, &["rt=2&level=2"]);
    assert!(a[0].get("rt").unwrap().is_null());
    assert_eq!(a[0].get("none").unwrap().str(), Some("scan"));
}

#[test]
fn the_rise_is_over_the_higher_side() {
    let z = Zones::new(41, 20, 0.1, 0.02);
    assert_eq!(
        (z.left.clone(), z.core.clone(), z.right.clone()),
        (12..16, 19..22, 25..29)
    );
    let mut y = vec![10.0; 41];
    y[19..22].fill(100.0);
    y[25..29].fill(20.0);
    let want = Rise {
        top: 100.0,
        base: 20.0,
        rise: 80.0,
    };
    assert_eq!(ion_rises(&y, 0, &z, 0.0), Some(want));
    // under half the scan noise of the total ion current, or half its own height, it is no peak
    assert_eq!(ion_rises(&y, 0, &z, 161.0), None);
    y[25..29].fill(60.0);
    assert_eq!(ion_rises(&y, 0, &z, 0.0), None);
    assert_eq!(tic_rises(&[5.0; 41], &z), None);
}

#[test]
fn a_run_of_few_scans_does_not_fail() {
    for n in 1..6 {
        for k in 0..n {
            let z = Zones::new(n, k, 0.4, 0.02);
            tic_rises(&vec![1.0; n], &z);
            ion_rises(&vec![1.0; n], 0, &z, 0.0);
        }
    }
}
