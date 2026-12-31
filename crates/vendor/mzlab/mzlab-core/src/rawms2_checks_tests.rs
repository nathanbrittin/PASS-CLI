//! `raw ms2 op=checks` on a made-up file: an MS1 scan with the isotope pattern of an ion formula and a co-isolated ion, and an MS2 scan of its precursor.
use crate::composition::Counts;
use crate::elements::parse_formula;
use crate::idxread::Index;
use crate::isoscore::fine_pattern;
use crate::json::{parse, Value};
use crate::mzml::Spectrum;
use crate::mzmlwrite::{Header, MzmlWriter, SpectrumExtra};
use crate::rawms2::TOL_DA;
use crate::rawms2_checks::{is_own, PURITY_PPM};
use crate::routes::{Query, Routes};

const ION: &str = "C10H15N2O";

fn counts(f: &str) -> Counts {
    parse_formula(f)
        .unwrap()
        .into_iter()
        .map(|(e, n)| (e, n as i64))
        .collect()
}

/// (precursor, file) with `chimeric` adding an ion of the same height 0.4 Da above the precursor and `iso_half` the isolation half-width (m/z)
/// written in the MS2 scan.
fn file_iso(chimeric: bool, iso_half: Option<f64>) -> (f64, Vec<u8>) {
    let (prec, ms1) = peaks_of(chimeric);
    let of_ms2 = SpectrumExtra {
        iso_half,
        ..Default::default()
    };
    (prec, file_of(prec, ms1, false, &of_ms2))
}

type Points = (Vec<f64>, Vec<f32>);

/// (precursor, the peaks of the MS1 scan).
fn peaks_of(chimeric: bool) -> (f64, Points) {
    let pat = fine_pattern(&counts(ION), 1, 0.001).unwrap();
    let prec = pat[0].mz;
    let mut mz: Vec<f64> = pat.iter().map(|p| p.mz).collect();
    let mut y: Vec<f32> = pat.iter().map(|p| (p.rel * 1e4) as f32).collect();
    if chimeric {
        mz.insert(1, prec + 0.4);
        y.insert(1, y[0]);
    }
    (prec, (mz, y))
}

/// The index of an MS1 scan with these points and an MS2 scan of `prec`.
fn file_of(prec: f64, ms1: Points, profile: bool, of_ms2: &SpectrumExtra) -> Vec<u8> {
    let mut w = MzmlWriter::new(
        Vec::new(),
        &Header {
            run: "r".into(),
            ..Default::default()
        },
    )
    .unwrap();
    w.open_spectra(8).unwrap();
    for (k, (level, rt, precursor, mz, y)) in [
        (1u8, 1.0, None, ms1.0, ms1.1),
        (2, 1.01, Some(prec), vec![50.0], vec![100.0]),
    ]
    .into_iter()
    .enumerate()
    {
        w.spectrum_with(
            &Spectrum {
                index: k,
                id: format!("scan={}", k + 1),
                level,
                rt,
                polarity: 1,
                precursor,
                profile: profile && level == 1,
                mz,
                intensity: y,
                ..Default::default()
            },
            &if level == 2 {
                of_ms2.clone()
            } else {
                Default::default()
            },
        )
        .unwrap();
    }
    w.close_spectra().unwrap();
    let b = w.finish().unwrap();
    let mut src = b.clone();
    let p = crate::upload::prepare(&mut src, b.len() as u64, "r.mzML").unwrap();
    crate::mzidx::build_mzml_to_vec(&p.table, &b, 64 << 20)
        .unwrap()
        .0
}

fn route(chimeric: bool, extra: &str) -> Value {
    route_iso(chimeric, None, extra)
}

fn route_iso(chimeric: bool, iso_half: Option<f64>, extra: &str) -> Value {
    let (prec, idx) = file_iso(chimeric, iso_half);
    ask(prec, idx, extra)
}

fn ask(prec: f64, idx: Vec<u8>, extra: &str) -> Value {
    let n = idx.len() as u64;
    let mut r = Routes::new(Index::open(idx, n).unwrap());
    let q = format!("precursor={prec}&{extra}");
    let t = crate::rawinfo::handle(&mut r, "/api/rawchecks", &Query::parse(&q))
        .unwrap()
        .unwrap();
    parse(t.as_bytes()).unwrap()
}

fn row(v: &Value) -> &Value {
    &v.get("rows").unwrap().arr()[0]
}

#[test]
fn a_pure_precursor_has_purity_one_and_the_right_formula_scores_above_a_wrong_one() {
    let v = route(false, &format!("ppm=5&formula={ION},C10H15Cl2N2O"));
    let r = row(&v);
    assert_eq!(r.get("purity").unwrap().f64(), Some(1.0), "{v:?}");
    assert_eq!(r.get("n_chimeric").unwrap().f64(), Some(0.0));
    assert_eq!(r.get("isotope_status").unwrap().str(), Some("ok"));
    let fits = r.get("isotope").unwrap().arr();
    let (a, b) = (
        fits[0].get("score").unwrap().f64().unwrap(),
        fits[1].get("score").unwrap().f64().unwrap(),
    );
    assert!(a > b, "right {a} wrong {b}");
    assert_eq!(
        v.get("summary").unwrap().get("verdict").unwrap().str(),
        Some("pure")
    );
}

#[test]
fn a_wide_window_that_takes_in_the_isotopes_of_the_target_stays_pure() {
    // a window of +-1.5 holds M+1 and M+2 of the target: they are the target itself, not a co-isolated ion
    let v = route_iso(false, Some(1.5), "ppm=5");
    let r = row(&v);
    let p = r.get("purity").unwrap().f64().unwrap();
    assert!(p > 0.999, "{p}");
    assert_eq!(r.get("window_assumed").unwrap().bool(), Some(false));
    // a real co-isolated ion in the same window still counts against it
    let c = route_iso(true, Some(1.5), "ppm=5");
    assert!(row(&c).get("purity").unwrap().f64().unwrap() < 0.6);
}

/// Data-dependent runs isolate the M+1 and M+2 peaks of an ion too, and the file still names the ion itself. A 34S peak read a few ppm low is the ion's own.
#[test]
fn a_34s_peak_with_a_mass_error_is_the_target_itself() {
    let (prec, s34) = (400.2, 1.995_796);
    let half = prec * PURITY_PPM * 1e-6;
    for ppm in [-4.0, 0.0, 4.0] {
        assert!(is_own(s34 + prec * ppm * 1e-6, half, 1, true), "{ppm} ppm");
    }
    // what is no isotope stays foreign, at unit resolution too
    assert!(!is_own(1.98, half, 1, true));
    assert!(!is_own(1.5, TOL_DA, 1, false));
}

#[test]
fn a_co_isolated_ion_makes_the_scan_chimeric() {
    let v = route(true, "ppm=5");
    let r = row(&v);
    let p = r.get("purity").unwrap().f64().unwrap();
    assert!(p < 0.6 && p > 0.4, "{p}");
    assert_eq!(r.get("n_chimeric").unwrap().f64(), Some(1.0));
    assert_eq!(r.get("isotope_status").unwrap().str(), Some("no_formula"));
    assert_eq!(
        v.get("summary").unwrap().get("verdict").unwrap().str(),
        Some("chimeric")
    );
}

#[test]
fn unit_resolution_gives_purity_but_no_isotope_fit() {
    let v = route(false, &format!("formula={ION}"));
    let r = row(&v);
    assert_eq!(r.get("purity").unwrap().f64(), Some(1.0));
    assert_eq!(
        r.get("isotope_status").unwrap().str(),
        Some("low_resolution")
    );
    assert!(r.get("isotope").unwrap().arr()[0]
        .get("score")
        .unwrap()
        .f64()
        .is_none());
}

#[test]
fn a_neutral_formula_with_its_adduct_is_the_same_ion() {
    let a = route(false, "ppm=5&formula=C10H14N2O@[M%2BH]%2B");
    let b = route(false, &format!("ppm=5&formula={ION}"));
    let score = |v: &Value| {
        row(v).get("isotope").unwrap().arr()[0]
            .get("score")
            .unwrap()
            .f64()
    };
    assert!(score(&a).is_some());
    assert_eq!(score(&a), score(&b));
}

/// The points of a profile scan: a Gaussian of 4 mDa sigma for each peak, on a 1 mDa grid with its zeros.
fn as_profile((mz, y): &Points) -> Points {
    let from = mz[0].floor() - 1.0;
    let to = mz[mz.len() - 1] + 1.0;
    (0..((to - from) * 1e3) as usize)
        .map(|i| from + i as f64 * 1e-3)
        .map(|x| {
            let sum: f64 = mz
                .iter()
                .zip(y)
                .map(|(m, h)| f64::from(*h) * libm::exp(-0.5 * ((x - m) / 4e-3).powi(2)))
                .sum();
            (x, if sum < 0.5 { 0.0 } else { sum as f32 })
        })
        .unzip()
}

#[test]
fn a_profile_ms1_gives_the_purity_and_the_isotope_fit_of_its_peaks() {
    let q = format!("ppm=5&formula={ION}");
    let wide = SpectrumExtra {
        iso_half: Some(1.5),
        ..Default::default()
    };
    for chimeric in [false, true] {
        let (prec, ms1) = peaks_of(chimeric);
        let points = as_profile(&ms1);
        let sticks = ask(prec, file_of(prec, ms1, false, &wide), &q);
        let profile = ask(prec, file_of(prec, points, true, &wide), &q);
        let get = |v: &Value| {
            let r = row(v);
            let fit = r.get("isotope").unwrap().arr()[0].get("score").unwrap();
            (r.get("purity").unwrap().f64().unwrap(), fit.f64().unwrap())
        };
        let (a, b) = (get(&sticks), get(&profile));
        assert!((a.0 - b.0).abs() < 0.02, "purity {a:?} {b:?}");
        assert!((a.1 - b.1).abs() < 0.05, "fit {a:?} {b:?}");
    }
}

/// The isotopes of a doubly charged ion are half a unit apart; the charge is the one the file gives.
#[test]
fn the_isotopes_of_a_doubly_charged_precursor_are_its_own() {
    let prec = 512.4;
    let half = crate::elements::C13_STEP / 2.0;
    let mz: Vec<f64> = (0..4).map(|k| prec + f64::from(k) * half).collect();
    let y = vec![100.0, 60.0, 25.0, 8.0];
    let purity = |charge: Option<i32>, extra: &str| {
        let of_ms2 = SpectrumExtra {
            precursors: vec![crate::mzmlwrite::Precursore {
                selected_mz: Some(prec),
                iso_target: Some(prec),
                iso_lower: Some(1.1),
                iso_upper: Some(1.1),
                charge,
                ..Default::default()
            }],
            ..Default::default()
        };
        let v = ask(
            prec,
            file_of(prec, (mz.clone(), y.clone()), false, &of_ms2),
            extra,
        );
        row(&v).get("purity").unwrap().f64().unwrap()
    };
    assert_eq!(purity(Some(2), "ppm=5"), 1.0);
    assert_eq!(purity(None, "ppm=5&z=2"), 1.0);
    // with no charge said the ion is read as singly charged
    assert!(purity(None, "ppm=5") < 0.75);
}

/// A peak with a scan of M+1 at its apex and scans of M beside it, then a second peak of the same m/z.
fn cycle(windows: &[(f64, f64)]) -> (f64, Vec<u8>) {
    let (prec, (mz, y)) = peaks_of(false);
    let height = [0.1, 0.5, 1.0, 0.6, 0.1, 0.0, 0.0, 0.8, 1.5, 0.8];
    let mut w = MzmlWriter::new(Vec::new(), &Header::default()).unwrap();
    w.open_spectra(2 * height.len()).unwrap();
    for (i, h) in height.iter().enumerate() {
        let rt = 5.0 + 0.02 * i as f64;
        let of = |level: u8, rt: f64| Spectrum {
            index: 2 * i + usize::from(level) - 1,
            id: format!("scan={}", 2 * i + usize::from(level)),
            level,
            rt,
            polarity: 1,
            ..Default::default()
        };
        let ms1 = Spectrum {
            mz: mz.clone(),
            intensity: y.iter().map(|v| v * *h as f32).collect(),
            ..of(1, rt)
        };
        w.spectrum(&ms1).unwrap();
        let Some((from, to)) = windows.get(i).filter(|x| x.1 > x.0) else {
            continue;
        };
        let ms2 = Spectrum {
            precursor: Some(prec),
            mz: vec![50.0],
            intensity: vec![100.0],
            ..of(2, rt + 0.01)
        };
        let extra = SpectrumExtra {
            precursors: vec![crate::mzmlwrite::Precursore {
                selected_mz: Some(prec),
                iso_target: Some(prec + (from + to) / 2.0),
                iso_lower: Some((to - from) / 2.0),
                iso_upper: Some((to - from) / 2.0),
                charge: Some(1),
                ..Default::default()
            }],
            ..Default::default()
        };
        w.spectrum_with(&ms2, &extra).unwrap();
    }
    w.close_spectra().unwrap();
    let bytes = w.finish().unwrap();
    let p = crate::upload::prepare(&mut bytes.clone(), bytes.len() as u64, "c").unwrap();
    (
        prec,
        crate::mzidx::build_mzml_to_vec(&p.table, &bytes, 64 << 20)
            .unwrap()
            .0,
    )
}

#[test]
fn a_scan_of_m1_names_the_best_scan_of_m_in_its_peak() {
    const M: (f64, f64) = (-0.75, 0.75);
    const M1: (f64, f64) = (0.25, 1.75);
    const NO: (f64, f64) = (0.0, 0.0);
    let isolated = |windows: &[(f64, f64)], at: f64| {
        let (prec, idx) = cycle(windows);
        let v = ask(prec, idx, &format!("ppm=5&rt=4.9,5.3&at={at}"));
        row(&v).get("isolated").unwrap().clone()
    };
    let n = |v: &Value, k: &str| v.get(k).and_then(Value::f64);
    // M at 5.03 (half height) and 5.07; the higher one of the second peak is another ion or an isomer
    let w = [NO, M, M1, M, NO, NO, NO, NO, M, NO];
    let s = isolated(&w, 5.05);
    assert_eq!((n(&s, "isotope"), n(&s, "rt")), (Some(1.0), Some(5.05)));
    assert_eq!(s.get("monoisotopic").unwrap().bool(), Some(false));
    let better = s.get("better").unwrap();
    assert!(n(better, "rt").unwrap() < 5.1, "{better:?}");
    assert!(n(better, "scan").is_some());
    // a scan of M needs none
    let s = isolated(&w, 5.03);
    assert_eq!(n(&s, "isotope"), Some(0.0));
    assert_eq!(s.get("monoisotopic").unwrap().bool(), Some(true));
    assert_eq!(s.get("better"), Some(&Value::Null));
    // the only scan of M is in the other peak
    let s = isolated(&[NO, NO, M1, NO, NO, NO, NO, NO, M, NO], 5.05);
    assert_eq!(s.get("better"), Some(&Value::Null));
    // without `at` the answer has no such member
    let (prec, idx) = cycle(&w);
    assert!(row(&ask(prec, idx, "ppm=5")).get("isolated").is_none());
}
