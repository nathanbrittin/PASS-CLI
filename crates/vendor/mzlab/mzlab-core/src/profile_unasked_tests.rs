//! A high-resolution profile level is held in single precision and the spacing of its points is read from the mzML only when a route has the file at
//! hand. The answers on such a level must not depend on whether its spectrum was asked for before: the ions of the UV peaks and `/api/specpeak`.
//! Invented numbers.
#![allow(clippy::unwrap_used)]

use super::{MsOpts, PeakOpts};
use crate::idxread::Index;
use crate::json::parse;
use crate::mzml::Spectrum;
use crate::mzmlhead::Mzml;
use crate::mzmlwrite::{Header, MzmlWriter};
use crate::routes::{Query, Routes};
use crate::wiff::dad::DadData;

const APEX: f64 = 3.0;

fn bell(t: f64, half: f64) -> f64 {
    (-(t / half).powi(2)).exp()
}

/// 120 Orbitrap profile survey scans (0.05 min apart, points every 0.004 around m/z 250 and 400): the ion at 250.1 rises at 3 min, 400.2 is flat.
fn profile_file() -> Vec<u8> {
    let mz: Vec<f64> = [250.0, 400.0]
        .iter()
        .flat_map(|a| (0..100).map(move |i| a + f64::from(i) * 0.004))
        .collect();
    survey(&mz, true)
}

/// The same run saved as centroids: two ions per scan.
fn centroid_file() -> Vec<u8> {
    survey(&[250.1, 400.2], false)
}

fn survey(mz: &[f64], profile: bool) -> Vec<u8> {
    let mut w = MzmlWriter::new(Vec::new(), &Header::default()).unwrap();
    w.open_spectra(120).unwrap();
    for k in 0..120 {
        let rt = 0.05 * k as f64;
        let rise = 9000.0 * bell(rt - APEX, 0.15);
        let intensity = mz
            .iter()
            .map(|&m| (10.0 + rise * bell(m - 250.1, 0.01) + 500.0 * bell(m - 400.2, 0.01)) as f32)
            .collect();
        w.spectrum(&Spectrum {
            index: k,
            id: format!("controllerType=0 controllerNumber=1 scan={}", k + 1),
            level: 1,
            rt,
            polarity: 1,
            profile,
            filter: format!(
                "FTMS + {} ESI Full ms [100.0000-1000.0000]",
                if profile { "p" } else { "c" }
            ),
            mz: mz.to_vec(),
            intensity,
            ..Default::default()
        })
        .unwrap();
    }
    w.close_spectra().unwrap();
    w.finish().unwrap()
}

fn opened(b: &[u8]) -> Routes<Vec<u8>> {
    let mut src = b.to_vec();
    let p = crate::upload::prepare(&mut src, b.len() as u64, "p.mzML").unwrap();
    let idx = crate::mzidx::build_mzml_to_vec(&p.table, b, 64 << 20)
        .unwrap()
        .0;
    let n = idx.len() as u64;
    Routes::new(Index::open(idx, n).unwrap())
}

fn single_precision(r: &Routes<Vec<u8>>) -> bool {
    r.idx.sections[r.idx.section_of(1, None).unwrap()].f4
}

/// The spectrum of the scan at the apex, asked as the page asks it: from here on the engine knows the spacing.
fn show(r: &mut Routes<Vec<u8>>, b: &[u8]) {
    let q = Query::parse("rt0=3&rt1=3&level=1");
    assert!(r
        .mzml_route("/api/spectrum", &q, &mut b.to_vec())
        .unwrap()
        .is_some());
}

/// One UV peak at 3 min with its maximum at 260 nm.
fn uv() -> DadData {
    let time_min: Vec<f64> = (0..301).map(|i| f64::from(i) * 0.02).collect();
    let wavelengths_nm: Vec<f64> = (0..51).map(|j| 200.0 + 4.0 * f64::from(j)).collect();
    let matrix_mau: Vec<f32> = time_min
        .iter()
        .flat_map(|&t| {
            wavelengths_nm
                .iter()
                .map(move |&w| (100.0 * bell(t - APEX, 0.1) * bell(w - 260.0, 20.0)) as f32)
        })
        .collect();
    let twc_mau = matrix_mau
        .chunks(51)
        .map(|r| f64::from(r.iter().sum::<f32>()))
        .collect();
    DadData {
        duration_min: 6.0,
        twc_mau,
        wl_start_nm: 200.0,
        wl_stop_nm: 400.0,
        wl_step_nm: 4.0,
        time_min,
        wavelengths_nm,
        matrix_mau,
    }
}

#[test]
fn the_ions_of_a_uv_peak_are_there_before_any_spectrum_was_shown() {
    let b = profile_file();
    assert!(single_precision(&opened(&b)));
    uv_ions_unasked(&b);
}

/// The index alone does not answer one scan of such a file: every UV peak used to come back with no ions.
#[test]
fn the_ions_of_a_uv_peak_are_there_in_a_centroid_file() {
    uv_ions_unasked(&centroid_file());
}

fn uv_ions_unasked(b: &[u8]) {
    let mo = MsOpts {
        offset: Some(0.0),
        ..Default::default()
    };
    let ask = |r: &mut Routes<Vec<u8>>| {
        r.pda_peaks(
            &mut Mzml::new(b.to_vec(), b.len() as u64),
            &[],
            &uv(),
            &PeakOpts::default(),
            &mo,
        )
        .unwrap()
    };
    let mut r = opened(b);
    let first = ask(&mut r);
    let v = parse(first.as_bytes()).unwrap();
    let ions = v.get("peaks").unwrap().arr()[0].get("ions").unwrap().arr();
    let top = ions
        .first()
        .and_then(|i| i.get("mz"))
        .and_then(|m| m.f64())
        .unwrap();
    assert!((top - 250.1).abs() < 0.01, "{first}");
    show(&mut r, b);
    assert_eq!(ask(&mut r), first);
}

#[test]
fn the_automatic_peak_is_the_same_before_and_after_its_spectrum_was_shown() {
    let b = profile_file();
    let mut r = opened(&b);
    let q = Query::parse("rt0=2&rt1=4&level=1");
    let first = r.spec_peak_route(&q).unwrap().unwrap();
    assert!(first.contains(",250.1,"), "{first}");
    show(&mut r, &b);
    assert_eq!(r.spec_peak_route(&q).unwrap().unwrap(), first);
}
