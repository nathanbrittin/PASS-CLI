//! Tests of `isofit`: spectra built from the pattern itself (invented formulas), so every difference asked of the comparison is known: a raised
//! M+2, a peak the formula does not explain, a missing M, a shifted unit-resolution profile, a high-resolution scan, and the refused requests.

use super::*;
use crate::ionpattern::unit_pattern;
use crate::isofit_json::{fit_text, read};
use crate::json::{parse, Value};

const CL2: &str = "C10H12Cl2N2O";

/// The sticks of an ion at unit resolution as centroid points, `counts` per 1 %.
fn unit_points(formula: &str, counts: f64) -> (Vec<f64>, Vec<f64>) {
    let (n, z) = ion_counts(formula, "[M+H]+").unwrap();
    let st = unit_pattern(&n, z).unwrap();
    (
        st.iter().map(|s| s.mz).collect(),
        st.iter().map(|s| s.rel * counts).collect(),
    )
}

fn request(formula: &str, mz: &[f64], y: &[f64], more: &str) -> String {
    format!("{{\"formula\":\"{formula}\",\"adduct\":\"[M+H]+\",\"mz\":{mz:?},\"y\":{y:?}{more}}}")
}

fn doc(text: &str) -> Value {
    parse(fit_text(text).unwrap().as_bytes()).unwrap()
}

fn num(v: &Value, path: &[&str]) -> f64 {
    path.iter().fold(v, |v, k| v.get(k).unwrap()).f64().unwrap()
}

fn stick(v: &Value, off: f64) -> &Value {
    let all = v.get("sticks").unwrap().arr().iter();
    all.clone()
        .find(|s| s.get("off").unwrap().f64() == Some(off))
        .unwrap()
}

#[test]
fn a_spectrum_that_is_the_pattern_fits_with_no_difference() {
    for formula in ["C12H17N3O2", CL2, "C8H9BrN2O"] {
        let (mz, y) = unit_points(formula, 1000.0);
        let d = doc(&request(formula, &mz, &y, ""));
        assert_eq!(d.get("schema").unwrap().str(), Some("iso-fit/1"));
        assert_eq!(
            d.get("kind").unwrap().get("value").unwrap().str(),
            Some("centroid")
        );
        let sticks = d.get("sticks").unwrap().arr();
        assert!(sticks.len() >= 3, "{formula}");
        for s in sticks {
            assert_eq!(s.get("found").unwrap().bool(), Some(true));
            assert!(num(s, &["d_rel"]).abs() < 1e-6 && num(s, &["d_mz_da"]).abs() < 1e-6);
        }
        assert!((num(&d, &["scale", "factor"]) - 1000.0).abs() < 1e-6);
        assert!((num(&d, &["score", "value"]) - 1.0).abs() < 1e-9);
        assert!(
            d.get("warnings").unwrap().arr().is_empty()
                && d.get("unexplained").unwrap().arr().is_empty()
        );
        // the window: 1.5 Da each side of the sticks kept, and the top of the cluster
        let first = num(&sticks[0], &["mz_theo"]);
        assert!((num(&d, &["window", "mz0"]) - (first - 1.5)).abs() < 1e-4);
        assert!((num(&d, &["window", "y_top"]) - 100_000.0).abs() < 1e-6);
    }
}

#[test]
fn a_raised_m2_is_the_difference_on_the_scale_of_m() {
    let (mz, mut y) = unit_points(CL2, 500.0);
    let (n, z) = ion_counts(CL2, "[M+H]+").unwrap();
    let i2 = unit_pattern(&n, z)
        .unwrap()
        .iter()
        .position(|s| s.off == 2)
        .unwrap();
    y[i2] *= 1.3;
    let d = doc(&request(CL2, &mz, &y, ",\"scale\":\"mono\""));
    assert_eq!(
        d.get("scale").unwrap().get("how").unwrap().str(),
        Some("mono")
    );
    assert!((num(stick(&d, 2.0), &["d_rel_pct"]) - 30.0).abs() < 0.01);
    assert!(num(stick(&d, 0.0), &["d_rel"]).abs() < 1e-6);
    // the least-squares scale spreads the same excess over the sticks, and the score falls below the perfect one
    let f = doc(&request(CL2, &mz, &y, ""));
    assert_eq!(
        f.get("scale").unwrap().get("how").unwrap().str(),
        Some("fit")
    );
    assert!(num(stick(&f, 2.0), &["d_rel_pct"]) > 0.0 && num(stick(&f, 0.0), &["d_rel_pct"]) < 0.0);
    assert!(num(&f, &["score", "value"]) < 0.99);
}

#[test]
fn a_peak_no_stick_takes_is_unexplained_and_lowers_the_score() {
    let (mut mz, mut y) = unit_points("C12H17N3O2", 1000.0);
    let clean = num(
        &doc(&request("C12H17N3O2", &mz, &y, "")),
        &["score", "value"],
    );
    // between M+1 and M+2, 40 % of M: more than 0.5 Da from both
    mz.push(mz[1] + 0.55);
    y.push(40_000.0);
    let d = doc(&request("C12H17N3O2", &mz, &y, ",\"tol_da\":0.3"));
    let un = d.get("unexplained").unwrap().arr();
    assert_eq!(un.len(), 1);
    assert!((num(&un[0], &["rel"]) - 40.0).abs() < 0.01);
    assert!(num(&d, &["score", "value"]) < clean);
}

#[test]
fn a_missing_m_is_a_warning_and_the_other_sticks_are_still_compared() {
    let (mz, y) = unit_points(CL2, 1000.0);
    let d = doc(&request(CL2, &mz[1..], &y[1..], ""));
    assert_eq!(stick(&d, 0.0).get("found").unwrap().bool(), Some(false));
    assert!(stick(&d, 0.0).get("rel_obs").unwrap().is_null());
    assert_eq!(stick(&d, 2.0).get("found").unwrap().bool(), Some(true));
    let w = d.get("warnings").unwrap().arr();
    assert_eq!(w[0].get("key").unwrap().str(), Some("warn.iso.fit.noMono"));
    // no point at all in the window: nothing found, both warnings, still an answer
    let e = doc(&request(CL2, &[50.0], &[10.0], ""));
    assert_eq!(e.get("warnings").unwrap().arr().len(), 2);
    assert_eq!(num(&e, &["score", "found"]), 0.0);
    assert_eq!(
        e.get("scale").unwrap().get("how").unwrap().str(),
        Some("window_top")
    );
}

/// Gaussian peaks of the given full width at half height on a grid of `step` Da, each stick moved by `shift`.
fn profile(sticks: &[(f64, f64)], fwhm: f64, step: f64, shift: f64) -> (Vec<f64>, Vec<f64>) {
    let (lo, hi) = (
        sticks[0].0 - 3.0 * fwhm,
        sticks[sticks.len() - 1].0 + 3.0 * fwhm,
    );
    let sg = fwhm / 2.354_820_045;
    let n = ((hi - lo) / step) as usize;
    let mz: Vec<f64> = (0..=n).map(|i| lo + step * i as f64).collect();
    let y = mz
        .iter()
        .map(|m| {
            let at = |s: &(f64, f64)| s.1 * (-0.5 * ((m - s.0 - shift) / sg).powi(2)).exp();
            sticks.iter().map(at).sum()
        })
        .collect();
    (mz, y)
}

#[test]
fn a_unit_resolution_profile_is_read_from_its_spacing_and_keeps_its_mass_shift() {
    let (smz, sy) = unit_points("C8H9BrN2O", 200.0);
    let sticks: Vec<(f64, f64)> = smz.into_iter().zip(sy).collect();
    let (mz, y) = profile(&sticks, 0.7, 0.1, 0.2);
    let d = doc(&request("C8H9BrN2O", &mz, &y, ""));
    let kind = d.get("kind").unwrap();
    assert_eq!(kind.get("value").unwrap().str(), Some("profile"));
    assert_eq!(kind.get("source").unwrap().str(), Some("spacing"));
    // the width of the highest peak, read from its flanks at half height (0.1 Da between points)
    let w = num(kind, &["fwhm_da"]);
    assert!((w - 0.7).abs() < 0.03, "{w}");
    for off in [0.0, 2.0] {
        let s = stick(&d, off);
        assert_eq!(s.get("found").unwrap().bool(), Some(true));
        // the pattern is not moved onto the peak: the shift of the scale is the answer
        assert!(
            (num(s, &["d_mz_da"]) - 0.2).abs() < 0.03,
            "{}",
            num(s, &["d_mz_da"])
        );
    }
    // 79Br and 81Br: two sticks of nearly the same height, compared within a few points
    assert!(num(stick(&d, 2.0), &["d_rel"]).abs() < 3.0);
    // told to be centroids, the same points are hundreds of peaks: the caller's word wins
    let c = doc(&request("C8H9BrN2O", &mz, &y, ",\"kind\":\"centroid\""));
    assert_eq!(
        c.get("kind").unwrap().get("source").unwrap().str(),
        Some("given")
    );
    assert!(!c.get("unexplained").unwrap().arr().is_empty());
    assert!(
        c.get("kind")
            .unwrap()
            .get("fwhm_da")
            .unwrap()
            .f64()
            .is_none(),
        "no width for centroids"
    );
}

#[test]
fn high_resolution_compares_in_ppm_and_merges_at_the_resolving_power() {
    let (n, z) = ion_counts(CL2, "[M+H]+").unwrap();
    let p = Params {
        width: Width::R200(60_000.0),
        ..Params::defaults(true)
    };
    let st = super::sticks(&n, z, &p).unwrap();
    // every stick 2 ppm high
    let mz: Vec<f64> = st.iter().map(|s| s.mz * (1.0 + 2e-6)).collect();
    let y: Vec<f64> = st.iter().map(|s| s.rel * 300.0).collect();
    let d = doc(&request(CL2, &mz, &y, ",\"mode\":\"hr\",\"r200\":60000"));
    for s in d.get("sticks").unwrap().arr() {
        assert!((num(s, &["d_mz_ppm"]) - 2.0).abs() < 0.02);
        assert!(num(s, &["d_rel"]).abs() < 1e-6);
    }
    assert!((num(&d, &["window", "mz0"]) - (st[0].mz - 0.5)).abs() < 1e-4);
    // the fine structure (r200 = 0) has more sticks than the merged pattern at a low resolving power
    let fine = doc(&request(
        CL2,
        &mz,
        &y,
        ",\"mode\":\"hr\",\"r200\":0,\"min_rel\":0.05",
    ));
    let low = doc(&request(
        CL2,
        &mz,
        &y,
        ",\"mode\":\"hr\",\"r200\":5000,\"min_rel\":0.05",
    ));
    assert!(fine.get("sticks").unwrap().arr().len() > low.get("sticks").unwrap().arr().len());
    // outside 5 ppm nothing is found
    let far: Vec<f64> = st.iter().map(|s| s.mz * (1.0 + 20e-6)).collect();
    let none = doc(&request(CL2, &far, &y, ",\"mode\":\"hr\",\"r200\":60000"));
    assert_eq!(num(&none, &["score", "found"]), 0.0);
}

#[test]
fn a_high_resolution_profile_takes_the_centroid_of_each_peak() {
    let (n, z) = ion_counts("C12H17N3O2", "[M+H]+").unwrap();
    let p = Params {
        width: Width::R200(30_000.0),
        ..Params::defaults(true)
    };
    let st = super::sticks(&n, z, &p).unwrap();
    let sticks: Vec<(f64, f64)> = st.iter().map(|s| (s.mz, s.rel * 50.0)).collect();
    let fwhm = p.width.at(st[0].mz).unwrap();
    let (mz, y) = profile(&sticks, fwhm, fwhm / 6.0, 0.0);
    let d = doc(&request(
        "C12H17N3O2",
        &mz,
        &y,
        ",\"mode\":\"hr\",\"r200\":30000",
    ));
    assert_eq!(
        d.get("kind").unwrap().get("value").unwrap().str(),
        Some("profile")
    );
    for s in d.get("sticks").unwrap().arr() {
        assert_eq!(s.get("found").unwrap().bool(), Some(true));
        assert!(num(s, &["d_mz_ppm"]).abs() < 1.0);
    }
}

#[test]
fn a_bad_request_names_what_is_wrong() {
    let key = |text: &str| read(text).err().map(|e| e.key);
    let ok = request("C12H17N3O2", &[236.1], &[10.0], "");
    assert!(read(&ok).is_ok());
    for (more, want) in [
        (",\"nope\":1", "err.iso.fit.param"),
        (",\"mode\":\"low\"", "err.iso.fit.value"),
        (",\"min_rel\":0", "err.iso.fit.value"),
        (",\"r200\":60000", "err.iso.fit.value"),
        (
            ",\"mode\":\"hr\",\"r200\":1,\"width_da\":0.01",
            "err.iso.fit.value",
        ),
    ] {
        assert_eq!(
            key(&request("C12H17N3O2", &[236.1], &[10.0], more)),
            Some(want),
            "{more}"
        );
    }
    assert_eq!(
        key("{\"adduct\":\"[M+H]+\",\"mz\":[],\"y\":[]}"),
        Some("err.iso.fit.ion")
    );
    assert_eq!(
        key("{\"formula\":\"C\",\"adduct\":\"[M+H]+\",\"mz\":[1],\"y\":[]}"),
        Some("err.iso.fit.input")
    );
    assert_eq!(key("not json"), Some("err.iso.fit.input"));
    // the points of `spectrum get` are read as they are
    let pts =
        "{\"formula\":\"C12H17N3O2\",\"adduct\":\"[M+H]+\",\"points\":[[236.14,5],[237.14,1]]}";
    assert_eq!(read(pts).unwrap().mz, vec![236.14, 237.14]);
    assert_eq!(
        fit_text(&request("C12H17N3O2", &[1.0], &[1.0], "").replace("[M+H]+", "[M+Q]+"))
            .unwrap_err()
            .key,
        "err.adduct.unknown"
    );
}

#[test]
fn the_csv_table_holds_the_numbers_of_the_answer_and_the_citation() {
    let (mz, y) = ([236.1397, 237.1425, 236.9], [5000.0, 690.0, 400.0]);
    let more = ",\"mode\":\"hr\",\"tol_ppm\":8,\"min_rel\":0.5";
    let json: serde_json::Value =
        serde_json::from_str(&fit_text(&request("C12H17N3O2", &mz, &y, more)).unwrap()).unwrap();
    let csv = fit_text(&request(
        "C12H17N3O2",
        &mz,
        &y,
        &format!("{more},\"format\":\"csv\",\"label\":\"run 1, RT 6.2\""),
    ))
    .unwrap();
    let lines: Vec<&str> = csv.lines().collect();
    assert!(lines[0].starts_with("stick,mz_theoretical,mz_observed,"));
    let s0 = &json["sticks"][0];
    assert_eq!(
        lines[1],
        format!(
            "M,{},{},{},{},{},{},{},yes",
            s0["mz_theo"],
            s0["mz_obs"],
            s0["d_mz_da"],
            s0["d_mz_ppm"],
            s0["rel_theo"],
            s0["rel_obs"],
            s0["d_rel"]
        )
    );
    assert!(lines.iter().any(|l| l.starts_with("unexplained,,236.9,")));
    assert!(lines.contains(&format!("score,{}", json["score"]["value"]).as_str()));
    assert!(lines.contains(&"spectrum,\"run 1, RT 6.2\""));
    assert!(lines.last().unwrap().contains("mzLab") && lines.last().unwrap().contains("DOI"));
    let bad = fit_text(&request("C12H17N3O2", &mz, &y, ",\"format\":\"xls\""));
    assert_eq!(bad.unwrap_err().key, "err.iso.fit.value");
}

#[test]
fn the_unit_sticks_are_the_ones_of_ion_pattern() {
    // one convolution (the fine structure) serves both resolutions: summed per nominal mass it must give the pattern `ion pattern` computes
    let mut p = Params::defaults(false);
    p.min_rel = 0.05;
    for formula in [
        "C12H17N3O2",
        CL2,
        "C8H9Br2NS",
        "C6H13O9PS2",
        "C7H5Cl3FIO",
        "C14H9Br4KO2",
        "C18H35NaO2S3",
        "C60H98N16O22",
    ] {
        for adduct in ["[M+H]+", "[M+2H]2+", "[M-H]-"] {
            let (n, z) = ion_counts(formula, adduct).unwrap();
            let (ours, theirs) = (sticks(&n, z, &p).unwrap(), unit_pattern(&n, z).unwrap());
            assert_eq!(ours.len(), theirs.len(), "{formula} {adduct}");
            for (a, b) in ours.iter().zip(&theirs) {
                assert_eq!(a.off, b.off, "{formula} {adduct}");
                assert!(
                    (a.mz - b.mz).abs() < 2e-6,
                    "{formula} {adduct} M+{}: {} {} against {} {}",
                    a.off,
                    a.mz,
                    a.rel,
                    b.mz,
                    b.rel
                );
                assert!(
                    (a.rel - b.rel).abs() < 2e-4,
                    "{formula} {adduct} M+{}: {} {} against {} {}",
                    a.off,
                    a.mz,
                    a.rel,
                    b.mz,
                    b.rel
                );
            }
        }
    }
}
