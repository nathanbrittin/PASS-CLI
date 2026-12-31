//! Tests of the other answers of `isofit`: the `.xlsx` workbook holds the numbers of the CSV as numbers, the SVG figure the numbers of the
//! table, and a batch is the single comparisons row by row. Invented formulas and points.

use crate::isofit_json::{fit_bytes, fit_text};
use crate::json::parse;

const PTS: &str = "\"points\":[[236.14,5000],[237.143,700],[238.146,60],[240.1,300]]";
const ION: &str = "\"formula\":\"C12H17N3O2\",\"adduct\":\"[M+H]+\"";

fn req(more: &str) -> String {
    format!("{{{PTS},{ION}{more}}}")
}

#[test]
fn the_workbook_holds_the_rows_of_the_csv_as_numbers() {
    let csv = fit_text(&req(",\"format\":\"csv\",\"label\":\"a & b\"")).unwrap();
    let x = fit_bytes(&req(",\"format\":\"xlsx\",\"label\":\"a & b\"")).unwrap();
    assert!(x.starts_with(b"PK\x03\x04"));
    // stored parts: the sheet text is in the archive as it is
    let s = String::from_utf8_lossy(&x);
    let m = csv.lines().nth(1).unwrap();
    assert!(m.starts_with("M,236.13935,236.14,"), "{m}");
    assert!(
        s.contains("<c r=\"B2\"><v>236.13935</v></c><c r=\"C2\"><v>236.14</v></c>"),
        "{s}"
    );
    assert!(
        s.contains("<c r=\"A1\" s=\"1\" t=\"inlineStr\"><is><t xml:space=\"preserve\">stick</t>")
    );
    assert!(
        s.contains("<sheet name=\"Isotope comparison\"") && s.contains("<sheet name=\"Facts\"")
    );
    assert!(s.contains("a &amp; b") && s.contains(&crate::cite::text()));
    // the same bytes every time (fixed date in the archive)
    assert_eq!(
        x,
        fit_bytes(&req(",\"format\":\"xlsx\",\"label\":\"a & b\"")).unwrap()
    );
    // a workbook is not text: `fit_text` refuses it
    assert_eq!(
        fit_text(&req(",\"format\":\"xlsx\"")).unwrap_err().key,
        "err.iso.fit.value"
    );
}

#[test]
fn the_figure_shows_the_numbers_of_the_table() {
    let doc = parse(fit_text(&req("")).unwrap().as_bytes()).unwrap();
    let svg = fit_text(&req(",\"format\":\"svg\",\"label\":\"run 1\"")).unwrap();
    assert!(svg.starts_with("<svg ") && svg.ends_with("</svg>\n"));
    assert!(
        svg.contains(&crate::cite::svg_metadata()),
        "citation metadata"
    );
    let score = doc
        .get("score")
        .unwrap()
        .get("value")
        .unwrap()
        .f64()
        .unwrap();
    let two = format!("{:.2}", score);
    assert!(
        svg.contains(&format!("Score {two} (3 of 3 sticks found)")),
        "{svg}"
    );
    // M+1: theoretical 14.358 %, observed 14.007 %: the overlay's rounding
    assert!(svg.contains("M+1 14% · 14% · Δ\u{2212}0.4"), "{svg}");
    assert!(svg.contains("Spectrum: run 1") && svg.contains("C12H17N3O2 [M+H]+"));
    // three hollow sticks, the measured sticks as lines
    assert_eq!(
        svg.matches("fill=\"none\" stroke=\"#0072B2\"").count(),
        4,
        "three sticks and the key"
    );
}

#[test]
fn a_batch_is_the_single_comparisons_row_by_row() {
    let b = format!(
        "{{\"adduct\":\"[M+H]+\",\"formula\":\"C12H17N3O2; C12H15N3O2\",\"spectra\":[{{\"label\":\"one\",{PTS}}},{{\"label\":\"two\",\"mz\":[236.14],\"y\":[10]}}]}}"
    );
    let v = parse(fit_text(&b).unwrap().as_bytes()).unwrap();
    assert_eq!(v.get("schema").unwrap().str(), Some("iso-fit-batch/1"));
    let rows = v.get("rows").unwrap().arr();
    assert_eq!(rows.len(), 4);
    let single = parse(fit_text(&req("")).unwrap().as_bytes()).unwrap();
    let r0 = &rows[0];
    assert_eq!(r0.get("spectrum").unwrap().str(), Some("one"));
    assert_eq!(r0.get("formula").unwrap().str(), Some("C12H17N3O2"));
    assert_eq!(
        r0.get("score").unwrap().f64(),
        single.get("score").unwrap().get("value").unwrap().f64()
    );
    assert_eq!(
        r0.get("d_mz_da").unwrap().f64(),
        single.get("sticks").unwrap().arr()[0]
            .get("d_mz_da")
            .unwrap()
            .f64()
    );
    assert_eq!(rows[3].get("spectrum").unwrap().str(), Some("two"));
    let csv = fit_text(&b.replace("{\"adduct\"", "{\"format\":\"csv\",\"adduct\"")).unwrap();
    assert_eq!(
        csv.lines().take_while(|l| !l.is_empty()).count(),
        5,
        "{csv}"
    );
    assert!(csv.contains("\nrows,4\n"));
    // one figure is one comparison
    let svg = b.replace("{\"adduct\"", "{\"format\":\"svg\",\"adduct\"");
    assert_eq!(fit_text(&svg).unwrap_err().key, "err.iso.fit.value");
    // a spectrum of the list with a member it does not know
    let bad = b.replace("\"label\":\"two\"", "\"label\":\"two\",\"rt\":3");
    assert_eq!(fit_text(&bad).unwrap_err().key, "err.iso.fit.param");
}

/// Centroid points of the unit pattern of an ion, `counts` per 1 %, the peaks above `clip` flattened to it (a saturated detector).
fn clipped(formula: &str, adduct: &str, counts: f64, clip: f64) -> String {
    let (n, z) = crate::isofit::ion_of(formula, adduct).unwrap();
    let st = crate::ionpattern::unit_pattern(&n, z).unwrap();
    let pts: Vec<String> = st
        .iter()
        .map(|s| format!("[{},{}]", s.mz, (s.rel * counts).min(clip)))
        .collect();
    format!("\"points\":[{}]", pts.join(","))
}

#[test]
fn a_saturated_monoisotopic_peak_is_flagged_and_left_out_of_the_scale() {
    let pts = clipped("C10H12Cl2N2O", "[M+H]+", 1000.0, 80_000.0);
    let base = format!("{{{pts},\"formula\":\"C10H12Cl2N2O\",\"adduct\":\"[M+H]+\"");
    let plain = parse(fit_text(&format!("{base}}}")).unwrap().as_bytes()).unwrap();
    let sat = parse(
        fit_text(&format!("{base},\"saturation\":80000}}"))
            .unwrap()
            .as_bytes(),
    )
    .unwrap();
    let m = |v: &crate::json::Value, k: &str| v.get("sticks").unwrap().arr()[0].get(k).cloned();
    // without the flag the clipped M drags the whole scale down (every other stick reads high); with it the scale is the true one
    let f0 = plain
        .get("scale")
        .unwrap()
        .get("factor")
        .unwrap()
        .f64()
        .unwrap();
    assert!(f0 < 900.0, "{f0}");
    assert!(m(&plain, "d_rel").unwrap().f64().unwrap() < 0.0);
    assert!(
        m(&plain, "saturated").is_none(),
        "no flag without `saturation`: the bytes of before"
    );
    assert_eq!(m(&sat, "saturated").unwrap().bool(), Some(true));
    let factor = sat
        .get("scale")
        .unwrap()
        .get("factor")
        .unwrap()
        .f64()
        .unwrap();
    assert!((factor - 1000.0).abs() < 1e-6, "{factor}");
    let score = sat.get("score").unwrap();
    assert!((score.get("intensity").unwrap().f64().unwrap() - 1.0).abs() < 1e-9);
    let w = sat.get("warnings").unwrap().arr();
    assert_eq!(
        w[0].get("key").unwrap().str(),
        Some("warn.iso.fit.saturated")
    );
    assert_eq!(w[0].get("n").unwrap().f64(), Some(1.0));
    let params = sat.get("params").unwrap().arr();
    assert!(params
        .iter()
        .any(|p| p.get("name").unwrap().str() == Some("saturation")));
    // a cap no peak reaches: every stick says false, the numbers do not move
    let high = parse(
        fit_text(&format!("{base},\"saturation\":1e9}}"))
            .unwrap()
            .as_bytes(),
    )
    .unwrap();
    assert_eq!(m(&high, "saturated").unwrap().bool(), Some(false));
    assert_eq!(
        m(&high, "d_rel").unwrap().f64(),
        m(&plain, "d_rel").unwrap().f64()
    );
    assert_eq!(
        fit_text(&format!("{base},\"saturation\":0}}"))
            .unwrap_err()
            .key,
        "err.iso.fit.value"
    );
}

#[test]
fn a_multiply_protonated_ion_is_read_beyond_the_catalogue() {
    use crate::isofit::ion_of;
    let (n1, z1) = ion_of("C10H12Cl2N2O", "[M+2H]2+").unwrap();
    let (n2, z2) = crate::ionpattern::ion_counts("C10H12Cl2N2O", "[M+2H]2+").unwrap();
    assert_eq!((n1, z1), (n2, z2), "a catalogue adduct is the catalogue's");
    let (n, z) = ion_of("C10H12Cl2N2O", "[M+5H]5+").unwrap();
    assert_eq!((n["H"], z), (17, 5));
    let (n, z) = ion_of("C10H12Cl2N2O", "[M-3H]3-").unwrap();
    assert_eq!((n["H"], z), (9, -3));
    for bad in [
        "[M+5H]4+",
        "[M+5H]5-",
        "[M+1H]1+",
        "[M+05H]5+",
        "[M+5Na]5+",
        "[M+5H]",
    ] {
        assert_eq!(
            ion_of("C10H12Cl2N2O", bad).unwrap_err().key,
            "err.adduct.unknown",
            "{bad}"
        );
    }
    assert_eq!(
        ion_of("CH4", "[M-6H]6-").unwrap_err().key,
        "err.iso.adductTooMany"
    );
    // the comparison of a 5+ ion: sticks 1/5 apart, all found on its own pattern
    let pts = clipped("C60H90N10O20", "[M+5H]5+", 100.0, f64::INFINITY);
    let v = parse(
        fit_text(&format!(
            "{{{pts},\"formula\":\"C60H90N10O20\",\"adduct\":\"[M+5H]5+\"}}"
        ))
        .unwrap()
        .as_bytes(),
    )
    .unwrap();
    assert_eq!(v.get("z").unwrap().f64(), Some(5.0));
    let s = v.get("sticks").unwrap().arr();
    let gap =
        s[1].get("mz_theo").unwrap().f64().unwrap() - s[0].get("mz_theo").unwrap().f64().unwrap();
    assert!((gap - 0.2).abs() < 0.01, "{gap}");
    assert!((v.get("score").unwrap().get("value").unwrap().f64().unwrap() - 1.0).abs() < 1e-9);
}

/// The pattern of C10H12Cl2N2O at unit resolution: the bar of M+1 is low beside the tall one of M+2.
fn chlorinated(scale: f64) -> String {
    let y = [1e6, 1.15e5, 6.4e5, 7.2e4, 1.04e5].map(|v| (v * scale).to_string());
    format!(
        "{{\"formula\":\"C10H12Cl2N2O\",\"adduct\":\"[M+H]+\",\"format\":\"svg\",\"mz\":[247.04,248.04,249.04,250.04,251.03],\"y\":[{}]}}",
        y.join(",")
    )
}

#[test]
fn a_label_moved_beside_another_bar_is_tied_to_its_own() {
    let svg = fit_text(&chlorinated(1.0)).unwrap();
    let ties = svg.matches("stroke-width=\"0.7\"").count();
    assert!(ties > 0 && svg.contains(">M+1 "), "{svg}");
    let single = fit_text(&req(",\"format\":\"svg\"")).unwrap();
    assert_eq!(single.matches("stroke-width=\"0.7\"").count(), 0);
}

#[test]
fn the_intensity_axis_of_a_normalised_spectrum_names_its_real_top() {
    let svg = fit_text(&chlorinated(1e-6)).unwrap();
    let top = svg.split("text-anchor=\"end\"").nth(1).unwrap();
    let top = &top[top.find('>').unwrap() + 1..top.find("</").unwrap()];
    assert!(top.parse::<f64>().unwrap() > 1.05, "{top}");
}
