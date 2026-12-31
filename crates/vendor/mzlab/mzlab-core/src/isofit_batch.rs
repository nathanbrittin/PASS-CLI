//! A batch of `isofit` comparisons: every formula of the request (`formula` with `;` between formulas) against every spectrum (`spectra`, or the
//! points of the request), one row per pair with the score, the sticks found and the mass difference of M: `iso-fit-batch/1`
//! (`docs/schemi/iso-fit-batch-1.json`), or the same rows as CSV or `.xlsx`. Each row is the `iso-fit/1` comparison of that pair, unchanged
//! (`isofit::fit`), so a row can be opened alone with the same request and one formula. A figure is for one comparison: `svg` is refused here.

use crate::error::{Error, Result};
use crate::isofit::{fit, Fit};
use crate::isofit_json::{how_text, ki, kn, ks, params_json, terms, Fmt, Request};
use crate::isofit_table::{fact, head, num, text, word, Cell, Table};
use crate::json::Out;

pub const COLUMNS: [&str; 14] = [
    "spectrum",
    "formula",
    "adduct",
    "score",
    "score_mass",
    "score_intensity",
    "sticks_found",
    "sticks",
    "unexplained",
    "mz_theoretical_m",
    "delta_mz_da",
    "delta_mz_ppm",
    "scale_factor",
    "scale",
];

/// One pair: the spectrum's name, the formula and its comparison.
struct Row<'a> {
    spectrum: &'a str,
    formula: &'a str,
    fit: Fit,
}

/// The difference of M (Da, ppm) when M was found.
fn shift(f: &Fit) -> Option<(f64, f64)> {
    let s = f.sticks.first()?;
    s.obs.map(|o| (o.mz - s.mz, (o.mz - s.mz) / s.mz * 1e6))
}

fn rows(r: &Request) -> Result<Vec<Row<'_>>> {
    let one = [(r.label.as_str(), &r.mz, &r.y)];
    let many: Vec<(&str, &Vec<f64>, &Vec<f64>)> = r
        .spectra
        .iter()
        .map(|s| (s.label.as_str(), &s.mz, &s.y))
        .collect();
    let list: &[(&str, &Vec<f64>, &Vec<f64>)] = if many.is_empty() { &one } else { &many };
    let mut out = Vec::new();
    for (label, mz, y) in list {
        for formula in &r.formulas {
            let fit = fit(mz, y, formula, &r.adduct, &r.params)?;
            out.push(Row {
                spectrum: label,
                formula,
                fit,
            });
        }
    }
    Ok(out)
}

fn json(r: &Request, rows: &[Row]) -> String {
    let mut o = Out::default();
    ks(
        &mut o,
        "{\"schema\":\"iso-fit-batch/1\",\"adduct\":",
        &r.adduct,
    );
    o.raw(",\"params\":[");
    params_json(&mut o, &r.params, &r.given);
    o.raw("],\"rows\":[");
    for (i, w) in rows.iter().enumerate() {
        let f = &w.fit;
        let (found, mass, intensity) = terms(f);
        let d = shift(f);
        ks(
            &mut o,
            if i > 0 {
                ",{\"spectrum\":"
            } else {
                "{\"spectrum\":"
            },
            w.spectrum,
        );
        ks(&mut o, ",\"formula\":", w.formula);
        kn(&mut o, ",\"score\":", Some(f.score), 4);
        kn(&mut o, ",\"score_mass\":", mass, 4);
        kn(&mut o, ",\"score_intensity\":", intensity, 4);
        ki(&mut o, ",\"found\":", found as i64);
        ki(&mut o, ",\"sticks\":", f.sticks.len() as i64);
        ki(&mut o, ",\"unexplained\":", f.unexplained.len() as i64);
        kn(&mut o, ",\"mz_theo\":", f.sticks.first().map(|s| s.mz), 5);
        kn(&mut o, ",\"d_mz_da\":", d.map(|x| x.0), 5);
        kn(&mut o, ",\"d_mz_ppm\":", d.map(|x| x.1), 2);
        kn(
            &mut o,
            ",\"scale_factor\":",
            Some(f.factor),
            crate::isofit_json::RAW,
        );
        ks(&mut o, ",\"scale\":", how_text(f));
        o.raw("}");
    }
    o.raw("]}");
    o.0
}

fn table(r: &Request, rows: &[Row]) -> Table {
    let mut t = vec![head(&COLUMNS)];
    for w in rows {
        let f = &w.fit;
        let (found, mass, intensity) = terms(f);
        let d = shift(f);
        t.push(vec![
            text(w.spectrum),
            text(w.formula),
            text(&r.adduct),
            num(Some(f.score), 4),
            num(mass, 4),
            num(intensity, 4),
            num(Some(found as f64), 0),
            num(Some(f.sticks.len() as f64), 0),
            num(Some(f.unexplained.len() as f64), 0),
            num(f.sticks.first().map(|s| s.mz), 5),
            num(d.map(|x| x.0), 5),
            num(d.map(|x| x.1), 2),
            num(Some(f.factor), 12),
            word(how_text(f)),
        ]);
    }
    let n_spec = r.spectra.len().max(1) as f64;
    let facts = vec![
        fact("adduct", text(&r.adduct)),
        fact("mode", word(if r.params.hr { "hr" } else { "unit" })),
        fact("spectra", num(Some(n_spec), 0)),
        fact("formulas", num(Some(r.formulas.len() as f64), 0)),
        fact("rows", Cell::Num(rows.len() as f64)),
    ];
    Table { rows: t, facts }
}

/// The answer of a batch request in its format.
pub fn answer(r: &Request) -> Result<Vec<u8>> {
    if r.format == Fmt::Svg {
        return Err(Error::new("err.iso.fit.value").with("name", "format"));
    }
    let rows = rows(r)?;
    Ok(match r.format {
        Fmt::Csv => crate::isofit_table::csv(&table(r, &rows)).into_bytes(),
        Fmt::Xlsx => crate::isofit_xlsx::xlsx(&table(r, &rows), "Isotope batch"),
        _ => json(r, &rows).into_bytes(),
    })
}

#[cfg(test)]
#[path = "isofit_out_tests.rs"]
mod tests;
