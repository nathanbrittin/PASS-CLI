//! The comparison of `isofit` as a table (`"format":"csv"` or `"xlsx"` of the request): one row per theoretical stick, then the observed peaks no
//! stick explains, then the facts of the comparison (formula, adduct, scale, score, the spectrum as the caller names it) and the citation line.
//! Numbers are the ones of `iso-fit/1`, with the same rounding; the decimal point is always a point. Cells and writers: `isofit_table`.

use crate::isofit::Fit;
use crate::isofit_json::{how_text, terms, Request};
use crate::isofit_table::{fact, head, num, text, word, Cell, Table};

pub const COLUMNS: [&str; 9] = [
    "stick",
    "mz_theoretical",
    "mz_observed",
    "delta_mz_da",
    "delta_mz_ppm",
    "rel_theoretical_pct",
    "rel_observed_pct",
    "delta_rel_points",
    "found",
];

/// The cells of the comparison.
pub fn table(r: &Request, f: &Fit) -> Table {
    let rel = |y: f64| if f.factor > 0.0 { y / f.factor } else { 0.0 };
    let mut rows = vec![head(&COLUMNS)];
    for s in &f.sticks {
        let name = if s.off != 0 {
            ["M+", &s.off.to_string()].concat()
        } else {
            "M".to_string()
        };
        let ob = s.obs.map(|x| (x.mz, rel(x.y)));
        let mut row = vec![Cell::Word(name)];
        for (v, dec) in [
            (Some(s.mz), 5),
            (ob.map(|x| x.0), 5),
            (ob.map(|x| x.0 - s.mz), 5),
            (ob.map(|x| (x.0 - s.mz) / s.mz * 1e6), 2),
            (Some(s.rel), 3),
            (ob.map(|x| x.1), 3),
            (ob.map(|x| x.1 - s.rel), 3),
        ] {
            row.push(num(v, dec));
        }
        row.push(word(if ob.is_some() { "yes" } else { "no" }));
        rows.push(row);
    }
    for u in &f.unexplained {
        let mut row = vec![word("unexplained"), Cell::Empty, num(Some(u.mz), 5)];
        row.extend([Cell::Empty, Cell::Empty, Cell::Empty]);
        row.extend([num(Some(rel(u.y)), 3), Cell::Empty, Cell::Empty]);
        rows.push(row);
    }
    let (found, mass, intensity) = terms(f);
    let sticks = [&found.to_string(), " of ", &f.sticks.len().to_string()].concat();
    let facts = vec![
        fact("formula", text(&r.formula)),
        fact("adduct", text(&r.adduct)),
        fact("mode", word(if r.params.hr { "hr" } else { "unit" })),
        fact("scale", word(how_text(f))),
        fact("scale_factor", num(Some(f.factor), 12)),
        fact("score", num(Some(f.score), 4)),
        fact("score_mass", num(mass, 4)),
        fact("score_intensity", num(intensity, 4)),
        fact("sticks_found", Cell::Word(sticks)),
        fact("unexplained", num(Some(f.unexplained.len() as f64), 0)),
        fact("spectrum", text(&r.label)),
    ];
    Table { rows, facts }
}

/// The table text, lines ended by `\n`.
pub fn csv(r: &Request, f: &Fit) -> String {
    crate::isofit_table::csv(&table(r, f))
}
