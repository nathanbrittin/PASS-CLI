//! Optional column group `auto` of `manint::table_text`: next to each window drawn or applied by hand, what the low-resolution automatic integration
//! (`peakq_lrauto::lr_auto_integrate`, the numbers of the peaks window: `auto_params` of the windows document, the defaults otherwise) finds at the same
//! place of the same trace, so the hand's change is measured. The manual area stays the result; nothing saved changes. Plus the summary of the table.

use super::*;
use crate::csv_out::csv_cells;
use crate::peakq_lrauto::{lr_auto_integrate, LrAutoParams};
use crate::value_word::{ABSENT, DETECTED, NA};

/// The cells of the group: the automatic peak's area (counts x s, the part above its own line), its edges (min), the difference from the manual
/// area in percent of the manual one and the state of the automatic value (`detected`, `absent` with no peak there, `na` for a row that is itself automatic).
pub const AUTO_HEAD: &str = ",auto_area,auto_start_min,auto_end_min,auto_diff_pct,auto_state";

/// The cells of one row, with the leading commas. The engine searches the window widened by its own width on each side and keeps the tallest peak
/// whose apex falls inside the window; a row the engine made (`auto`, `unmatched`) gets `na`.
pub(super) fn cells(t: &Trace, r: &Row, lr: LrAutoParams) -> String {
    if matches!(r.origin, "auto" | "unmatched") || t.t.len() < 2 {
        return format!(",,,,,{NA}");
    }
    let w = r.b - r.a;
    let found = lr_auto_integrate(&t.t, &t.y, r.a - w, r.b + w, lr);
    let best = found
        .peaks
        .iter()
        .filter(|p| (r.a..=r.b).contains(&t.t[p.apex]))
        .max_by(|x, y| x.height.total_cmp(&y.height));
    let Some(p) = best else {
        return format!(",,,,,{ABSENT}");
    };
    let area = p.area * 60.0;
    let diff =
        (r.area != 0.0 && r.area.is_finite()).then(|| (area - r.area) / r.area.abs() * 100.0);
    format!(
        ",{},{:.3},{:.3},{},{DETECTED}",
        sci(area, 5),
        t.t[p.lo],
        t.t[p.hi],
        diff.map_or(String::new(), |d| format!("{d:.1}"))
    )
}

/// The numbers of the peaks window a windows document names (`auto_params`: the keys of `peak table --params`), the defaults without.
pub(super) fn params_of(doc: &Value) -> Result<LrAutoParams> {
    match doc.get("auto_params") {
        Some(p) => Ok(super::super::auto::params_of(p)?.0),
        None => Ok(LrAutoParams::default()),
    }
}

/// The summary of a table with the `auto` group (the CSV of `table_text`), as JSON: `{"rows", "compared", "absent", "median_abs_diff_pct",
/// "max_abs_diff_pct"}`. `rows` counts the measured rows (no `sum` row), `compared` those with an automatic peak and a difference, `absent` those
/// without a peak; the two percentages are `null` when nothing was compared. `null` alone when the table has no `auto` group.
pub fn auto_summary(csv: &str) -> String {
    let mut lines = csv.lines();
    let head = csv_cells(lines.next().unwrap_or(""));
    let at = |n: &str| head.iter().position(|h| h == n);
    let (Some(id), Some(is), Some(isa)) = (at("auto_diff_pct"), at("auto_state"), at("sample"))
    else {
        return "null".to_string();
    };
    let (mut rows, mut absent, mut d) = (0usize, 0usize, Vec::new());
    for l in lines {
        let c = csv_cells(l);
        let cell = |i: usize| c.get(i).map_or("", String::as_str);
        if cell(isa) == "sum" {
            continue;
        }
        rows += 1;
        absent += usize::from(cell(is) == ABSENT);
        if let Ok(v) = cell(id).parse::<f64>() {
            d.push(v.abs());
        }
    }
    crate::sortc::by(&mut d, |x, y| x.total_cmp(y));
    let median = match d.len() {
        0 => None,
        n if n % 2 == 1 => Some(d[n / 2]),
        n => Some((d[n / 2 - 1] + d[n / 2]) / 2.0),
    };
    let pct = |v: Option<f64>| v.map_or("null".to_string(), |x| format!("{x:.1}"));
    format!(
        "{{\"rows\":{rows},\"compared\":{},\"absent\":{absent},\"median_abs_diff_pct\":{},\"max_abs_diff_pct\":{}}}",
        d.len(),
        pct(median),
        pct(d.last().copied())
    )
}

#[cfg(test)]
#[path = "manint_vsauto_tests.rs"]
mod tests;
