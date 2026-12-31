//! The CSV of `manint::table_text`: one block per channel, the optional `sum` row, and the five columns after `origin` for page-supplied traces.

use super::*;
use crate::csv_out::csv_cell;

/// The columns appended after `origin` when a trace names its panel (`Trace::panel`): the panel, the concentration of the sample and its unit, the
/// correction note of the window, the part of the area under the baseline (counts x s; empty for `edges`), the unit of the area.
pub const EXT_HEAD: &str = ",panel,conc,conc_unit,correction,below,area_unit";
/// Columns after every other one: none for the cps table (`NoExtra`), the ion scale of `manint_ions` with `--ions`. A generic parameter, so the table of
/// the `rotte` module never links the ion code.
pub(super) trait Extra {
    /// The cells of the optional `auto` group this table writes (none: the group is refused).
    const AUTO: Option<super::fig::AutoFn> = None;
    fn head(&self) -> String;
    /// How many cells `cells` writes (the `sum` row leaves them empty).
    fn width(&self) -> usize;
    /// The cells of one row, with the leading commas.
    fn cells(&self, t: &Trace, r: &Row) -> String;
    /// The cells of the `sum` row for the rows of one channel, with the leading commas; empty cells by default.
    fn sum_cells(&self, _: &[(&Trace, &Row)]) -> String {
        ",".repeat(self.width())
    }
}

pub(super) struct NoExtra;

impl Extra for NoExtra {
    const AUTO: Option<super::fig::AutoFn> = Some(super::fig::AUTO_CELLS);
    fn head(&self) -> String {
        String::new()
    }
    fn width(&self) -> usize {
        0
    }
    fn cells(&self, _: &Trace, _: &Row) -> String {
        String::new()
    }
}

/// Distinct method transitions may share the same displayed Q1/Q3. Number
/// only those collisions by the producer's key, not the order of the samples.
/// This keeps the CSV columns and does not export private method names.
fn channel_fields(keys: &[Channel]) -> Vec<String> {
    let mut groups: std::collections::HashMap<&str, Vec<usize>> = std::collections::HashMap::new();
    for (ch, (key, label, _)) in keys.iter().enumerate() {
        if key.0 != i64::MIN {
            groups.entry(label.as_str()).or_default().push(ch);
        }
    }
    let mut out: Vec<String> = keys
        .iter()
        .map(|(_, label, _)| csv_cell(label, ','))
        .collect();
    for peers in groups.values_mut() {
        if peers.len() < 2 {
            continue;
        }
        crate::sortc::slice_by(peers, |&a, &b| keys[a].0.cmp(&keys[b].0));
        for (rank, &ch) in peers.iter().enumerate() {
            out[ch] = csv_cell(&format!("{} #{}", keys[ch].1, rank + 1), ',');
        }
    }
    out
}

/// The CSV: the header, then for each channel (in the order of `keys`) its rows, and the `sum` row after them when `sums`.
pub(super) fn csv_text(
    rows: &[(usize, Row)],
    (labels, corrs): (&[String], &[String]),
    keys: &[Channel],
    samples: &[Sample],
    sums: bool,
    cols: Cols,
    extra: &impl Extra,
) -> String {
    // the extra columns only when a trace was supplied with its panel: the bytes of a table of file transitions do not change
    let ext = samples
        .iter()
        .any(|s| s.1.iter().any(|t| t.panel.is_some()));
    let mut out = String::with_capacity(HEAD.len() + rows.len() * 96);
    out += HEAD.trim_end();
    if ext {
        out += EXT_HEAD;
    }
    out += &cols.head();
    out += &extra.head();
    // the shape of a followed window (`manint_follow::Found`), last: only when a window was applied to another sample, so other tables keep their bytes
    let shape = rows.iter().any(|r| r.1.found.is_some());
    if shape {
        out += SHAPE_HEAD;
    }
    out.push('\n');
    let heads = channel_fields(keys);
    let mut at = 0usize;
    for (ch, head) in heads.iter().enumerate() {
        while at < rows.len() && rows[at].0 < ch {
            at += 1;
        }
        let start = at;
        while at < rows.len() && rows[at].0 == ch {
            at += 1;
        }
        if start == at {
            continue;
        }
        let mine = &rows[start..at];
        for (_, r) in mine {
            out += &row_line(head, r, samples, labels);
            if ext {
                out.pop();
                out += &ext_cells(&samples[r.file].1[r.tr], r, &corrs[r.label]);
            }
            let more =
                cols.cells(&samples[r.file].1[r.tr], r) + &extra.cells(&samples[r.file].1[r.tr], r);
            if !more.is_empty() {
                out.pop();
                out += &more;
                out.push('\n');
            }
            if shape {
                out.pop();
                out += &shape_cells(r);
            }
        }
        if sums {
            out += &format!(
                "{head},sum,,,,{},,,,,,,,,,,{}\n",
                sci(mine.iter().map(|(_, r)| r.area).sum(), 5),
                if ext { ",,,,,," } else { "" }
            );
            if cols.any() || extra.width() > 0 {
                out.pop();
                let sum_rows: Vec<(&Trace, &Row)> = mine
                    .iter()
                    .map(|(_, r)| (&samples[r.file].1[r.tr], r))
                    .collect();
                out += &",".repeat(cols.count());
                out += &extra.sum_cells(&sum_rows);
                out.push('\n');
            }
            if shape {
                out.pop();
                out += ",,,\n";
            }
        }
    }
    out
}

/// The base cells of one row, line break included.
fn row_line(head: &str, r: &Row, samples: &[Sample], labels: &[String]) -> String {
    format!(
        "{head},{},{},{},{:.3},{},{},{},{},{},{},{},{},{},{},{},{}\n",
        csv_cell(&samples[r.file].0, ','),
        minutes_text(samples[r.file].2),
        csv_cell(&labels[r.label], ','),
        r.apex,
        sci(r.area, 5),
        r.a,
        r.b,
        sci(r.height, 5),
        r.snr.map_or(String::new(), |v| format!("{v:.1}")),
        r.base,
        if r.drop { "drop" } else { "" },
        r.pv.map_or(String::new(), |v| format!("{v:.1}")),
        r.origin,
        r.file,
        csv_cell(&samples[r.file].3, ','),
        r.found.map_or(String::new(), |d| format!("{:.3}", d.shift))
    )
}

/// The columns of a followed window, after every other one: the part of its peak left out (%, from 10 on) and the shape.
pub const SHAPE_HEAD: &str = ",cut_pct,shape,shape_points";

/// The shape cells of a row (with the leading commas and the line break): empty for a row that was not applied from another sample or found no peak.
fn shape_cells(r: &Row) -> String {
    match r.found {
        Some(f) => format!(
            ",{},{},{}\n",
            r.cut.map_or(String::new(), |v| format!("{:.0}", v * 100.0)),
            f.shape.map_or(String::new(), |v| format!("{v:.3}")),
            f.points
        ),
        None => ",,,\n".to_string(),
    }
}

/// The five extra cells of a row (with the leading comma and the line break): panel, concentration and its unit, correction note, below, area unit.
fn ext_cells(t: &Trace, r: &Row, corr: &str) -> String {
    format!(
        ",{},{},{},{},{},{}\n",
        csv_cell(t.panel.as_deref().unwrap_or(""), ','),
        t.conc.map_or(String::new(), |c| format!("{c}")),
        csv_cell(if t.conc.is_some() { &t.conc_unit } else { "" }, ','),
        csv_cell(corr, ','),
        r.below.map_or(String::new(), |v| sci(v, 5)),
        csv_cell(&t.unit, ',')
    )
}
