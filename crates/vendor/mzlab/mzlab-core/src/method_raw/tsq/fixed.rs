//! The transition tables of the TSQ Quantum and Vantage methods, printed in columns of fixed width. An «EZ Method» has one table (`Parent Product CE Start Stop
//! S-Lens Pol Trigger Reference Name`, a long name goes on in the next line); a «Regular Method» has one per scan event (`Parent Center Width Time CE Q1 PW
//! Q3 PW Tube Lens`), whose polarity is in the line of the event and whose times are those of its segment.

use super::{number, polarity_of, read_head, row_of, Col, Row, Table};

/// The columns of a table, in order, and where the name starts (bytes from the start of the line: what stands before it is ASCII).
pub(super) struct Columns {
    cols: Vec<Col>,
    name_at: Option<usize>,
}

/// The columns when `line` is the header of such a table.
pub(super) fn columns(line: &str) -> Option<Columns> {
    if !line.trim_ascii_start().starts_with("Parent ") {
        return None;
    }
    let mut cols = Vec::new();
    for w in line.split_ascii_whitespace() {
        cols.push(match w {
            // the second word of `Q1 PW`, `Q3 PW`, `Tube Lens`
            "PW" | "Lens" => continue,
            "Parent" => Col::Q1,
            "Product" | "Center" => Col::Q3,
            "CE" => Col::Ce,
            "Start" => Col::Start,
            "Stop" => Col::End,
            "S-Lens" | "Tube" => Col::Rf,
            "Pol" => Col::Polarity,
            "Time" => Col::Dwell,
            "Name" => Col::Name,
            _ => Col::Other,
        });
    }
    let name_at =
        (cols.last() == Some(&Col::Name)).then(|| line.trim_ascii_end().len() - "Name".len());
    (cols.contains(&Col::Ce) && cols.contains(&Col::Q3)).then_some(Columns { cols, name_at })
}

/// The name in `line`, its last spaces included (a name cut at a space goes on in the next line).
fn name_in<'a>(c: &Columns, line: &'a str) -> &'a str {
    c.name_at.and_then(|at| line.get(at..)).unwrap_or("")
}

/// True when `line` is the rest of a long name: nothing before the column of the names.
fn goes_on(c: &Columns, line: &str) -> bool {
    let before = c.name_at.and_then(|at| line.get(..at));
    before.is_some_and(|b| b.trim_ascii().is_empty()) && !line.trim_ascii().is_empty()
}

/// A row, `None` when the line is not one. The dwell is in seconds here.
fn row(c: &Columns, line: &str) -> Option<Row> {
    let mut r = row_of(&c.cols, &mut line.split_ascii_whitespace())?;
    r.dwell_ms = r.dwell_ms.map(|s| (s * 1e6).round() / 1e3);
    r.name = name_in(c, line).to_string();
    Some(r)
}

/// `Segment 3:` gives 3.
fn segment_of(line: &str) -> Option<usize> {
    let n = line.strip_prefix("Segment ")?.strip_suffix(':')?;
    n.trim_ascii().parse().ok()
}

/// The polarity of the line of a scan event, ` 2: - c SRM Micro Scans 1,`.
fn event_polarity(line: &str) -> Option<&'static str> {
    let (n, rest) = line.split_once(':')?;
    n.bytes().all(|b| b.is_ascii_digit()).then_some(())?;
    polarity_of(rest.split_ascii_whitespace().next()?)
}

/// Every table of the text, one after the other.
pub(super) fn parse(lines: &[&str]) -> Option<Table> {
    let mut table = Table::default();
    let mut open: Option<Columns> = None;
    let mut ends = vec![0.0]; // the end of each segment, after the start of the run
    let (mut segment, mut polarity) = (0_usize, None);
    let mut found = false;
    for (k, line) in lines.iter().enumerate() {
        if let Some(c) = columns(line) {
            if !found {
                read_head(lines.get(..k)?, &mut table);
                found = true;
            }
            open = Some(c);
            continue;
        }
        let words = line.trim_ascii();
        if let Some(c) = &open {
            if let Some(mut r) = row(c, line) {
                r.polarity = r.polarity.or(polarity);
                if let Some(&[start, end]) = segment.checked_sub(1).and_then(|n| ends.get(n..n + 2))
                {
                    r.start_min = r.start_min.or(Some(start));
                    r.end_min = r.end_min.or(Some(end));
                }
                table.rows.push(r);
                continue;
            }
            if goes_on(c, line)
                && let Some(last) = table.rows.last_mut()
            {
                last.name.push_str(name_in(c, line));
                continue;
            }
            table.cut = k + 1 == lines.len() && !words.is_empty();
            open = None;
        }
        if let Some(rest) = words.strip_prefix("Duration (min)") {
            for v in rest.split_ascii_whitespace().filter_map(number) {
                let end = ends.last().copied().unwrap_or(0.0) + v;
                ends.push((end * 1e4).round() / 1e4);
            }
        } else if let Some(n) = segment_of(words) {
            (segment, polarity) = (n, None);
        } else if let Some(p) = event_polarity(words) {
            polarity = Some(p);
            if table.kind.is_none() && words.contains(" SRM ") {
                table.kind = Some("SRM".into());
            }
        }
    }
    for r in &mut table.rows {
        r.name = r.name.trim_ascii().to_string();
    }
    (!table.rows.is_empty()).then_some(table)
}
