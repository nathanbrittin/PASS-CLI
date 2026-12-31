//! Spreadsheet-formula guard for the text cells of CSV/TSV exports. A cell that starts with `= + - @`, a tab or a carriage return runs as a
//! formula in Excel or LibreOffice (CSV injection), and names come from files and libraries a stranger can share. The writer puts one `'`
//! before such a cell; the reader of mzLab's own CSV takes it off again, so a round trip keeps the name. Numbers never pass through here.
mod sheet;
pub use sheet::{decoded, past_sep, sheet, table_rows};
use std::borrow::Cow;

const TRIGGERS: [char; 6] = ['=', '+', '-', '@', '\t', '\r'];

/// The text cell with a leading `'` when a spreadsheet would read it as a formula; any other text comes back unchanged.
pub fn text_cell(s: &str) -> Cow<'_, str> {
    if s.starts_with(TRIGGERS) {
        Cow::Owned(format!("'{s}"))
    } else {
        Cow::Borrowed(s)
    }
}

/// Like `text_cell` for a cell that was already turned into text: a plain number (`-0.5`, `+3`) or a lone sign (`+`, `-`, a polarity) stays as it is, any other text is guarded.
pub fn safe_cell(s: &str) -> Cow<'_, str> {
    if s.starts_with(TRIGGERS) && (matches!(s, "+" | "-") || s.parse::<f64>().is_ok()) {
        Cow::Borrowed(s)
    } else {
        text_cell(s)
    }
}

/// Undoes `text_cell`: takes off the `'` only when it stands before a trigger character (a name that really starts with `'` stays).
pub fn strip_guard(s: &str) -> &str {
    match s.strip_prefix('\'') {
        Some(rest) if rest.starts_with(TRIGGERS) => rest,
        _ => s,
    }
}

/// The longest text a spreadsheet keeps in one cell: a quote still open after this many bytes is a stray one.
const CELL_MAX: usize = 32_767;

/// Is a quote still open at the end of `line`? A quote opens a field only at its start (after `,`, `;` or a tab).
fn quote_open(line: &str, mut open: bool) -> bool {
    let mut start = !open;
    for b in line.bytes() {
        if b == b'"' && (open || start) {
            open = !open; // `""` inside a field closes and opens again
            start = !open;
        } else {
            start = !open && matches!(b, b',' | b';' | b'\t');
        }
    }
    open
}

/// The records of a CSV with the 1-based number of the line where each starts: a line break inside a quoted cell (Alt+Enter in a spreadsheet) does not end
/// the record. A quote that never closes is taken as written, and its line ends as usual; so does a `#` comment.
pub fn records(text: &str) -> impl Iterator<Item = (usize, &str)> {
    let (mut rest, mut line) = (text, 1);
    std::iter::from_fn(move || {
        if rest.is_empty() {
            return None;
        }
        let (mut end, mut open, mut breaks) = (0, false, 0);
        let mut one = None;
        for l in rest.split_inclusive('\n') {
            end += l.len();
            breaks += 1;
            one.get_or_insert(end);
            open = !(breaks == 1 && l.trim_start().starts_with('#')) && quote_open(l, open);
            if !open || end > CELL_MAX {
                break;
            }
        }
        if open {
            (end, breaks) = (one.unwrap_or(end), 1);
        }
        let (record, tail) = rest.split_at(end);
        let at = line;
        (rest, line) = (tail, line + breaks);
        let record = record.strip_suffix('\n').unwrap_or(record);
        Some((at, record.strip_suffix('\r').unwrap_or(record)))
    })
}

#[cfg(test)]
#[path = "csv_safe_tests.rs"]
mod tests;
