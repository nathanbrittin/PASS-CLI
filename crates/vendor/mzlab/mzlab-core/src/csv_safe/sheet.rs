//! A numeric table as a spreadsheet saves it, in the one form its readers take: `,` between cells, `.` in the numbers, no byte order mark. A spreadsheet of
//! many countries writes `;` between the cells and a comma in the numbers, a copied one has tabs, some start with a `sep=;` line and end with rows of
//! empty cells. The number of every line stays the one of the file, so an error still names the right row.

use super::records;
use crate::mzml::windows_1252;
use std::borrow::Cow;

const DELIMITERS: [char; 3] = [',', ';', '\t'];

/// The cells of a record as written, quotes included; a delimiter inside quotes does not cut.
fn cut(record: &str, d: char) -> impl Iterator<Item = &str> {
    let mut quoted = false;
    record.split(move |c| {
        quoted ^= c == '"';
        c == d && !quoted
    })
}

/// The delimiter that cuts the header into most cells (`,` on a tie). A sample name in quotes may hold another one.
fn delimiter(header: &str) -> char {
    let (mut best, mut most) = (',', 0);
    for d in DELIMITERS {
        let n = cut(header, d).count();
        if n > most {
            (best, most) = (d, n);
        }
    }
    best
}

/// The delimiter of a `sep=;` line, which some spreadsheets write before the header.
fn declared(record: &str) -> Option<char> {
    let mut rest = record.trim().strip_prefix("sep=")?.chars();
    let d = rest.next().unwrap_or('\t'); // the trim took the tab
    (DELIMITERS.contains(&d) && rest.next().is_none()).then_some(d)
}

/// The text after a `sep=;` first line, for the readers that count their rows from the header.
pub fn past_sep(text: &str) -> &str {
    let bare = text.trim_start_matches('\u{feff}');
    match bare.split_once('\n') {
        Some((first, rest)) if declared(first).is_some() => rest,
        _ => text,
    }
}

fn blank(record: &str, d: char) -> bool {
    record.chars().all(|c| c == d || c.is_whitespace())
}

/// `12,5` or `-1,5E+03` with its comma as a point; `None` when the cell is not such a number.
fn point(cell: &str) -> Option<String> {
    let bare = cell.trim();
    let bare = bare
        .strip_prefix('"')
        .and_then(|c| c.strip_suffix('"'))
        .unwrap_or(bare);
    let (whole, part) = bare.split_once(',')?;
    let digits = |s: &str| s.bytes().all(|b| b.is_ascii_digit());
    let sign = whole.trim_start_matches(['+', '-']);
    let (tenths, _) = part.split_once(['e', 'E']).unwrap_or((part, ""));
    let number = format!("{whole}.{part}");
    let ok = digits(sign) && !tenths.is_empty() && digits(tenths) && number.parse::<f64>().is_ok();
    ok.then_some(number)
}

/// The text of a table with `,` between the cells, `.` in the numbers and nothing in the lines that hold no value. A table that has this form already is
/// given back as it is. A comma is a decimal mark only where another character cuts the cells.
pub fn sheet(text: &str) -> Cow<'_, str> {
    let text = text.trim_start_matches('\u{feff}');
    let is_data = |r: &str| !r.trim().is_empty() && !r.trim_start().starts_with('#');
    let mut data = records(text).map(|(_, r)| r).filter(|r| is_data(r));
    let Some(first) = data.next() else {
        return Cow::Borrowed(text);
    };
    let said = declared(first);
    let d = said.unwrap_or_else(|| delimiter(first));
    if said.is_none() && d == ',' && !data.any(|r| blank(r, d)) {
        return Cow::Borrowed(text);
    }
    let mut out = String::with_capacity(text.len());
    let mut skip = said.is_some();
    for (_, r) in records(text) {
        if !is_data(r) || blank(r, d) || std::mem::take(&mut skip) {
            out.extend(r.chars().filter(|c| *c == '\n'));
        } else if d == ',' {
            out.push_str(r);
        } else {
            for (i, cell) in cut(r, d).enumerate() {
                if i > 0 {
                    out.push(',');
                }
                match point(cell) {
                    Some(n) => out.push_str(&n),
                    None if cell.contains(',') && !cell.trim_start().starts_with('"') => {
                        out.push_str(&format!("\"{}\"", cell.trim().replace('"', "\"\"")));
                    }
                    None => out.push_str(cell),
                }
            }
        }
        out.push('\n');
    }
    Cow::Owned(out)
}

/// The same table without what a spreadsheet adds around it: the `sep=;` line and the rows with no value become empty lines, and nothing else changes. For the
/// readers that find the delimiter themselves and keep a comma in a name (`sheet` would read a sample called `1,5` as a number).
pub fn table_rows(text: &str) -> Cow<'_, str> {
    let is_data = |r: &str| !r.trim().is_empty() && !r.trim_start().starts_with('#');
    let first = (records(text).map(|(_, r)| r.trim_start_matches('\u{feff}'))).find(|r| is_data(r));
    let said = first.and_then(declared);
    let d = said.unwrap_or_else(|| first.map_or(',', delimiter));
    if said.is_none() && !records(text).any(|(_, r)| is_data(r) && blank(r, d)) {
        return Cow::Borrowed(text);
    }
    let (mut out, mut skip) = (String::with_capacity(text.len()), said.is_some());
    for (_, r) in records(text) {
        if is_data(r) && (blank(r, d) || std::mem::take(&mut skip)) {
            out.extend(r.chars().filter(|c| *c == '\n'));
        } else {
            out.push_str(r);
        }
        out.push('\n');
    }
    Cow::Owned(out)
}

/// The text of a table file: UTF-16 when it starts with that byte order mark (the "Unicode text" of a spreadsheet), else UTF-8. The plain "CSV" of a
/// spreadsheet on Windows is neither: bytes that are no UTF-8 are windows-1252 (`µg/L`), unless the text has a good UTF-8 character too (one place of it is
/// damaged) or a NUL (it is no text). Those keep U+FFFD where a byte cannot be read. The page has the same rule (`FILESICURI.decode`).
pub fn decoded(bytes: &[u8]) -> Cow<'_, str> {
    let unit: fn([u8; 2]) -> u16 = match bytes {
        [0xFF, 0xFE, ..] => u16::from_le_bytes,
        [0xFE, 0xFF, ..] => u16::from_be_bytes,
        _ => {
            let text = String::from_utf8_lossy(bytes);
            let plain = |c: char| c.is_ascii() && c != '\0' || c == char::REPLACEMENT_CHARACTER;
            return match text {
                Cow::Owned(t) if t.chars().all(plain) => bytes
                    .iter()
                    .map(|&b| windows_1252(b))
                    .collect::<String>()
                    .into(),
                t => t,
            };
        }
    };
    let units = bytes[2..].chunks_exact(2).map(|c| unit([c[0], c[1]]));
    let chars = char::decode_utf16(units).map(|c| c.unwrap_or(char::REPLACEMENT_CHARACTER));
    Cow::Owned(chars.collect())
}

#[cfg(test)]
#[path = "sheet_tests.rs"]
mod tests;
