//! The one writer of a CSV cell: the formula guard of `csv_safe`, then the quotes. Every export goes through here, so a cell is guarded and quoted the same way in all of them.
use crate::csv_safe::{safe_cell, text_cell};

/// Between quotes (the ones inside doubled) when it holds the separator, a quote or a line break (a lone `\r` ends a record for RFC 4180 readers too).
fn quoted(s: &str, sep: char) -> String {
    if s.contains([sep, '"', '\n', '\r']) {
        format!("\"{}\"", s.replace('"', "\"\""))
    } else {
        s.to_string()
    }
}

/// The cell of a value already turned into text, which can be a number (`safe_cell`).
pub fn csv_cell(s: &str, sep: char) -> String {
    quoted(&safe_cell(s), sep)
}

/// The cell of a free text: a name, a formula, a reason (`text_cell`).
pub fn csv_text(s: &str, sep: char) -> String {
    quoted(&text_cell(s), sep)
}

/// The cells of one comma CSV line (a quoted cell may hold commas and doubled quotes): the reverse of `csv_cell`.
pub fn csv_cells(line: &str) -> Vec<String> {
    let (mut out, mut cur, mut quoted) = (Vec::new(), String::new(), false);
    let mut ch = line.chars().peekable();
    while let Some(c) = ch.next() {
        match c {
            '"' if quoted && ch.peek() == Some(&'"') => {
                cur.push('"');
                ch.next();
            }
            '"' => quoted = !quoted,
            ',' if !quoted => out.push(std::mem::take(&mut cur)),
            c => cur.push(c),
        }
    }
    out.push(cur);
    out
}

#[cfg(test)]
mod tests {
    use super::{csv_cell, csv_text};

    #[test]
    fn a_cell_is_quoted_for_its_own_separator_and_guarded_first() {
        assert_eq!(csv_cell("a,b", ','), "\"a,b\"");
        assert_eq!(csv_cell("a,b", ';'), "a,b");
        assert_eq!(csv_cell("a\rb", ','), "\"a\rb\"");
        assert_eq!(csv_cell("=1;\"x\"", ';'), "\"'=1;\"\"x\"\"\"");
        assert_eq!(csv_cell("-0.5", ','), "-0.5");
        assert_eq!(csv_text("-0.5", ','), "'-0.5");
    }
}
