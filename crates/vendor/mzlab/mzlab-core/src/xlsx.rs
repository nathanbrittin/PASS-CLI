//! Cells and the `.xlsx` workbook they make: numbers stay numbers, texts are inline strings and a header row can be bold. The parts are the
//! ones `mzlab/web/xlsx.js` writes for the page's tables, stored (not compressed) by `zip::zip_stored` with a fixed date, so the site, the app
//! and the CLI write the same bytes. `isofit_xlsx` and the methods workbook of a Flow run both call `workbook`.

use crate::json::round;

/// One cell. `Word` is a fixed text written as it is (a stick name, `yes`); `Text` comes from the caller (formula, adduct, label) and is
/// always quoted in the CSV (it may hold a comma or a quote; one rule is less code than a test).
#[derive(Clone, Debug)]
pub enum Cell {
    Empty,
    Num(f64),
    Word(String),
    Text(String),
}

/// A number rounded to `dec` decimals, empty when there is none. Out of line: one copy in the `.wasm`.
#[inline(never)]
pub fn num(v: Option<f64>, dec: usize) -> Cell {
    match v {
        Some(x) if dec == usize::MAX => Cell::Num(x),
        Some(x) => Cell::Num(round(x, dec)),
        None => Cell::Empty,
    }
}

pub fn word(s: &str) -> Cell {
    Cell::Word(s.to_string())
}

pub fn text(s: &str) -> Cell {
    Cell::Text(s.to_string())
}

/// One sheet of a workbook: its name, its rows and whether the first row is the bold header.
#[derive(Debug, Clone)]
pub struct Sheet {
    pub name: String,
    pub rows: Vec<Vec<Cell>>,
    pub bold_first: bool,
}

impl Sheet {
    /// A sheet with a bold header row.
    pub fn new(name: &str, rows: Vec<Vec<Cell>>) -> Sheet {
        Sheet {
            name: name.to_string(),
            rows,
            bold_first: true,
        }
    }

    /// A sheet whose first row is a row like the others.
    pub fn plain(name: &str, rows: Vec<Vec<Cell>>) -> Sheet {
        Sheet {
            name: name.to_string(),
            rows,
            bold_first: false,
        }
    }
}

const H: &str = "<?xml version=\"1.0\" encoding=\"UTF-8\" standalone=\"yes\"?>\n";
const R: &str = "http://schemas.openxmlformats.org/officeDocument/2006/relationships";
const SM: &str = "http://schemas.openxmlformats.org/spreadsheetml/2006/main";
const PR: &str = "http://schemas.openxmlformats.org/package/2006/relationships";

/// The most UTF-16 units Excel reads in a cell: with one more it calls the whole file damaged.
const CELL_MAX: usize = 32_767;
/// The end of a text that was longer: a reader sees that the cell is not all of it.
const CUT: &str = "... (cut)";

struct Bytes<'a>(&'a mut Vec<u8>);

impl std::fmt::Write for Bytes<'_> {
    fn write_str(&mut self, s: &str) -> std::fmt::Result {
        self.0.extend_from_slice(s.as_bytes());
        Ok(())
    }
}

/// Appends XML-escaped text without XML 1.0 illegal control characters, cut at `CELL_MAX` UTF-16 units.
#[inline(never)]
fn esc_bytes(out: &mut Vec<u8>, s: &str) {
    let long = s.len() > CELL_MAX && s.encode_utf16().count() > CELL_MAX;
    if !long {
        let bytes = s.as_bytes();
        let (mut from, mut i) = (0, 0);
        while i < bytes.len() {
            let b = bytes[i];
            let rep: Option<(&[u8], usize)> = match b {
                b'&' => Some((b"&amp;", 1)),
                b'<' => Some((b"&lt;", 1)),
                b'>' => Some((b"&gt;", 1)),
                b'"' => Some((b"&quot;", 1)),
                b'\t' | b'\n' | b'\r' => None,
                0x00..=0x1f => Some((b"", 1)),
                0xef if bytes.get(i + 1) == Some(&0xbf)
                    && matches!(bytes.get(i + 2), Some(0xbe | 0xbf)) =>
                {
                    Some((b"", 3))
                }
                _ => None,
            };
            if let Some((r, step)) = rep {
                out.extend_from_slice(&bytes[from..i]);
                out.extend_from_slice(r);
                i += step;
                from = i;
            } else {
                i += 1;
            }
        }
        out.extend_from_slice(&bytes[from..]);
        return;
    }
    let mut room = CELL_MAX - CUT.len();
    for c in s.chars() {
        match room.checked_sub(c.len_utf16()) {
            Some(left) => room = left,
            None => break,
        }
        match c {
            '&' => out.extend_from_slice(b"&amp;"),
            '<' => out.extend_from_slice(b"&lt;"),
            '>' => out.extend_from_slice(b"&gt;"),
            '"' => out.extend_from_slice(b"&quot;"),
            '\t' | '\n' | '\r' => out.push(c as u8),
            '\0'..='\x1f' | '\u{fffe}' | '\u{ffff}' => {}
            _ => {
                let mut enc = [0u8; 4];
                out.extend_from_slice(c.encode_utf8(&mut enc).as_bytes());
            }
        }
    }
    out.extend_from_slice(CUT.as_bytes());
}

#[cfg(test)]
fn esc(s: &str) -> String {
    let mut o = Vec::with_capacity(s.len());
    esc_bytes(&mut o, s);
    String::from_utf8(o).unwrap_or_default()
}

/// The column letters of a 0-based index (A..Z, AA..) into a stack buffer.
fn col_bytes(mut i: usize, buf: &mut [u8; 16]) -> &[u8] {
    let mut k = buf.len();
    loop {
        k -= 1;
        buf[k] = b'A' + (i % 26) as u8;
        if i < 26 {
            return &buf[k..];
        }
        i = i / 26 - 1;
    }
}

fn usize_bytes(mut n: usize, buf: &mut [u8; 20]) -> &[u8] {
    let mut k = buf.len();
    loop {
        k -= 1;
        buf[k] = b'0' + (n % 10) as u8;
        n /= 10;
        if n == 0 {
            return &buf[k..];
        }
    }
}

/// Conservative XML size estimate so `workbook` reserves once without doubling past 2x on large sheets.
fn sheet_xml_est(rows: &[Vec<Cell>]) -> usize {
    let mut n = H.len() + SM.len() + 64;
    for row in rows {
        n += 20;
        for cell in row {
            n += match cell {
                Cell::Empty => 0,
                Cell::Num(_) => 34,
                Cell::Word(s) | Cell::Text(s) => 66 + s.len(),
            };
        }
    }
    n
}

#[inline(never)]
fn write_sheet_xml(out: &mut Vec<u8>, rows: &[Vec<Cell>], bold_first: bool) {
    use std::fmt::Write as _;
    out.extend_from_slice(H.as_bytes());
    out.extend_from_slice(b"<worksheet xmlns=\"");
    out.extend_from_slice(SM.as_bytes());
    out.extend_from_slice(b"\"><sheetData>");
    let mut nbuf = [0u8; 20];
    let mut cbuf = [0u8; 16];
    for (r, row) in rows.iter().enumerate() {
        let n = usize_bytes(r + 1, &mut nbuf);
        out.extend_from_slice(b"<row r=\"");
        out.extend_from_slice(n);
        out.extend_from_slice(b"\">");
        let style: &[u8] = if bold_first && r == 0 {
            b" s=\"1\""
        } else {
            b""
        };
        for (c, cell) in row.iter().enumerate() {
            match cell {
                Cell::Empty => {}
                Cell::Num(x) => {
                    let col = col_bytes(c, &mut cbuf);
                    out.extend_from_slice(b"<c r=\"");
                    out.extend_from_slice(col);
                    out.extend_from_slice(n);
                    out.push(b'"');
                    out.extend_from_slice(style);
                    out.extend_from_slice(b"><v>");
                    if x.to_bits() == 0 {
                        out.push(b'0');
                    } else if x.is_finite() {
                        let _ = write!(Bytes(out), "{x}");
                    } else {
                        out.extend_from_slice(b"null");
                    }
                    out.extend_from_slice(b"</v></c>");
                }
                Cell::Word(s) | Cell::Text(s) => {
                    let col = col_bytes(c, &mut cbuf);
                    out.extend_from_slice(b"<c r=\"");
                    out.extend_from_slice(col);
                    out.extend_from_slice(n);
                    out.push(b'"');
                    out.extend_from_slice(style);
                    out.extend_from_slice(b" t=\"inlineStr\"><is><t xml:space=\"preserve\">");
                    esc_bytes(out, s);
                    out.extend_from_slice(b"</t></is></c>");
                }
            }
        }
        out.extend_from_slice(b"</row>");
    }
    out.extend_from_slice(b"</sheetData></worksheet>");
}

const STYLES: &str = "<styleSheet xmlns=\"http://schemas.openxmlformats.org/spreadsheetml/2006/main\"><fonts count=\"2\"><font><sz val=\"11\"/><name val=\"Calibri\"/></font><font><b/><sz val=\"11\"/><name val=\"Calibri\"/></font></fonts><fills count=\"2\"><fill><patternFill patternType=\"none\"/></fill><fill><patternFill patternType=\"gray125\"/></fill></fills><borders count=\"1\"><border><left/><right/><top/><bottom/><diagonal/></border></borders><cellStyleXfs count=\"1\"><xf numFmtId=\"0\" fontId=\"0\" fillId=\"0\" borderId=\"0\"/></cellStyleXfs><cellXfs count=\"2\"><xf numFmtId=\"0\" fontId=\"0\" fillId=\"0\" borderId=\"0\" xfId=\"0\"/><xf numFmtId=\"0\" fontId=\"1\" fillId=\"0\" borderId=\"0\" xfId=\"0\" applyFont=\"1\"/></cellXfs><cellStyles count=\"1\"><cellStyle name=\"Normal\" xfId=\"0\" builtinId=\"0\"/></cellStyles></styleSheet>";

/// The three parts that name the sheets: `[Content_Types].xml`, `xl/workbook.xml` and the relationships of the workbook, in this order.
fn named_parts(sheets: &[Sheet]) -> (String, String, String) {
    let mut types = [
        H,
        "<Types xmlns=\"http://schemas.openxmlformats.org/package/2006/content-types\"><Default Extension=\"rels\" ContentType=\"application/vnd.openxmlformats-package.relationships+xml\"/><Default Extension=\"xml\" ContentType=\"application/xml\"/><Override PartName=\"/xl/workbook.xml\" ContentType=\"application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml\"/><Override PartName=\"/xl/styles.xml\" ContentType=\"application/vnd.openxmlformats-officedocument.spreadsheetml.styles+xml\"/>",
    ]
    .concat();
    let mut book = [
        H,
        "<workbook xmlns=\"",
        SM,
        "\" xmlns:r=\"",
        R,
        "\"><sheets>",
    ]
    .concat();
    let mut brels = [H, "<Relationships xmlns=\"", PR, "\">"].concat();
    for (i, s) in sheets.iter().enumerate() {
        let k = (i + 1).to_string();
        let mut name_xml = Vec::with_capacity(s.name.len());
        esc_bytes(&mut name_xml, &s.name);
        let name_xml = String::from_utf8(name_xml).unwrap_or_default();
        types += &[
            "<Override PartName=\"/xl/worksheets/sheet",
            &k,
            ".xml\" ContentType=\"application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml\"/>",
        ]
        .concat();
        book += &[
            "<sheet name=\"",
            &name_xml,
            "\" sheetId=\"",
            &k,
            "\" r:id=\"rId",
            &k,
            "\"/>",
        ]
        .concat();
        brels += &[
            "<Relationship Id=\"rId",
            &k,
            "\" Type=\"",
            R,
            "/worksheet\" Target=\"worksheets/sheet",
            &k,
            ".xml\"/>",
        ]
        .concat();
    }
    types += "</Types>";
    book += "</sheets></workbook>";
    brels += &[
        "<Relationship Id=\"rId",
        &(sheets.len() + 1).to_string(),
        "\" Type=\"",
        R,
        "/styles\" Target=\"styles.xml\"/></Relationships>",
    ]
    .concat();
    (types, book, brels)
}

/// The workbook of `sheets`, in their order. An empty list gives no bytes.
pub fn workbook(sheets: &[Sheet]) -> Vec<u8> {
    if sheets.is_empty() {
        return Vec::new();
    }
    let (types, book, brels) = named_parts(sheets);
    let rels = format!("{H}<Relationships xmlns=\"{PR}\"><Relationship Id=\"rId1\" Type=\"{R}/officeDocument\" Target=\"xl/workbook.xml\"/></Relationships>");
    let styles = format!("{H}{STYLES}");
    let head = [
        types.as_bytes(),
        rels.as_bytes(),
        book.as_bytes(),
        brels.as_bytes(),
        styles.as_bytes(),
    ];
    let reserve: usize = head.iter().map(|b| b.len()).sum::<usize>()
        + sheets
            .iter()
            .map(|s| sheet_xml_est(&s.rows) + 128)
            .sum::<usize>()
        + 512;
    crate::zip::zip_stored_write(5 + sheets.len(), reserve, part_name, |i, out| {
        if i < 5 {
            out.extend_from_slice(head[i]);
        } else {
            let s = &sheets[i - 5];
            write_sheet_xml(out, &s.rows, s.bold_first);
        }
    })
    .unwrap_or_default()
}

fn part_name(i: usize) -> String {
    match i {
        0 => "[Content_Types].xml".into(),
        1 => "_rels/.rels".into(),
        2 => "xl/workbook.xml".into(),
        3 => "xl/_rels/workbook.xml.rels".into(),
        4 => "xl/styles.xml".into(),
        k => format!("xl/worksheets/sheet{}.xml", k - 4),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_text_is_always_valid_xml() {
        assert_eq!(
            esc("a\u{b}b\u{1}<\"&\">\tc\nd\u{ffff}é"),
            "ab&lt;&quot;&amp;&quot;&gt;\tc\ndé"
        );
    }

    #[test]
    fn a_text_longer_than_a_cell_is_cut_and_says_so() {
        let full = "b".repeat(CELL_MAX);
        assert_eq!(esc(&full), full);
        let cut = esc(&(full + "b"));
        assert_eq!(cut.len(), CELL_MAX);
        assert!(cut.ends_with("b... (cut)"));
        // two UTF-16 units each: never a half of one
        let wide = esc(&"\u{1f9ea}".repeat(CELL_MAX));
        assert_eq!(wide.encode_utf16().count(), CELL_MAX);
    }

    #[test]
    fn workbook_matches_zip_stored_bytes() {
        let s1 = Sheet::new(
            "A&B",
            vec![
                vec![word("h1"), word("h2"), word("h3")],
                vec![
                    Cell::Num(0.0),
                    Cell::Num(-0.0),
                    Cell::Text("a<\"&\">\u{1}\u{fffe}é".into()),
                ],
                vec![Cell::Num(f64::NAN), Cell::Empty, Cell::Num(123.45)],
            ],
        );
        let z = workbook(&[s1]);
        let parts = crate::zip::unzip_stored(&z).unwrap();
        let refs: Vec<(&str, &[u8])> = parts
            .iter()
            .map(|(n, b)| (n.as_str(), b.as_slice()))
            .collect();
        assert_eq!(z, crate::zip::zip_stored(&refs).unwrap());
        let xml = std::str::from_utf8(&parts[5].1).unwrap();
        assert!(xml.contains("<c r=\"A2\"><v>0</v></c>"));
        assert!(xml.contains("<c r=\"B2\"><v>-0</v></c>"));
        assert!(xml.contains("<c r=\"A3\"><v>null</v></c>"));
        assert!(!xml.contains("B3"));
        assert!(xml.contains("a&lt;&quot;&amp;&quot;&gt;é"));
        assert_eq!(parts[0].0, "[Content_Types].xml");
        assert!(workbook(&[]).is_empty());
    }
}
