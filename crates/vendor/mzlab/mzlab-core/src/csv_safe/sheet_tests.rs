use super::{decoded, past_sep, sheet, table_rows};
use std::borrow::Cow;

const PLAIN: &str = "id,conc,name\n1,10.5,\"x, y\"\n2,-1.5E+03,b\n";

#[test]
fn a_plain_table_is_not_copied() {
    assert!(matches!(sheet(PLAIN), Cow::Borrowed(t) if t == PLAIN));
    assert!(matches!(sheet(""), Cow::Borrowed("")));
    let bom = format!("\u{feff}{PLAIN}");
    assert_eq!(sheet(&bom), PLAIN);
}

#[test]
fn the_forms_of_a_spreadsheet_are_one_table() {
    for t in [
        "id;conc;name\n1;10,5;x, y\n2;-1,5E+03;b\n",
        "id\tconc\tname\r\n1\t10,5\tx, y\r\n2\t-1,5E+03\tb\r\n",
        "id;conc;name\n1;\"10,5\";\"x, y\"\n2;-1.5E+03;b\n",
    ] {
        assert_eq!(sheet(t), PLAIN, "{t:?}");
    }
}

#[test]
fn a_sep_line_and_rows_without_a_value_keep_their_line() {
    let t = "sep=;\r\nid;conc\r\n1;2,5\r\n;\r\n;;\r\n3;4\r\n";
    assert_eq!(sheet(t), "\nid,conc\n1,2.5\n\n\n3,4\n");
    assert_eq!(sheet("sep=\t\nid\tconc\n1\t2,5\n"), "\nid,conc\n1,2.5\n");
    assert_eq!(sheet("id,conc\n1,2\n,\n"), "id,conc\n1,2\n\n");
    // a list of one column whose name starts like that line
    assert_eq!(sheet("sep=me\n1\n"), "sep=me\n1\n");
}

#[test]
fn a_comma_stays_text_where_it_is_no_decimal_mark() {
    // `1,234,5`, `1,`, a name and a cell with a quote
    let t = "id;v\n1;1,234,5\n2;1,\n3;a \"b\", c\n";
    let want = "id,v\n1,\"1,234,5\"\n2,\"1,\"\n3,\"a \"\"b\"\", c\"\n";
    assert_eq!(sheet(t), want);
    // `,` cuts the cells here: nothing is a decimal mark
    assert_eq!(sheet("id,a,b\n1,2,5\n"), "id,a,b\n1,2,5\n");
}

#[test]
fn a_delimiter_in_a_quoted_sample_name_does_not_choose() {
    let t = "id,\"datafile:a;b;c;d:area\"\n1,5\n";
    assert!(matches!(sheet(t), Cow::Borrowed(x) if x == t));
    let t = "id;\"datafile:a,b,c:area\"\n1;5,5\n";
    assert_eq!(sheet(t), "id,\"datafile:a,b,c:area\"\n1,5.5\n");
}

#[test]
fn a_line_break_in_a_cell_stays_in_it() {
    let t = "id;note\n1;\"two\nlines\"\n2;1,5\n";
    assert_eq!(sheet(t), "id,note\n1,\"two\nlines\"\n2,1.5\n");
}

#[test]
fn unicode_text_is_decoded_by_its_mark() {
    let t = "id\tconc\tnome é\n1\t2,5\t🧪\n";
    let units = || t.encode_utf16();
    let le: Vec<u8> = [0xFF, 0xFE]
        .into_iter()
        .chain(units().flat_map(u16::to_le_bytes))
        .collect();
    let be: Vec<u8> = [0xFE, 0xFF]
        .into_iter()
        .chain(units().flat_map(u16::to_be_bytes))
        .collect();
    assert_eq!(decoded(&le), t);
    assert_eq!(decoded(&be), t);
    assert_eq!(decoded(t.as_bytes()), t);
    // a cut file: the last half character is left out, nothing panics
    assert_eq!(decoded(&le[..7]), "id");
}

#[test]
fn a_csv_of_windows_keeps_its_letters() {
    assert_eq!(decoded(b"Caf\xe9;\xb5g/L;\x80"), "Café;µg/L;€");
    // a damaged place of a UTF-8 text, and bytes that are no text, are told as before
    assert_eq!(decoded(b"\xc2\xb5g/L \xb5"), "µg/L \u{fffd}");
    assert!(decoded(&[b'a', 0, 0xFF]).contains(char::REPLACEMENT_CHARACTER));
}

#[test]
fn the_rows_around_a_table_go_and_its_cells_stay() {
    let t = "id;v\n1,5;2,5\n";
    assert!(matches!(table_rows(t), Cow::Borrowed(x) if x == t));
    assert_eq!(
        table_rows("\u{feff}sep=;\r\n# n\r\nid;v\r\n1,5;2\r\n;\r\n"),
        "\n# n\nid;v\n1,5;2\n\n"
    );
    assert_eq!(table_rows("id,v\n,\n1,\"a\nb\"\n"), "id,v\n\n1,\"a\nb\"\n");
    assert!(matches!(table_rows(""), Cow::Borrowed("")));
    assert_eq!(past_sep("\u{feff}sep=;\r\nfile;role\n"), "file;role\n");
    assert_eq!(past_sep("sep=me\nfile\n"), "sep=me\nfile\n");
}
