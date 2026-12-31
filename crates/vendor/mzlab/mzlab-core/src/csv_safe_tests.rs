use super::*;

#[test]
fn formula_starts_get_a_quote_and_round_trip() {
    for s in ["=1+1", "+x", "@SUM(A1)", "-cmd", "\tx", "\rx"] {
        let w = text_cell(s);
        assert_eq!(w, format!("'{s}"));
        assert_eq!(strip_guard(&w), s);
    }
}

#[test]
fn ordinary_names_and_numbers_do_not_change() {
    for s in [
        "(-)-epicatechin",
        "2-chlorophenol",
        "-0.5x",
        "",
        "plain",
        "'quoted",
        "'",
    ] {
        if s == "-0.5x" {
            assert_eq!(text_cell(s), "'-0.5x"); // text, not a number: the number writer never calls this
            continue;
        }
        assert_eq!(text_cell(s), s);
        assert_eq!(strip_guard(s), s);
    }
}

#[test]
fn already_text_numbers_keep_their_sign() {
    for s in ["-0.5", "+3", "-1e-3", "5", "+", "-"] {
        assert_eq!(safe_cell(s), s);
    }
    for s in ["=1+1", "-cmd", "@SUM(A1)", "-1+1"] {
        assert_eq!(safe_cell(s), format!("'{s}"));
    }
}

#[test]
fn a_number_with_a_leading_tab_or_cr_is_still_guarded() {
    assert_eq!(safe_cell("\t3"), "'\t3");
    assert_eq!(safe_cell("\r-0.5"), "'\r-0.5");
}

fn cut(text: &str) -> Vec<(usize, &str)> {
    super::records(text).collect()
}

#[test]
fn a_line_break_in_a_quoted_cell_does_not_end_the_record() {
    let text = "id,note\r\n1,\"two\r\nlines\"\r\n\n2,\"a \"\"b\"\"\nc\",x\n3,z";
    let want = [
        (1, "id,note"),
        (2, "1,\"two\r\nlines\""),
        (4, ""),
        (5, "2,\"a \"\"b\"\"\nc\",x"),
        (7, "3,z"),
    ];
    assert_eq!(cut(text), want);
}

#[test]
fn a_stray_quote_does_not_swallow_the_rows_after_it() {
    for (text, n) in [
        ("a;b\n1;5\" column\n2;5\" column\n", 3), // not at the start of a cell
        ("a;b\n1;\"open\n2;y\n", 3),              // never closed
        ("# a, \"b\nx,y\n1,\"z\"\n", 3),          // a comment
    ] {
        assert_eq!(cut(text).len(), n, "{text}");
        assert_eq!(cut(text).last().unwrap().0, n);
    }
    let far = format!("a,\"b\n{}c\",d\n", "1,2\n".repeat(10_000)); // longer than a cell can be
    assert_eq!(cut(&far).len(), 10_002);
}
