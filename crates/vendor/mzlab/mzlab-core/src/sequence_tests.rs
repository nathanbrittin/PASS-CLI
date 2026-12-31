//! Synthetic sequence files, written byte by byte from the layout (no real sequence is copied into the repository).
use super::*;
use crate::json::parse;

fn u16s(s: &str) -> Vec<u8> {
    s.encode_utf16().flat_map(u16::to_le_bytes).collect()
}
fn fixed(s: &str, n: usize) -> Vec<u8> {
    let mut b = u16s(s);
    b.resize(n, 0);
    b
}
fn pascal(s: &str) -> Vec<u8> {
    let mut b = u32::try_from(s.encode_utf16().count())
        .unwrap()
        .to_le_bytes()
        .to_vec();
    b.extend(u16s(s));
    b
}
fn header(version: u32) -> Vec<u8> {
    let mut b = MAGIC.to_le_bytes().to_vec();
    b.extend(fixed("Finnigan", 18));
    b.extend([0u8; 16]);
    b.extend(version.to_le_bytes());
    for (ft, t1, t2) in [
        (
            133_000_000_000_000_000u64,
            "Xcalibur_System",
            "Instrument A",
        ),
        (0, "", ""),
    ] {
        b.extend(ft.to_le_bytes());
        b.extend(fixed(t1, 50));
        b.extend(fixed(t2, 50));
        b.extend(0u32.to_le_bytes());
    }
    b.extend([0u8; 64]);
    b.extend(fixed("", 1028));
    assert_eq!(b.len(), HEADER);
    b
}
/// A row of the layout of version 63 and later: the injection block, 14 texts, 2 texts, a number, 15 texts.
fn row(n: u32, vial: &str, file: &str, head: [u32; 2], label: &str) -> Vec<u8> {
    let mut b = Vec::new();
    for x in [head[0], n, head[1]] {
        b.extend(x.to_le_bytes());
    }
    b.extend(fixed(vial, 12));
    for x in [2.5f64, 0.0, 0.0, 0.0, 1.0] {
        b.extend(x.to_le_bytes());
    }
    let mut t = vec![String::new(); 14];
    t[2] = format!("id{n}");
    t[4] = label.into();
    t[9] = r"C:\methods\inst".into();
    t[11] = file.into();
    t[12] = r"C:\data".into();
    t[13] = vial.into();
    for s in &t {
        b.extend(pascal(s));
    }
    b.extend(pascal(""));
    b.extend(pascal(""));
    b.extend(0u32.to_le_bytes());
    for _ in 0..15 {
        b.extend(pascal(""));
    }
    b
}
fn file(version: u32, rows: &[Vec<u8>], plate: &str) -> Vec<u8> {
    let mut b = header(version);
    let n = u32::try_from(rows.len()).unwrap().to_le_bytes();
    b.extend(n);
    b.extend([7u8; 96]);
    for name in ["Study", "Client", "Laboratory", "Company", "Phone"] {
        b.extend(pascal(name));
    }
    b.extend(pascal(plate));
    for _ in 1..SLOTS {
        b.extend(pascal(""));
    }
    b.extend(n);
    for r in rows {
        b.extend(r);
    }
    b
}
fn three() -> Vec<Vec<u8>> {
    vec![
        row(0, "1:A,1", "s_001", [0, 0], ""),
        row(1, "1:A,2", "s_002", [0, 0], ""),
        row(2, "1:A,3", "s_003", [0, 0], ""),
    ]
}

#[test]
fn versions_63_64_66_read_every_row() {
    for v in [63, 64, 66] {
        let s = read(&file(v, &three(), "48 Well Plate"), "a.sld").unwrap();
        assert_eq!(
            (s.version, s.declared, s.rows.len(), s.cut),
            (v, 3, 3, None)
        );
        assert_eq!(
            s.field_names,
            ["Study", "Client", "Laboratory", "Company", "Phone"]
        );
        assert_eq!(
            s.table_strings.first().map(String::as_str),
            Some("48 Well Plate")
        );
        let r = &s.rows[1];
        assert_eq!(
            (
                r.number,
                r.vial.as_str(),
                r.raw_file.as_str(),
                r.sample_id.as_str()
            ),
            (1, "1:A,2", "s_002", "id1")
        );
        assert_eq!((r.injection_volume, r.dilution), (2.5, 1.0));
        assert_eq!(
            (r.instrument_method.as_str(), r.data_folder.as_str()),
            (r"C:\methods\inst", r"C:\data")
        );
        assert_eq!(s.audit_start.tag2, "Instrument A");
        assert!(s.audit_start.time > 1.0e9 && s.audit_end.time == 0.0);
    }
}

#[test]
fn the_whole_vial_is_the_text_after_the_methods() {
    // the injection block holds six characters; a longer vial is cut there and complete in the row's text
    let s = read(
        &file(66, &[row(0, "1:A,12345", "x", [0, 0], "")], ""),
        "a.sld",
    )
    .unwrap();
    assert_eq!(s.rows[0].vial, "1:A,12345");
}

/// The member at a dotted path of a parsed document.
fn path<'a>(v: &'a Value, p: &str) -> Option<&'a Value> {
    p.split('.').try_fold(v, |v, k| v.get(k))
}

#[test]
fn the_document_follows_its_schema_and_keeps_absent_values_absent() {
    let s = read(&file(66, &three(), ""), "a.sld").unwrap();
    let d = parse(to_json(&s).as_bytes()).unwrap();
    assert_eq!(path(&d, "schema").and_then(Value::str), Some("sequence/1"));
    assert_eq!(
        path(&d, "origin.verified").and_then(Value::bool),
        Some(true)
    );
    assert_eq!(path(&d, "read.rows_read").and_then(Value::f64), Some(3.0));
    let r = d.get("rows").and_then(|r| r.at(0)).unwrap();
    assert!(
        r.get("comment").is_none()
            && r.get("user_labels").is_none()
            && r.get("processing_method").is_none()
    );
    assert_eq!(r.get("row").and_then(Value::f64), Some(1.0));
    // only the column description is not decoded here, kept by size and SHA-1
    assert_eq!(d.get("warnings").unwrap().arr().len(), 1);
    assert_eq!(d.get("fields").unwrap().arr().len(), 2);
    let schema = parse(include_bytes!("../../../docs/schemi/sequence-1.json")).unwrap();
    for k in schema.get("required").unwrap().arr() {
        assert!(d.get(k.str().unwrap()).is_some(), "{k:?}");
    }
    let known = schema.get("properties").unwrap();
    for (k, _) in d.entries() {
        assert!(known.get(k).is_some(), "{k} is not in the schema");
    }
    let row_known = path(&schema, "properties.rows.items.properties").unwrap();
    for (k, _) in r.entries() {
        assert!(row_known.get(k).is_some(), "row.{k} is not in the schema");
    }
}

#[test]
fn numbers_and_texts_no_field_names_are_reported_when_they_hold_something() {
    let quiet = read(&file(66, &three(), ""), "a.sld").unwrap();
    assert_eq!(quiet.undecoded.len(), 1);
    let odd = read(
        &file(
            66,
            &[
                row(0, "1", "a", [0, 5], ""),
                row(1, "2", "b", [0, 0], "lab"),
            ],
            "",
        ),
        "a.sld",
    )
    .unwrap();
    assert!(odd
        .undecoded
        .iter()
        .any(|(p, b)| p.starts_with("Row head") && b.len() == 24 && b.iter().any(|&x| x != 0)));
    assert_eq!(odd.rows[1].user_labels[0], "lab");
}

#[test]
fn a_version_in_the_range_but_not_verified_is_said() {
    let s = read(&file(60, &three(), ""), "a.sld").unwrap();
    assert!(s
        .undecoded
        .iter()
        .any(|(p, _)| p.starts_with("Row layout of version 60")));
    let d = parse(to_json(&s).as_bytes()).unwrap();
    assert_eq!(
        path(&d, "origin.verified").and_then(Value::bool),
        Some(false)
    );
}

#[test]
fn bytes_after_the_last_row_are_kept_by_count_and_sha1() {
    let mut b = file(66, &three(), "");
    b.extend([9u8; 5]);
    let s = read(&b, "a.sld").unwrap();
    let text = to_json(&s);
    assert!(text.contains("Bytes after the last row") && text.contains("undecoded sha1"));
    assert_eq!(s.rows.len(), 3);
}

#[test]
fn a_file_that_is_not_a_sequence_or_has_an_unknown_version_is_refused_with_its_own_key() {
    assert_eq!(read(b"", "a.sld").unwrap_err().key, "err.file.notSld");
    assert_eq!(
        read(b"PK\x03\x04 not a sequence", "a.sld").unwrap_err().key,
        "err.file.notSld"
    );
    let e = read(&file(80, &three(), ""), "a.sld").unwrap_err();
    assert_eq!(
        (
            e.key,
            e.params.iter().any(|(k, v)| *k == "version" && v == "80")
        ),
        ("err.file.sldVersion", true)
    );
    assert_eq!(
        read(&file(40, &three(), ""), "a.sld").unwrap_err().key,
        "err.file.sldVersion"
    );
}

#[test]
fn a_file_cut_anywhere_never_panics_and_keeps_the_rows_it_has() {
    let whole = file(66, &three(), "plate");
    let mut kept = 0;
    for n in 0..whole.len() {
        match read(&whole[..n], "a.sld") {
            Ok(s) => {
                assert!(s.rows.len() < 3 && s.cut == Some((s.rows.len(), 3)), "{n}");
                kept = kept.max(s.rows.len());
                let text = to_json(&s);
                assert!(text.contains("meta.truncated"));
            }
            Err(e) => assert!(
                e.key == "err.file.notSld"
                    || e.key == "err.file.sldCut"
                    || e.key == "err.file.sldVersion",
                "{n}: {}",
                e.key
            ),
        }
    }
    assert_eq!(kept, 2);
}

#[test]
fn damaged_counts_and_lengths_never_panic() {
    let whole = file(66, &three(), "");
    for at in (0..whole.len()).step_by(7) {
        for v in [0x00u8, 0xff, 0x7f] {
            let mut b = whole.clone();
            b[at] = v;
            if let Ok(s) = read(&b, "a.sld") {
                let _ = to_json(&s);
            }
        }
    }
    // a huge declared count with no rows behind it reads nothing and says so
    let mut b = file(66, &[], "");
    let at = HEADER;
    b[at..at + 4].copy_from_slice(&u32::MAX.to_le_bytes());
    let end = b.len() - 4;
    b[end..].copy_from_slice(&u32::MAX.to_le_bytes());
    assert_eq!(read(&b, "a.sld").unwrap_err().key, "err.file.sldCut");
    // a table that declares no row is valid and empty
    let empty = read(&file(66, &[], ""), "a.sld").unwrap();
    assert_eq!((empty.rows.len(), empty.cut), (0, None));
}

#[test]
fn a_number_that_is_not_finite_is_left_out_and_said() {
    let mut r = row(0, "1", "a", [0, 0], "");
    // the injection volume is the first f64 after the three numbers and the 12-byte vial
    r[24..32].copy_from_slice(&f64::NAN.to_le_bytes());
    let s = read(&file(66, &[r], ""), "a.sld").unwrap();
    let text = to_json(&s);
    assert!(!text.contains("null") && !text.contains("injection_volume"));
    assert!(text.contains("sample_weight") && text.contains("Row numbers that are not finite"));
}
