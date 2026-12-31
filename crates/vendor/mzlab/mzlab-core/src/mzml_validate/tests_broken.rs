//! Files broken on purpose: each one has its own error and no other.
use super::tests::{errors, report, show_all, written};
use crate::mzmlwrite::Options;
use sha1::{Digest as _, Sha1};

fn indexed() -> Vec<u8> {
    written(true, Options::default(), true)
}

/// Replaces the first `from` with `to` of the same length.
fn swap(mut b: Vec<u8>, from: &str, to: &str) -> Vec<u8> {
    assert_eq!(from.len(), to.len(), "a same-length edit keeps the offsets");
    let at = b
        .windows(from.len())
        .position(|w| w == from.as_bytes())
        .unwrap_or_else(|| panic!("{from} is not in the file"));
    b[at..at + from.len()].copy_from_slice(to.as_bytes());
    b
}

/// Writes the SHA-1 of the file into `fileChecksum`, so that an edit leaves the checksum right.
fn rehash(mut b: Vec<u8>) -> Vec<u8> {
    let tag = b"<fileChecksum>";
    let at = b.windows(tag.len()).position(|w| w == tag).unwrap() + tag.len();
    let hex: String = Sha1::digest(&b[..at])
        .iter()
        .map(|x| format!("{x:02x}"))
        .collect();
    b[at..at + 40].copy_from_slice(hex.as_bytes());
    b
}

/// The text after `key` with its last digit changed (`10` -> `11`, `19` -> `10`).
fn bump(b: Vec<u8>, key: &str) -> Vec<u8> {
    let at = b
        .windows(key.len())
        .position(|w| w == key.as_bytes())
        .unwrap()
        + key.len();
    let end = at + b[at..].iter().position(|c| !c.is_ascii_digit()).unwrap();
    let mut out = b;
    out[end - 1] = b'0' + (out[end - 1] - b'0' + 1) % 10;
    out
}

/// The first digit of the stored checksum changed.
fn flip_checksum(mut b: Vec<u8>) -> Vec<u8> {
    let tag = b"<fileChecksum>";
    let at = b.windows(tag.len()).position(|w| w == tag).unwrap() + tag.len();
    b[at] = if b[at] == b'0' { b'1' } else { b'0' };
    b
}

/// `from..=to` (inclusive of `to`) replaced by spaces.
fn blank(mut b: Vec<u8>, from: &str, to: &str) -> Vec<u8> {
    let a = b
        .windows(from.len())
        .position(|w| w == from.as_bytes())
        .unwrap();
    let z = a
        + b[a..]
            .windows(to.len())
            .position(|w| w == to.as_bytes())
            .unwrap()
        + to.len();
    b[a..z].fill(b' ');
    b
}

/// How a case breaks the file (`Swap`, `Bump` and `Blank` keep the length and the checksum right).
enum Edit {
    Swap(&'static str, &'static str),
    Bump(&'static str),
    Blank(&'static str, &'static str),
    FlipChecksum,
    Unsorted,
    CutShort,
}

fn broken(e: &Edit) -> Vec<u8> {
    match e {
        Edit::Swap(a, b) => rehash(swap(indexed(), a, b)),
        Edit::Bump(key) => rehash(bump(indexed(), key)),
        Edit::Blank(a, b) => rehash(blank(indexed(), a, b)),
        Edit::FlipChecksum => flip_checksum(indexed()),
        Edit::Unsorted => written(true, Options::default(), false),
        Edit::CutShort => indexed()[..4000].to_vec(),
    }
}

#[test]
fn twelve_broken_files_each_with_its_own_error() {
    use Edit::*;
    let unit = (
        "unitCvRef=\"UO\" unitAccession=\"UO:0000031\" unitName=\"minute\"",
        "unitCvRef=\"MS\" unitAccession=\"MS:1000040\" unitName=\"m/z\"   ",
    );
    let cases = [
        (
            "offset of a spectrum",
            "index.offset",
            Bump("<offset idRef=\"scan=2\">"),
        ),
        ("SHA-1 of the file", "index.checksum", FlipChecksum),
        (
            "indexListOffset",
            "index.listOffset",
            Bump("<indexListOffset>"),
        ),
        (
            "invented accession",
            "accession",
            Swap("MS:1000285", "MS:1999285"),
        ),
        (
            "name that does not match",
            "name",
            Swap("name=\"total ion current\"", "name=\"total ion curreNt\""),
        ),
        (
            "false count",
            "count",
            Swap("<spectrumList count=\"3\"", "<spectrumList count=\"4\""),
        ),
        (
            "false defaultArrayLength",
            "arrayLength",
            Swap("defaultArrayLength=\"3\"", "defaultArrayLength=\"4\""),
        ),
        ("m/z not in order", "mz.order", Unsorted),
        (
            "no profile or centroid term",
            "required.term",
            Blank("<cvParam cvRef=\"MS\" accession=\"MS:1000127\"", "/>"),
        ),
        (
            "unit the term does not take",
            "unit.notAllowed",
            Swap(unit.0, unit.1),
        ),
        (
            "cvRef not in the cvList",
            "cvRef",
            Swap(
                "cvRef=\"MS\" accession=\"MS:1000285\"",
                "cvRef=\"XS\" accession=\"MS:1000285\"",
            ),
        ),
        (
            "a required element missing",
            "required",
            Blank("<dataProcessingList", "</dataProcessingList>"),
        ),
        ("encodedLength", "encodedLength", Bump("encodedLength=\"")),
        (
            "index that does not count",
            "index",
            Swap("<spectrum index=\"1\"", "<spectrum index=\"2\""),
        ),
        ("file cut short", "xml", CutShort),
    ];
    assert!(cases.len() >= 12);
    for (what, code, edit) in &cases {
        let r = report(&broken(edit));
        assert_eq!(errors(&r), [*code], "{what}:\n{}", show_all(&r));
    }
}

/// The strict XML pass: each edit makes the file not well-formed XML 1.0 (a conforming parser stops there), which quick-xml alone accepts.
#[test]
fn not_well_formed_xml_is_invalid() {
    let good = String::from_utf8(written(false, Options::default(), true)).unwrap();
    assert!(report(good.as_bytes()).is_valid());
    let cases: [(&str, &str, &str); 7] = [
        ("<run id=\"x\"", "<run id=\"x\u{FFFF}\"", "U+FFFF"),
        ("<run id=\"x\"", "<run id=\"x\u{1}\"", "U+0001"),
        ("<run id=\"x\"", "<run id=\"<x>\"", "'<'"),
        ("<run id=\"x\"", "<run id=\"&bogus;\"", "unknown entity"),
        (
            "<run id=\"x\"",
            "<run id=\"&#xFFFE;\"",
            "character reference",
        ),
        (
            "<run id=\"x\"",
            "<run id=\"x\" id=\"y\"",
            "malformed attribute",
        ),
        ("</mzML>", "</mzML><mzML/>", "second root"),
    ];
    for (from, to, why) in cases {
        let b = good.replacen(from, to, 1);
        let r = report(b.as_bytes());
        let p = r
            .problems
            .iter()
            .find(|p| p.code == "xml")
            .unwrap_or_else(|| panic!("{why}: {}", show_all(&r)));
        assert!(
            p.message.contains("not well-formed") && p.message.contains(why),
            "{why}: {}",
            p.message
        );
        assert_eq!(
            errors(&r),
            vec!["xml"],
            "{why}: the pass stops at the first fault"
        );
    }
}

/// A spectrum that says `mzlab.ms_level_unknown` needs no level and no spectrum type; without that userParam the same gap is an error.
#[test]
fn a_spectrum_of_unknown_level_is_not_a_fault_of_the_file() {
    let level = "<cvParam cvRef=\"MS\" accession=\"MS:1000511\" name=\"ms level\" value=\"1\"/>";
    let kind = "<cvParam cvRef=\"MS\" accession=\"MS:1000579\" name=\"MS1 spectrum\" value=\"\"/>";
    let user = "<userParam name=\"mzlab.ms_level_unknown\" value=\"true\"/>";
    let pad = |s: &str, n: usize| format!("{s}{}", " ".repeat(n - s.len()));
    let without = |extra: &str| {
        let b = swap(indexed(), level, &pad(extra, level.len()));
        rehash(swap(b, kind, &" ".repeat(kind.len())))
    };
    assert_eq!(errors(&report(&without(""))), ["required.term"]);
    let r = report(&without(user));
    assert!(errors(&r).is_empty(), "{}", show_all(&r));
}

/// A warning in every spectrum of a long file does not hide the fault after them: the pass goes on, the list stops at a thousand warnings.
#[test]
fn an_error_after_a_thousand_warnings_is_found() {
    let text = String::from_utf8(written(false, Options::default(), true)).unwrap();
    let old =
        "<cvParam cvRef=\"MS\" accession=\"MS:1000505\" name=\"base peak intensity\" value=\"1\"/>";
    let at = text.find("<spectrum ").unwrap();
    let at = at + text[at..].find("<scanList").unwrap();
    let many = |n: usize, end: &str| {
        let body = format!("{}{}{}", &text[..at], old.repeat(n), &text[at..]);
        body.replacen("</run>", end, 1)
    };
    let base = report(text.as_bytes()).warnings();
    let r = report(many(1500, "</run>").as_bytes());
    assert!(r.is_valid(), "{}", show_all(&r));
    assert_eq!((r.warnings(), r.unlisted), (base + 1500, base + 500));
    assert_eq!(r.spectra, report(text.as_bytes()).spectra);
    let last = r.problems.last().unwrap();
    assert_eq!(last.code, "limit");
    assert!(
        super::json_un_file("a", &r).contains(&format!("],\"unlisted_warnings\":{}}}", base + 500))
    );
    let bad = report(many(1500, "").as_bytes());
    assert!(!bad.is_valid(), "the fault after the warnings");
}

/// A repeated id is one fault: each of its index entries is compared with its own place.
#[test]
fn a_repeated_id_gives_no_false_offset_error() {
    let b = swap(indexed(), "id=\"scan=3\"", "id=\"scan=1\"");
    let b = swap(b, "idRef=\"scan=3\"", "idRef=\"scan=1\"");
    let r = report(&rehash(b));
    assert_eq!(errors(&r), ["duplicateId"], "{}", show_all(&r));
}
