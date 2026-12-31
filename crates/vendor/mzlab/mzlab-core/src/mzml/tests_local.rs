//! One broken place of an mzML costs what it lies in and nothing else: a tag cut in the text, foreign bytes, an end tag that is gone, a break outside
//! the spectra. The scan table and the parser count the same spectra, and every loss is told. All numbers are invented.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]
use super::tests_damaged::{file, Bad};
use super::Item;
use crate::readers::{Losses, SPECTRUM_DAMAGED};
use crate::scantable;

fn whole() -> String {
    String::from_utf8(file(Bad::Whole, false)).unwrap()
}

/// The (id, points) of the spectra and the account of the parse, with the check that helper threads and the scan table see the same spectra.
fn read(b: &[u8]) -> (Vec<(String, usize)>, usize, Losses) {
    let (mut spectra, mut traces) = (Vec::new(), 0);
    let l = super::parse_counted(b, &mut |it| match it {
        Item::Spectrum(s) => spectra.push((s.id, s.mz.len())),
        Item::Chromatogram(_) => traces += 1,
        _ => {}
    })
    .unwrap();
    let mut helped = Vec::new();
    let same = super::help::pool::parse_helped(
        b,
        &mut |it| {
            if let Item::Spectrum(s) = it {
                helped.push((s.id, s.mz.len()));
            }
        },
        2,
        false,
    )
    .unwrap();
    assert_eq!((&helped, same), (&spectra, l));
    let (table, _) = scantable::read_counted(&mut b.to_vec(), b.len() as u64, None).unwrap();
    let ids: Vec<String> = table.rows.iter().map(|r| r.native.to_string()).collect();
    assert_eq!(ids, spectra.iter().map(|s| s.0.clone()).collect::<Vec<_>>());
    (spectra, traces, l)
}

/// `s` with the bytes from the `from`-th character after `anchor` replaced: `cut` of them by `put`.
fn spoil(s: &str, anchor: &str, from: usize, cut: usize, put: &[u8]) -> Vec<u8> {
    let at = s.find(anchor).unwrap() + from;
    [&s.as_bytes()[..at], put, &s.as_bytes()[at + cut..]].concat()
}

/// The points of the six spectra when the ones in `gone` have none.
fn points(gone: &[usize]) -> Vec<(String, usize)> {
    (0..6)
        .map(|i| (format!("scan={i}"), if gone.contains(&i) { 0 } else { 5 }))
        .collect()
}

#[test]
fn a_break_inside_a_spectrum_costs_that_spectrum() {
    let s = whole();
    let inside = "id=\"scan=2\"";
    let cases: [(&str, Vec<u8>); 7] = [
        // the tag stops in the middle and the next one starts
        ("cut tag", spoil(&s, inside, 40, 38, b"")),
        ("a value in the name", spoil(&s, inside, 40, 28, b"")),
        // two tags become one, its attributes make no sense
        ("fused tags", spoil(&s, inside, 76, 5, b"")),
        ("zeros", spoil(&s, inside, 90, 40, &[0; 40])),
        ("not UTF-8", spoil(&s, inside, 90, 40, &[0xff; 40])),
        ("stray <", spoil(&s, inside, 86, 0, b"<")),
        ("lost bytes", spoil(&s, inside, 70, 200, b"")),
    ];
    for (what, b) in cases {
        let (sp, traces, l) = read(&b);
        assert_eq!(sp, points(&[2]), "{what}");
        assert_eq!(traces, 1, "{what}");
        assert_eq!(
            (l.declared, l.read, l.cause),
            (6, 5, SPECTRUM_DAMAGED),
            "{what}"
        );
    }
}

#[test]
fn two_spectra_never_become_one() {
    // the end of scan 2 and the start of scan 3 are gone: what is left of 3 never fills 2
    let s = whole();
    let (a, b) = (
        s.find("id=\"scan=2\"").unwrap() + 400,
        s.find("id=\"scan=3\"").unwrap() + 400,
    );
    let cut = [&s.as_bytes()[..a], &s.as_bytes()[b..]].concat();
    let (sp, _, l) = read(&cut);
    assert_eq!(sp.len(), 5);
    assert!(
        sp.iter()
            .all(|(id, n)| *n == if id == "scan=2" { 0 } else { 5 }),
        "{sp:?}"
    );
    assert!(l.partial());
    // only the end tag of scan 2 is gone: the next spectrum closes it
    let end = s.find("<spectrum index=\"3\"").unwrap() - "</spectrum>".len();
    let open = [&s.as_bytes()[..end], &s.as_bytes()[end + 11..]].concat();
    let (sp, _, l) = read(&open);
    assert_eq!(sp, points(&[2]));
    assert_eq!((l.read, l.cause), (5, SPECTRUM_DAMAGED));
}

#[test]
fn an_empty_spectrum_tag_is_a_spectrum() {
    let s = whole();
    let a = s.find("<spectrum index=\"2\"").unwrap();
    let b = s.find("<spectrum index=\"3\"").unwrap();
    let e = format!(
        "{}<spectrum index=\"2\" id=\"scan=2\" defaultArrayLength=\"0\"/>{}",
        &s[..a],
        &s[b..]
    );
    let (sp, _, l) = read(e.as_bytes());
    assert_eq!(sp, points(&[2]));
    assert_eq!(l, Losses::complete(6));
}

#[test]
fn a_break_outside_the_spectra_is_told_and_costs_none() {
    let s = whole();
    let head = s.replacen("<run>", "<run></processingMethod>", 1);
    let after = s.replacen("</spectrumList>", "</spec", 1);
    let end = s.replacen("</run></mzML>", "", 1);
    for (what, b) in [("header", head), ("list end", after), ("no end", end)] {
        let (sp, traces, l) = read(b.as_bytes());
        assert_eq!((sp, traces), (points(&[]), 1), "{what}");
        assert_eq!(
            (l.read, l.traces, l.cause),
            (6, 1, SPECTRUM_DAMAGED),
            "{what}"
        );
    }
}

/// What a sound file may hold besides: text after the root, a `<` that a writer left unescaped in a value.
#[test]
fn oddities_that_cost_nothing_are_not_told() {
    let s = whole();
    for tail in ["\n\0\0\0", "\n<a b=", "\n</x>"] {
        let (sp, _, l) = read(format!("{s}{tail}").as_bytes());
        assert_eq!((sp, l.partial()), (points(&[]), false), "{tail:?}");
    }
    let t = s.replacen("<run", "<sourceFile id=\"a\" location=\"<PATH>\"/><run", 1);
    assert_ne!(t, s);
    let (sp, _, l) = read(t.as_bytes());
    assert_eq!((sp, l.partial()), (points(&[]), false));
}

#[test]
fn a_value_that_is_no_number_is_told_and_the_points_stay() {
    let s = whole();
    for (what, from, to) in [
        (
            "level",
            r#""MS:1000511" value="1""#,
            r#""MS:1000511" value="x""#,
        ),
        (
            "big level",
            r#""MS:1000511" value="1""#,
            r#""MS:1000511" value="99999""#,
        ),
        (
            "level 1.5",
            r#""MS:1000511" value="1""#,
            r#""MS:1000511" value="1.5""#,
        ),
        (
            "tic",
            r#""MS:1000285" value="150""#,
            r#""MS:1000285" value="1x0""#,
        ),
        (
            "rt",
            r#""MS:1000016" value="1""#,
            r#""MS:1000016" value="1.x""#,
        ),
    ] {
        let at = s.find("id=\"scan=2\"").unwrap();
        let b = format!("{}{}", &s[..at], s[at..].replacen(from, to, 1));
        assert_ne!(b, s, "{what}");
        let (sp, _, l) = read(b.as_bytes());
        assert_eq!(sp, points(&[]), "{what}");
        assert_eq!((l.read, l.cause), (5, SPECTRUM_DAMAGED), "{what}");
        let (_, t) =
            scantable::read_counted(&mut b.clone().into_bytes(), b.len() as u64, None).unwrap();
        assert_eq!((t.read, t.cause), (5, SPECTRUM_DAMAGED), "{what}");
    }
}

#[test]
fn a_block_written_twice_is_told() {
    // the start of the file again in the middle of its first spectrum: a second spectrum list, and the spectra are all there
    let s = whole();
    let at = s.find("id=\"scan=0\"").unwrap() + 60;
    let b = format!("{}{}", &s[..at], s);
    let (sp, _, l) = read(b.as_bytes());
    assert_eq!(sp[1..], points(&[]));
    assert_eq!((l.declared, l.read, l.cause), (7, 6, SPECTRUM_DAMAGED));
}

#[test]
fn an_array_length_of_its_own_overrides_the_default_one() {
    let own = whole()
        .replace("<binaryDataArray>", "<binaryDataArray arrayLength=\"5\">")
        .replace("defaultArrayLength=\"5\"", "defaultArrayLength=\"9\"");
    let (sp, _, l) = read(own.as_bytes());
    assert_eq!((sp, l), (points(&[]), Losses::complete(6)));
    // one array of another length than the other is damage
    let at = own.find("id=\"scan=2\"").unwrap();
    let one = format!(
        "{}{}",
        &own[..at],
        own[at..].replacen("arrayLength=\"5\"", "arrayLength=\"4\"", 1)
    );
    assert_eq!(read(one.as_bytes()).0, points(&[2]));
}

#[test]
fn base64_without_the_padding_is_read() {
    let s = whole();
    assert!(s.contains("=</binary>"));
    let bare = s
        .replace("==</binary>", "</binary>")
        .replace("=</binary>", "</binary>");
    let (sp, traces, l) = read(bare.as_bytes());
    assert_eq!((sp, traces, l), (points(&[]), 1, Losses::complete(6)));
}

#[test]
fn chromatograms_before_the_spectra_are_found() {
    let s = whole();
    let (a, b) = (
        s.find("<spectrumList").unwrap(),
        s.find("<chromatogramList").unwrap(),
    );
    let end = s.find("</run>").unwrap();
    let turned = format!("{}{}{}{}", &s[..a], &s[b..end], &s[a..b], &s[end..]);
    let (sp, traces, l) = read(turned.as_bytes());
    assert_eq!((sp, traces, l), (points(&[]), 1, Losses::complete(6)));
    let t = scantable::read(&mut turned.clone().into_bytes(), turned.len() as u64).unwrap();
    assert_eq!(t.chromatograms.as_ref().map(Vec::len), Some(1));
}

#[test]
fn a_damaged_trace_leaves_the_other_traces() {
    // the index reader gives a damaged trace no points when it reads many, and an error when that one is asked for
    let s = whole().replacen("id=\"TIC\"", "id=\"SRM SIC Q1=300.5 Q3=100.5\"", 1);
    let at = s.find("id=\"SRM").unwrap();
    let bad = format!(
        "{}{}",
        &s[..at],
        s[at..].replacen("<binary>", "<binary>!", 1)
    )
    .into_bytes();
    let size = bad.len() as u64;
    let mut m = crate::mzmlhead::Mzml::new(bad, size);
    let c = m.chromatograms(0).unwrap();
    let mut got = Vec::new();
    m.chromatograms_each(&[&c[0]], |_, p| got.push(p)).unwrap();
    assert_eq!(got, [(Vec::new(), Vec::new())]);
    assert_eq!(m.chromatogram(&c[0]).unwrap_err().key, "err.file.base64");
}
