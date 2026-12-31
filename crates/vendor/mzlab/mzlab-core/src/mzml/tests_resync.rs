//! An mzML with one broken XML element opens with all the other spectra, the loss counted (`warn.file.damaged`): the same alone, with helper threads
//! and through the plain parser. All numbers are invented.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]
use super::tests_damaged::{file, Bad};
use super::Item;
use crate::readers::SPECTRUM_DAMAGED;

fn run(b: &[u8], helpers: usize) -> (Vec<Item>, crate::readers::Losses) {
    let mut out = Vec::new();
    let l = super::help::pool::parse_helped(b, &mut |it| out.push(it), helpers, false).unwrap();
    (out, l)
}

fn ids(items: &[Item]) -> Vec<String> {
    items
        .iter()
        .filter_map(|i| match i {
            Item::Spectrum(s) => Some(s.id.clone()),
            _ => None,
        })
        .collect()
}

/// `file` with the text of the first `binary` closing tag of spectrum 2 spoiled the way `how` says.
fn broken(how: &str) -> Vec<u8> {
    let s = String::from_utf8(file(Bad::Whole, false)).unwrap();
    let at = s.find("id=\"scan=2\"").unwrap();
    let end = at + s[at..].find("</binary>").unwrap();
    let mut out = s.clone();
    out.replace_range(end..end + "</binary>".len(), how);
    out.into_bytes()
}

const SPOILS: [&str; 3] = ["</bin####>", "</binary", "<<binary>"];

#[test]
fn one_broken_element_keeps_the_header_of_one_spectrum_and_counts_it() {
    for how in SPOILS {
        let b = broken(how);
        let want = run(&b, 0);
        assert_eq!(want.1.cause, SPECTRUM_DAMAGED, "{how}");
        assert_eq!((want.1.declared, want.1.read), (6, 5), "{how}");
        // the broken spectrum stays as its header with no points (the table and the engine agree on the count), the others whole
        let sp: Vec<_> = want
            .0
            .iter()
            .filter_map(|i| match i {
                Item::Spectrum(s) => Some((s.id.as_str(), s.mz.len())),
                _ => None,
            })
            .collect();
        assert_eq!(
            sp,
            [
                ("scan=0", 5),
                ("scan=1", 5),
                ("scan=2", 0),
                ("scan=3", 5),
                ("scan=4", 5),
                ("scan=5", 5)
            ],
            "{how}"
        );
        let r = super::read(&b[..]).unwrap();
        assert_eq!(r.spectra.len(), 6, "{how}");
        assert_eq!(
            r.chromatograms.len(),
            1,
            "the trace after the list is found: {how}"
        );
        for helpers in [1, 3] {
            assert_eq!(run(&b, helpers), want, "{how}, {helpers} helpers");
        }
    }
}

#[test]
fn a_broken_trace_is_counted_and_the_spectra_stay() {
    let s = String::from_utf8(file(Bad::Whole, false)).unwrap();
    let at = s.find("id=\"TIC\"").unwrap();
    let end = at + s[at..].find("</binary>").unwrap();
    let mut b = s.clone();
    b.replace_range(end..end + 9, "</bin####>");
    let (items, l) = run(b.as_bytes(), 0);
    assert_eq!(ids(&items).len(), 6);
    assert_eq!((l.declared, l.read, l.traces), (6, 6, 1));
    assert_eq!(l.cause, SPECTRUM_DAMAGED);
    assert!(l.partial());
}

#[test]
fn a_break_outside_the_items_is_told_and_costs_no_spectrum() {
    let s = String::from_utf8(file(Bad::Whole, false)).unwrap();
    let b = s.replacen("<run>", "<run><cvList></bin####></cvList>", 1);
    let r = super::read(b.as_bytes()).unwrap();
    assert!(r.spectra.iter().all(|s| s.mz.len() == 5));
    assert_eq!(
        (r.losses.declared, r.losses.read, r.losses.traces),
        (6, 6, 1)
    );
    assert_eq!(r.losses.cause, SPECTRUM_DAMAGED);
    // with nothing to open the break is the answer
    let none = "<mzML><run></bin####></run></mzML>";
    assert!(super::read(none.as_bytes()).is_err());
}

#[test]
fn a_cut_file_keeps_the_priority_over_the_break() {
    let b = broken("</bin####>");
    let cut = &b[..b.len() - 900];
    assert_eq!(run(cut, 0).1.cause, crate::readers::TRUNCATED);
}
