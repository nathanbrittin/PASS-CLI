//! `spectrum_terms` is the header `spechead` reads from the text `spectrum_head` writes: equal, field by field, on scans made of every optional part
//! (levels 0 to 4, totals given or not, 64-bit intensities, every extra), and refused only for a text the writer would change.
#![allow(clippy::field_reassign_with_default)]

use super::*;
use crate::spechead::{self, Groups};

/// xorshift: the same scans on every run.
struct Case(u64);
impl Case {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
    fn one_in(&mut self, n: u64) -> bool {
        self.next().is_multiple_of(n)
    }
    fn number(&mut self) -> f64 {
        const EDGES: [f64; 8] = [0.0, -0.0, 0.1, 5e-324, 1e21, f64::INFINITY, f64::NAN, -1.5];
        match self.next() % 5 {
            0 => EDGES[(self.next() % 8) as usize],
            1 => f64::from_bits(self.next()),
            _ => (self.next() % 2_000_000) as f64 / 1000.0,
        }
    }
    fn maybe(&mut self) -> Option<f64> {
        self.one_in(2).then(|| self.number())
    }
    /// A text: mostly plain, sometimes with a character the writer escapes or replaces.
    fn text(&mut self, plain: bool) -> String {
        const ODD: [&str; 8] = [
            "a&b",
            "x<y",
            "x>y",
            "say \"hi\"",
            "tab\there",
            "line\nbreak",
            "\u{1}",
            "\u{FFFE}",
        ];
        const FINE: [&str; 6] = [
            "",
            "FTMS + p ESI Full ms [100.0000-1000.0000]",
            "it's",
            " spaced ",
            "µ é 質量",
            "MS:1000744",
        ];
        if !plain && self.one_in(3) {
            return ODD[(self.next() % 8) as usize].to_string();
        }
        FINE[(self.next() % 6) as usize].to_string()
    }
}

#[cfg(feature = "precursori")]
fn given(r: &mut Case, plain: bool) -> CvPar {
    const ACC: [&str; 5] = [
        "MS:1000927",
        "MS:1001581",
        "MS:1000129",
        "MS:1000800",
        "MS:1000045",
    ];
    let p = CvPar::new(ACC[(r.next() % 5) as usize], &r.text(plain), r.number());
    if r.one_in(2) {
        p.with_unit("UO:0000028", "millisecond")
    } else {
        p
    }
}

#[cfg(feature = "precursori")]
fn precursor(r: &mut Case, plain: bool) -> Precursore {
    const ENERGY: [&str; 4] = ["MS:1000045", "MS:1000138", "MS:1000509", "MS:9999999"];
    Precursore {
        selected_mz: r.maybe(),
        charge: r.one_in(2).then(|| (r.next() % 7) as i32 - 2),
        intensity: r.maybe(),
        iso_target: r.maybe(),
        iso_lower: r.maybe(),
        iso_upper: r.maybe(),
        activation: (0..r.next() % 3)
            .map(|_| ("MS:1000422".to_string(), r.text(plain)))
            .collect(),
        energy: r
            .one_in(2)
            .then(|| (ENERGY[(r.next() % 4) as usize].to_string(), r.number())),
        spectrum_ref: r.one_in(2).then(|| r.text(plain)),
        // no ms_level: the random stream (and so the pinned cases) stays as it was
        ms_level: None,
    }
}

fn scan(r: &mut Case, plain: bool) -> (Spectrum, SpectrumExtra) {
    let n = (r.next() % 6) as usize;
    let mut sp = Spectrum {
        id: r.text(plain),
        level: (r.next() % 5) as u8,
        rt: r.number(),
        polarity: (r.next() % 3) as i8 - 1,
        profile: r.one_in(2),
        filter: r.text(plain),
        precursor: r.maybe(),
        mz: (0..n).map(|_| r.number()).collect(),
        intensity: (0..n).map(|_| r.number() as f32).collect(),
        ..Spectrum::default()
    };
    if r.one_in(4) {
        sp.wide = Some((0..n).map(|_| r.number()).collect());
    }
    let mut e = SpectrumExtra::default();
    e.sim = r.one_in(3);
    e.observed = r.one_in(2);
    e.window = r.one_in(2).then(|| (r.number(), r.number()));
    e.ce = r.maybe();
    e.iso_half = r.maybe();
    e.product = r.maybe();
    e.product_half = r.maybe();
    e.no_window = r.one_in(5);
    e.beam = r.one_in(2);
    e.tic = r.maybe();
    e.preset = r.one_in(2).then(|| r.next() as u32);
    e.charge = r.one_in(2).then(|| r.next() as i32);
    e.declustering = r.maybe();
    e.fill_ms = r.maybe();
    for _ in 0..r.next() % 4 {
        let name = match r.next() % 4 {
            0 => "opentfraw.resolution".to_string(),
            1 => "cv:MS:1000341".to_string(),
            _ => r.text(plain),
        };
        e.params.push((name, r.text(plain)));
    }
    #[cfg(feature = "precursori")]
    {
        e.base_peak = r.one_in(2).then(|| (r.number(), r.number()));
        e.cv_params = (0..r.next() % 3).map(|_| given(r, plain)).collect();
        e.scan_params = (0..r.next() % 3).map(|_| given(r, plain)).collect();
        e.precursors = (0..r.next() % 4).map(|_| precursor(r, plain)).collect();
    }
    (sp, e)
}

fn read_back(k: usize, sp: &Spectrum, e: &SpectrumExtra) -> spechead::Head {
    spechead::parse(&spectrum_head(k, sp, e), &Groups::new()).expect("a header")
}

#[test]
fn the_built_header_is_the_one_read_from_the_text() {
    let mut r = Case(0x9E37_79B9_7F4A_7C15);
    for k in 0..20_000 {
        let (sp, e) = scan(&mut r, true);
        let built = spectrum_terms(k, &sp, &e).expect("plain texts: built with no text");
        assert_eq!(built, read_back(k, &sp, &e), "scan {k}: {sp:?} {e:?}");
    }
}

/// A text the writer escapes or replaces: the header is refused, or it is still the one read from the text; some are refused, some are not.
#[test]
fn a_text_the_writer_changes_is_refused_never_wrong() {
    let mut r = Case(0xD1B5_4A32_D192_ED03);
    let (mut refused, mut built) = (0, 0);
    for k in 0..20_000 {
        let (sp, e) = scan(&mut r, false);
        match spectrum_terms(k, &sp, &e) {
            Some(h) => {
                assert_eq!(h, read_back(k, &sp, &e), "scan {k}: {sp:?} {e:?}");
                built += 1;
            }
            None => refused += 1,
        }
    }
    assert!(
        refused > 1000 && built > 1000,
        "{refused} refused, {built} built"
    );
}

/// More terms or precursors than `spechead` keeps: refused, the text decides what is kept.
#[test]
fn a_header_longer_than_the_reader_keeps_is_refused() {
    let sp = Spectrum::default();
    let mut e = SpectrumExtra::default();
    e.params = (0..spechead::MAX_TERMS)
        .map(|i| (format!("p{i}"), String::new()))
        .collect();
    assert!(spectrum_terms(0, &sp, &e).is_none());
    e.params.truncate(100);
    assert!(spectrum_terms(0, &sp, &e).is_some());
    #[cfg(feature = "precursori")]
    {
        e.precursors = vec![Precursore::default(); spechead::MAX_STAGES + 1];
        assert!(spectrum_terms(0, &sp, &e).is_none());
    }
}

/// A summed spectrum writes its combination term and two scans; the reader gives the range back, and the built header is the one read from the text.
#[test]
fn a_combined_spectrum_keeps_its_term_and_its_time_range() {
    let sp = Spectrum {
        level: 1,
        rt: 1.5,
        mz: vec![100.0],
        intensity: vec![1.0],
        ..Default::default()
    };
    let e = SpectrumExtra {
        combination: Some(571),
        rt_end: Some(2.25),
        ..Default::default()
    };
    let h = read_back(0, &sp, &e);
    assert_eq!(h.combination(), Some(571));
    assert_eq!((h.rt_minutes(), h.rt_end_minutes()), (1.5, Some(2.25)));
    assert!(spectrum_head(0, &sp, &e).contains("<scanList count=\"2\">"));
    assert_eq!(spectrum_terms(0, &sp, &e).expect("plain"), h);
    // without a combination the end time is not written, and nothing changes for a plain scan
    let plain = SpectrumExtra {
        rt_end: Some(2.25),
        ..Default::default()
    };
    let h = read_back(0, &sp, &plain);
    assert_eq!((h.combination(), h.rt_end_minutes()), (None, None));
    assert_eq!(spectrum_terms(0, &sp, &plain).expect("plain"), h);
}

#[test]
fn a_header_with_an_untimed_scan_gives_no_end_time() {
    let xml = "<spectrum id=\"s\"><scanList count=\"2\"><scan><cvParam cvRef=\"MS\" accession=\"MS:1000016\" name=\"scan start time\" value=\"1\" unitName=\"minute\"/></scan><scan/></scanList>";
    let h = spechead::parse(xml, &Groups::new()).expect("a header");
    assert_eq!(h.rt_end_minutes(), None);
}
