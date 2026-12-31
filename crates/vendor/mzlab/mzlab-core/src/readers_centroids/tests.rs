//! `centroidato` leaves alone the scans that the reader gives as centroids.

use super::*;

/// A reader that gives centroid and profile scans alternately (even scans are the file's own centroid list).
struct Alternato {
    campioni: Vec<Sample>,
    indice: Vec<ScanEntry>,
}

fn entry(k: usize) -> ScanEntry {
    ScanEntry {
        id: k.to_string(),
        rt: k as f64,
        livello: 1,
        polarita: 1,
        tic: 0.0,
        base_peak: None,
        filtro: String::new(),
        precursore: None,
        position: None,
    }
}

impl Reader for Alternato {
    fn format(&self) -> Format {
        Format::Altro("finto")
    }
    fn samples(&self) -> &[Sample] {
        &self.campioni
    }
    fn index(&mut self, _c: usize) -> Result<&[ScanEntry]> {
        Ok(&self.indice)
    }
    fn scan(&mut self, _c: usize, k: usize) -> Result<Spectrum> {
        let profile = k % 2 == 1;
        let (mz, y): (Vec<f64>, Vec<f64>) = if profile {
            (0..400)
                .map(|i| {
                    let m = 100.0 + f64::from(i) * 0.01;
                    let g = |c: f64| 1000.0 * (-((m - c) / 0.05).powi(2)).exp();
                    (m, g(101.0) + g(102.5) + g(103.0))
                })
                .unzip()
        } else {
            (vec![101.0, 102.5, 103.0], vec![1000.0, 900.0, 800.0])
        };
        Ok(Spectrum {
            index: k,
            profile,
            mz,
            intensity: y.iter().map(|&v| v as f32).collect(),
            ..Spectrum::default()
        })
    }
    fn scan_header(&mut self, _c: usize, _k: usize) -> Result<Vec<Field>> {
        Ok(Vec::new())
    }
    fn chromatograms(&mut self, _c: usize) -> Result<Vec<ChromatogramEntry>> {
        Ok(Vec::new())
    }
    fn chromatogram(&mut self, _c: usize, _id: &str) -> Result<Chromatogram> {
        Err(crate::error::Error::new("err.test"))
    }
    fn method(&mut self, _c: usize) -> Result<String> {
        Ok(String::new())
    }
}

#[test]
fn centroids_of_the_reader_are_not_touched() {
    let n = 6;
    let l = Alternato {
        campioni: vec![Sample {
            id: 0,
            name: "a".into(),
            scansioni: n,
            size: None,
        }],
        indice: (0..n).map(entry).collect(),
    };
    let mut c = centroidato(Box::new(l));
    for k in 0..n {
        let s = c.scan(0, k).unwrap();
        assert!(!s.profile, "scan {k}");
        if k % 2 == 0 {
            assert_eq!(s.mz, vec![101.0, 102.5, 103.0], "scan {k} kept as is");
            assert_eq!(s.intensity, vec![1000.0, 900.0, 800.0]);
        } else {
            assert!(s.mz.len() < 400, "scan {k} reduced to peaks");
        }
    }
}

fn alternato(n: usize) -> Alternato {
    Alternato {
        campioni: vec![Sample {
            id: 0,
            name: "a".into(),
            scansioni: n,
            size: None,
        }],
        indice: (0..n).map(entry).collect(),
    }
}

/// The two indexes of one decoding are the two built apart, whatever the budget (rounds, scratch file shared by the two builders).
#[test]
fn double_index_equals_the_two_apart() {
    use crate::upload::index_reader_with;
    use std::io::Cursor;
    let n = 301;
    let apart = |centroid: bool, budget: usize, spill: bool| {
        let mut l: Box<dyn Reader> = Box::new(alternato(n));
        if centroid {
            l = centroidato(l);
        }
        let mut out = Cursor::new(Vec::new());
        let mut sp = Cursor::new(Vec::new());
        let (st, sha) = index_reader_with(
            &mut *l,
            0,
            &mut || Ok(vec![]),
            "a.raw",
            &mut out,
            budget,
            spill.then_some(&mut sp as &mut dyn crate::mzidx_spill::Spill),
            None,
            &mut |_| {},
        )
        .unwrap();
        (out.into_inner(), st.peaks, sha)
    };
    for (budget, spill) in [(1usize << 30, false), (1 << 21, true), (1 << 20, true)] {
        let mut l = Centroidato::nuovo(Box::new(alternato(n)));
        let (mut a, mut b) = (Cursor::new(Vec::new()), Cursor::new(Vec::new()));
        let mut sp = Cursor::new(Vec::new());
        let ((sa, sha_a), (sb, sha_b)) = crate::upload::index_reader_twice(
            &mut l,
            0,
            &mut || Ok(vec![]),
            "a.raw",
            &mut a,
            &mut b,
            budget,
            spill.then_some(&mut sp as &mut dyn crate::mzidx_spill::Spill),
            &mut |_| {},
        )
        .unwrap();
        let (pa, peaks_a, sha) = apart(false, 1 << 30, false);
        let (pb, peaks_b, _) = apart(true, 1 << 30, false);
        assert!(
            a.into_inner() == pa,
            "plain index differs (budget {budget}, spill {spill})"
        );
        assert!(
            b.into_inner() == pb,
            "centroid index differs (budget {budget}, spill {spill})"
        );
        assert_eq!((sa.peaks, sb.peaks), (peaks_a, peaks_b));
        assert!(peaks_b < peaks_a, "the profile scans lose points");
        assert_eq!((sha_a, sha_b), (sha.clone(), sha));
    }
}

/// The index of centroids keeps what the record of a run says of them, the note of the values the reader used; the plain index says nothing.
#[test]
fn the_centroid_index_keeps_the_note_of_its_centroids() {
    use crate::idxread::Index;
    use std::io::Cursor;
    let mut l = Centroidato::nuovo(Box::new(alternato(301)));
    let (mut plain, mut cen) = (Cursor::new(Vec::new()), Cursor::new(Vec::new()));
    crate::upload::index_reader_twice(
        &mut l,
        0,
        &mut || Ok(vec![]),
        "a.raw",
        &mut plain,
        &mut cen,
        1 << 30,
        None,
        &mut |_| {},
    )
    .unwrap();
    let source = |b: Vec<u8>| {
        let n = b.len() as u64;
        Index::open(b, n).unwrap().source
    };
    let note = l.centroids_note(0).expect("profile scans were reduced");
    assert!(note.contains("\"via\":\"centroided\""), "{note}");
    let note = crate::json::parse(note.as_bytes()).unwrap();
    assert_eq!(source(cen.into_inner()).get("centroids"), Some(&note));
    assert!(source(plain.into_inner()).get("centroids").is_none());
}

/// An index straight from a reader is refused in order before a scan is decoded when it does not fit (a small fake budget), and fits a large one;
/// the double build (profile and centroids) counts twice the per-scan part.
#[test]
fn reader_index_refused_in_order_with_a_tiny_budget() {
    use crate::budget::MemBudget;
    use crate::estimate::{check_reader, reader_index_bytes};
    let mut l = alternato(301);
    let e = check_reader(&MemBudget::mb(8.0), &mut l, 0, 1 << 20, 1).unwrap_err();
    assert_eq!(e.key, "error.memoryBudget");
    assert!(e.params.iter().any(|(k, v)| *k == "fase" && v == "index"));
    assert!(check_reader(&MemBudget::mb(64.0), &mut l, 0, 1 << 20, 2).is_ok());
    assert!(reader_index_bytes(1000, 0, 2) > reader_index_bytes(1000, 0, 1));
    // 300 000 scans with 48 MB for the peaks: over the 192 MB of a phone or an iPad
    assert!(reader_index_bytes(300_000, 48 << 20, 1) > 192 << 20);
    assert!(reader_index_bytes(100_000, 48 << 20, 1) < 192 << 20);
}

/// The rows of an index written straight to it, each freed as it goes (`write_rows`), are the text of the rows kept whole, at its place.
#[test]
fn the_rows_written_while_freed_are_the_same() {
    use crate::mzidx_reader::{righe, rows_json, write_rows};
    let mut l = alternato(9_000);
    for (k, e) in l.indice.iter_mut().enumerate().skip(1) {
        e.position = Some(crate::readers::Position {
            membro: 0,
            offset: 100 * k as u64,
            length: 90,
        });
    }
    let mut whole = righe(&mut l, 0).unwrap();
    let mut freed = righe(&mut l, 0).unwrap();
    let mut out = std::io::Cursor::new(Vec::new());
    let n = write_rows(&mut freed, &l.indice, &mut out, 8).unwrap();
    let json = rows_json(&mut whole, &l.indice);
    assert!(json.contains("[0,100,90]"), "{}", &json[..200]);
    assert_eq!(n as usize, json.len());
    assert_eq!(&out.get_ref()[8..], json.as_bytes());
    assert!(freed.rows.is_empty());
}

/// Every `Reader` method is forwarded by the wrapper except `scan_data`, whose default calls the wrapper's own `scan` (so it centroids).
#[test]
fn the_wrapper_forwards_every_reader_method() {
    let tr = include_str!("../readers.rs");
    let imp = include_str!("../readers_centroids.rs");
    let start = tr.find("pub trait Reader").expect("trait");
    let body = &tr[start..tr[start..].find("\n}\n").unwrap() + start];
    let mut miss = Vec::new();
    for w in body.split("fn ").skip(1) {
        let name: String = w
            .chars()
            .take_while(|c| c.is_alphanumeric() || *c == '_')
            .collect();
        if name != "scan_data" && !imp.contains(&format!("fn {name}(")) {
            miss.push(name);
        }
    }
    assert!(miss.is_empty(), "Centroidato does not forward: {miss:?}");
}

/// What the step `spectra.centroid` asks of the reader: does the sample hold profile scans, the values given in place of the estimate, and the flagged
/// centroids counted once however often a scan is read.
#[test]
fn the_values_given_replace_the_estimate_and_a_scan_read_twice_counts_once() {
    let over = Over {
        fwhm: Some(0.04),
        ..Over::default()
    };
    let mut c = Centroidato::with(Box::new(alternato(6)), over);
    assert!(c.has_profile(0).unwrap());
    assert!(c.used(0).is_none(), "nothing is read yet");
    for k in 0..6 {
        c.scan(0, k).unwrap();
    }
    let once = c.used(0).unwrap().clone();
    assert_eq!(once.params.w, 0.04);
    assert!(
        once.merged > 0,
        "every peak is twice as wide as the width given"
    );
    for k in 0..6 {
        c.scan(0, k).unwrap();
    }
    assert_eq!(c.used(0).unwrap().merged, once.merged);
    // only the first scan, a centroid list
    assert!(!Centroidato::nuovo(Box::new(alternato(1)))
        .has_profile(0)
        .unwrap());
}
