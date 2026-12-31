#![allow(clippy::unwrap_used, clippy::cast_possible_truncation)]
use super::*;
use crate::mzidx;
use crate::mzml::{self, Item, Spectrum};
use crate::mzmlwrite::{Header, MzmlWriter, Options};
use std::collections::HashMap;
use std::io::Cursor;

/// A courier that decodes in this process: `refuse` every n-th send, `lose` every n-th answer (0 = never).
struct Local {
    window: usize,
    dec: Decodificatore,
    answers: HashMap<u64, Option<Vec<u8>>>,
    sent: u64,
    refuse: u64,
    lose: u64,
}

impl Local {
    fn new(window: usize, refuse: u64, lose: u64) -> Self {
        Local {
            window,
            dec: Decodificatore::default(),
            answers: HashMap::new(),
            sent: 0,
            refuse,
            lose,
        }
    }
}

impl Corriere for Local {
    fn window(&self) -> usize {
        self.window
    }
    fn send(&mut self, seq: u64, job: &[u8], bound: usize) -> bool {
        self.sent += 1;
        if self.refuse > 0 && self.sent.is_multiple_of(self.refuse) {
            return false;
        }
        // the numbers of the jobs out are consecutive, and never more than the window are out
        assert_eq!(seq, self.answers.keys().max().map_or(seq, |m| m + 1));
        assert!(self.answers.len() < self.window);
        let a = self.dec.decode(job);
        assert!(
            a.as_ref().is_none_or(|a| a.len() <= bound),
            "answer over its bound"
        );
        let a = if self.lose > 0 && seq % self.lose == 1 {
            None
        } else {
            a
        };
        self.answers.insert(seq, a);
        true
    }
    fn take(&mut self, seq: u64) -> Option<Vec<u8>> {
        self.answers
            .remove(&seq)
            .expect("taken twice or never sent")
    }
}

/// A small profile mzML like the one of the wasm bench: MS1 profile scans, three MS2 after every fourth.
fn file(f64_intensity: bool) -> Vec<u8> {
    let mut seed = 11u64;
    let mut rnd = move || {
        seed = seed
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (seed >> 11) as f64 / (1u64 << 53) as f64
    };
    let feats: Vec<(f64, f64)> = (0..40)
        .map(|_| (100.0 + 900.0 * rnd(), 1e4 + 1e6 * rnd()))
        .collect();
    let mut sp = Vec::new();
    for i in 0..60usize {
        let mut mz = Vec::new();
        let mut it = Vec::new();
        for &(m, h) in &feats {
            for k in -3i32..=3 {
                mz.push(m + f64::from(k) * 0.001);
                it.push((h * rnd()) as f32);
            }
        }
        let idx = sp.len();
        let wide = f64_intensity.then(|| it.iter().map(|&x| f64::from(x) + 0.25).collect());
        sp.push(Spectrum {
            index: idx,
            id: format!("scan={}", idx + 1),
            level: 1,
            rt: i as f64 * 0.1,
            polarity: 1,
            profile: true,
            mz,
            intensity: it,
            wide,
            ..Default::default()
        });
        if i % 4 == 0 {
            for _ in 0..3 {
                let prec = 150.0 + 700.0 * rnd();
                let mz: Vec<f64> = (0..20).map(|j| 50.0 + f64::from(j) * 7.0 + rnd()).collect();
                let it = mz.iter().map(|_| (1e5 * rnd()) as f32).collect();
                let idx = sp.len();
                sp.push(Spectrum {
                    index: idx,
                    id: format!("scan={}", idx + 1),
                    level: 2,
                    rt: i as f64 * 0.1,
                    polarity: 1,
                    precursor: Some(prec),
                    mz,
                    intensity: it,
                    ..Default::default()
                });
            }
        }
    }
    let mut w = MzmlWriter::with_options(
        Vec::new(),
        &Header {
            run: "x".into(),
            ..Default::default()
        },
        Options {
            livello: 1,
            ..Options::default()
        },
    )
    .unwrap();
    w.open_spectra(sp.len()).unwrap();
    for s in &sp {
        w.spectrum(s).unwrap();
    }
    w.close_spectra().unwrap();
    w.finish().unwrap()
}

fn spectra(b: &[u8], c: Option<&mut dyn Corriere>) -> Vec<Spectrum> {
    let mut out = Vec::new();
    let f = |it| {
        if let Item::Spectrum(s) = it {
            out.push(s);
        }
    };
    match c {
        Some(c) => mzml::parse_corriere(Cursor::new(b), f, c).unwrap(),
        None => mzml::parse(Cursor::new(b), f).unwrap(),
    }
    out
}

/// Through a courier (any window, refused jobs, lost answers) the spectra are those of `parse`.
#[test]
fn courier_gives_the_spectra_of_parse() {
    for wide in [false, true] {
        let b = file(wide);
        let want = spectra(&b, None);
        assert!(want.len() > 100 && want.iter().any(|s| s.wide.is_some()) == wide);
        for (window, refuse, lose) in [(0, 0, 0), (1, 0, 0), (3, 0, 0), (12, 5, 3), (2, 2, 2)] {
            let mut c = Local::new(window, refuse, lose);
            assert_eq!(
                spectra(&b, Some(&mut c)),
                want,
                "window {window} refuse {refuse} lose {lose}"
            );
            assert!(c.answers.is_empty());
        }
    }
}

/// The `.mzidx` built through a courier is the same, byte for byte, in memory, with a scratch file and in rounds that decode again.
#[test]
fn courier_gives_the_same_index() {
    let b = file(false);
    let mut v = b.clone();
    let p = crate::upload::prepare(&mut v, b.len() as u64, "x.mzML").unwrap();
    for budget in [64 << 20, 1 << 19] {
        let (want, st) = mzidx::build_mzml_to_vec(&p.table, &b, budget).unwrap();
        for spill in [false, true] {
            for window in [1, 4] {
                let mut c = Local::new(window, 7, 5);
                let mut out = Cursor::new(Vec::new());
                let mut sp = Cursor::new(Vec::new());
                let got = mzidx::build_mzml_corriere(
                    &p.table,
                    Cursor::new(&b),
                    &mut out,
                    budget,
                    spill.then_some(&mut sp as &mut dyn crate::mzidx_spill::Spill),
                    &mut c,
                )
                .unwrap();
                assert!(
                    out.into_inner() == want,
                    "budget {budget} spill {spill} window {window}"
                );
                if !spill {
                    assert_eq!(got.passes, st.passes);
                }
            }
        }
        if budget == 1 << 19 {
            assert!(st.passes > 1, "the small budget must decode again");
        }
    }
}

/// What is not a job is refused, not decoded into something else.
#[test]
fn bad_jobs_are_refused() {
    let mut d = Decodificatore::default();
    for job in [
        &b""[..],
        &[1, 2, 3],
        &[0, 0, 0, 0, 0, 0, 0, 0, 9, 0, 0, 0, 0, 0, 0],
    ] {
        assert!(d.decode(job).is_none());
    }
    assert!(read_peaks(&[0; 15]).is_none() && read_peaks(&[0; 17]).is_none());
}

/// A file with damaged spectra: through a courier the items, the losses, the index and its count of damaged spectra are those of the plain parse.
#[test]
fn courier_gives_the_same_damage() {
    use crate::mzml::tests_damaged::{file, Bad};
    // a tag that breaks into another one
    let whole = String::from_utf8(file(Bad::Whole, false)).unwrap();
    let (before, spectrum) = whole.split_once("<spectrum ").unwrap();
    let spectrum = spectrum.replacen("<cvParam ", "<cvP<ram ", 1);
    let torn = format!("{before}<spectrum {spectrum}").into_bytes();
    let bodies = [Bad::NanMz, Bad::Lengths, Bad::Base64, Bad::Zlib, Bad::NanRt]
        .map(|bad| (format!("{bad:?}"), file(bad, false)));
    for (bad, b) in bodies.into_iter().chain([("torn".to_string(), torn)]) {
        let mut want = Vec::new();
        let l = mzml::parse_counted(Cursor::new(&b), |it| want.push(it)).unwrap();
        assert_eq!(l.damaged(), 1, "{bad:?}");
        for (window, refuse, lose) in [(1, 0, 0), (4, 2, 0), (3, 0, 2)] {
            let mut got = Vec::new();
            let mut c = Local::new(window, refuse, lose);
            let gl =
                mzml::parse_corriere_counted(Cursor::new(&b), |it| got.push(it), &mut c).unwrap();
            assert_eq!((got, gl), (want.clone(), l), "{bad:?} window {window}");
        }
        let mut v = b.clone();
        let p = crate::upload::prepare(&mut v, b.len() as u64, "x.mzML").unwrap();
        let (bytes, st) = mzidx::build_mzml_to_vec(&p.table, &b, 64 << 20).unwrap();
        // the table and the parse see the same one damaged spectrum: it is counted once
        assert_eq!(st.damaged, 1, "{bad:?}");
        let mut c = Local::new(3, 0, 0);
        let mut out = Cursor::new(Vec::new());
        let got =
            mzidx::build_mzml_corriere(&p.table, Cursor::new(&b), &mut out, 64 << 20, None, &mut c)
                .unwrap();
        assert!(out.into_inner() == bytes, "{bad:?}: same index bytes");
        assert_eq!(got.damaged, 1, "{bad:?}");
    }
}
