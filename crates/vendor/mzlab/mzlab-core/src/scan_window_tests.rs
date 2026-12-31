//! A short window read from its scans gives the bytes of the walk over the whole table. Invented numbers.
#![allow(clippy::unwrap_used)]

use crate::idxread::Index;
use crate::mzml::Spectrum;
use crate::mzmlwrite::{Header, MzmlWriter};
use crate::routes::{Query, Routes};

#[derive(Clone, Copy, PartialEq)]
enum Kind {
    /// Orbitrap profile scans: single precision, every scan on the same grid (many equal m/z).
    Profile,
    /// Orbitrap centroids, with m/z that repeat across the scans and inside a scan.
    Centroid,
    /// Unit resolution centroids, MS1 and MS2 of two precursors.
    Unit,
    /// Unit resolution profile scans: double precision, the spacing of the points comes from the scans too.
    UnitProfile,
    /// Survey scans in profile and in centroids by turns.
    Mixed,
}

fn file(kind: Kind) -> Vec<u8> {
    let mut h = Header::default();
    if kind == Kind::UnitProfile {
        // the analyzer is named: the invented points are as close as those of a sharp peak, and a file that names none is judged by them
        let q = || ("analyzer".into(), "MS:1000081".into(), "quadrupole".into());
        h.components = vec![q(), q(), q()];
    }
    let mut w = MzmlWriter::new(Vec::new(), &h).unwrap();
    w.open_spectra(400).unwrap();
    for k in 0..400usize {
        let level = if kind == Kind::Unit {
            1 + (k % 4 != 0) as u8
        } else {
            1
        };
        let profile = matches!(kind, Kind::Profile | Kind::UnitProfile)
            || (kind == Kind::Mixed && k % 2 == 0);
        let mut mz: Vec<f64> = if profile {
            (0..200).map(|i| 250.0 + f64::from(i) * 0.004).collect()
        } else {
            (0..150usize)
                .map(|i| 100.0 + i as f64 * 3.017 + ((k * 7 + i * 13) % 5) as f64 * 1e-4)
                .collect()
        };
        if !profile {
            mz[60] = mz[61];
        }
        let intensity = (0..mz.len())
            .map(|i| ((k * 31 + i * 17) % 97) as f32 * 11.37)
            .collect();
        let hr = !matches!(kind, Kind::Unit | Kind::UnitProfile);
        w.spectrum(&Spectrum {
            index: k,
            id: format!("controllerType=0 controllerNumber=1 scan={}", k + 1),
            level,
            rt: 0.01 * k as f64,
            polarity: 1,
            profile,
            precursor: (level > 1).then_some(if k % 4 == 1 { 311.2 } else { 422.7 }),
            filter: if hr {
                "FTMS + p ESI Full ms [100.0000-1000.0000]".into()
            } else {
                String::new()
            },
            mz,
            intensity,
            ..Default::default()
        })
        .unwrap();
    }
    w.close_spectra().unwrap();
    w.finish().unwrap()
}

fn opened(b: &[u8]) -> Routes<Vec<u8>> {
    let mut src = b.to_vec();
    let p = crate::upload::prepare(&mut src, b.len() as u64, "p.mzML").unwrap();
    let idx = crate::mzidx::build_mzml_to_vec(&p.table, b, 64 << 20)
        .unwrap()
        .0;
    let n = idx.len() as u64;
    let mut r = Routes::new(Index::open(idx, n).unwrap());
    r.direct.long = Some(1);
    r
}

#[test]
fn a_short_window_from_its_scans_is_the_window_of_the_table() {
    let windows = [
        "rt0=2&rt1=2",
        "rt0=2&rt1=2.03",
        "rt0=1.995&rt1=2.055",
        "rt0=0&rt1=0.02",
        "rt0=3.97&rt1=9",
        "rt0=7&rt1=8",
    ];
    let options = [
        "level=1",
        "level=1&mode=sum",
        "level=1&hr=0",
        "level=1&merge=0&bin=0.02",
        "level=2&precursor=311.2",
        "level=2&rebin=nominal",
        "level=1&sid=200",
        "level=1&rebin=nominal",
    ];
    for kind in [
        Kind::Profile,
        Kind::Centroid,
        Kind::Unit,
        Kind::UnitProfile,
        Kind::Mixed,
    ] {
        let b = file(kind);
        let (mut table, mut scans) = (opened(&b), opened(&b));
        table.direct.long = Some(u64::MAX);
        for q in windows
            .iter()
            .flat_map(|w| options.iter().map(move |o| format!("{w}&{o}")))
        {
            let ask = |r: &mut Routes<Vec<u8>>| {
                r.mzml_route("/api/spectrum", &Query::parse(&q), &mut b.clone())
                    .map_err(|e| e.key)
            };
            let (want, got) = (ask(&mut table), ask(&mut scans));
            assert_eq!(want, got, "{q}");
        }
        assert_eq!(table.direct.read, 0);
        assert!(
            scans.direct.read > 10,
            "the scans were read {} times",
            scans.direct.read
        );
    }
}

#[test]
fn single_scans_and_the_spacing_of_a_long_profile_level_come_from_the_file() {
    let b = file(Kind::UnitProfile);
    for q in [
        "level=1&i0=100&i1=100",
        "level=1&i0=397&i1=399&hr=0",
        "level=1&i0=0&i1=5&merge=0",
    ] {
        let (mut table, mut scans) = (opened(&b), opened(&b));
        assert!(!scans.idx.sections[0].f4, "the level is double precision");
        let want = table.handle("/api/spectra", &Query::parse(q)).unwrap();
        assert!(want.is_some());
        assert_eq!(
            scans
                .mzml_route("/api/spectra", &Query::parse(q), &mut b.clone())
                .unwrap(),
            want,
            "{q}"
        );
        assert!(scans.direct.read > 0);
        scans.steps.clear();
        scans
            .mzml_route(
                "/api/spectrum",
                &Query::parse("rt0=9&rt1=9"),
                &mut b.clone(),
            )
            .unwrap();
        assert_eq!(scans.steps, table.steps);
        scans.direct.long = Some(u64::MAX);
        let read = scans.direct.read;
        assert_eq!(
            scans
                .mzml_route("/api/spectra", &Query::parse(q), &mut b.clone())
                .unwrap(),
            None,
            "a short table: the index answers"
        );
        assert_eq!(scans.direct.read, read);
    }
}

#[test]
fn a_wide_window_and_another_file_use_the_table() {
    let b = file(Kind::Profile);
    let mut r = opened(&b);
    let ask = |r: &mut Routes<Vec<u8>>, q: &str, src: &[u8]| {
        r.mzml_route("/api/spectrum", &Query::parse(q), &mut src.to_vec())
            .unwrap()
    };
    let want = ask(&mut r, "rt0=2&rt1=2&level=1", &b);
    assert_eq!(r.direct.read, 1);
    // half of the run: the table costs less than so many scans
    ask(&mut r, "rt0=0&rt1=2&level=1", &b);
    assert_eq!(r.direct.read, 1);
    // the file changed after the index was built: the sums differ, or nothing can be read
    let other = file(Kind::Centroid);
    for src in [&other[..], &b[..100]] {
        assert_eq!(ask(&mut r, "rt0=2&rt1=2&level=1", src), want);
        assert_eq!(r.direct.read, 1);
    }
    // the index alone answers as before
    assert_eq!(
        r.handle("/api/spectrum", &Query::parse("rt0=2&rt1=2&level=1"))
            .unwrap(),
        want
    );
}
