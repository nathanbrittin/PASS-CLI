//! The parts of the labelled amounts, each on invented numbers: the names of the labels, the lot certificate, the design, the unmixing, the forms.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use super::design::{Design, Role};
use super::label::{Kind, Label};
use super::mixture::{envelope, Shares};
use super::silac::{Family, REACH};
use crate::idxread::Index;
use crate::mzml::Spectrum;
use crate::mzmlwrite::{Header, MzmlWriter};
use crate::pepsearch::Tolerance;
use crate::peptide::Atoms;
use crate::routes::Routes;

fn atoms(all: &[(&str, i64)]) -> Atoms {
    let mut out = Atoms::default();
    for (el, n) in all {
        out.counts.insert((*el).into(), *n);
    }
    out
}

#[test]
fn a_label_has_its_channels_and_its_rules() {
    for (name, n) in [
        ("tmt6", 6),
        ("tmt10", 10),
        ("TMT11", 11),
        ("tmtpro16", 16),
        ("tmtpro18", 18),
        ("itraq4", 4),
        ("itraq8", 8),
        ("silac:K8+R10", 2),
        ("silac:k4+r6,k8+r10", 3),
    ] {
        assert_eq!(Label::of(name).unwrap().channels().len(), n, "{name}");
    }
    for odd in [
        "",
        "tmt7",
        "silac:",
        "silac:K9",
        "silac:K4+K8",
        "silac:K8,K8",
    ] {
        assert!(Label::of(odd).is_err(), "{odd}");
    }
    assert!(Label::of("tmt10").unwrap().close());
    assert!(!Label::of("tmt6").unwrap().close());
}

#[test]
fn the_reporters_of_tmt_are_where_their_isotopes_put_them() {
    let Kind::Reporter(all) = Label::of("tmtpro18").unwrap().kind else {
        panic!("reporters");
    };
    let mz = |name: &str| all.iter().find(|r| r.name == name).unwrap().mz;
    assert!((mz("127C") - mz("127N") - 0.006_32).abs() < 1e-5);
    assert!((mz("134N") - 134.148_245).abs() < 1e-4, "{}", mz("134N"));
    assert!((mz("131C") - 131.144_5).abs() < 1e-4, "{}", mz("131C"));
}

#[test]
fn a_certificate_says_where_each_reagent_is_measured() {
    let l = Label::of("tmt6").unwrap();
    let table = "channel,-1,+1\n126,0,5\n127,1,4\n128,1,4\n129,2,3\n130,2,3\n131,3,0\n";
    let s = l.shares(Some(table)).unwrap().unwrap();
    // 10 of 127 and nothing else: 0.1 is seen in 126, 0.4 in 128
    let seen = s.give(&[0.0, 10.0, 0.0, 0.0, 0.0, 0.0]);
    let want = [0.1, 9.5, 0.4, 0.0, 0.0, 0.0];
    assert!(seen.iter().zip(want).all(|(a, b)| (a - b).abs() < 1e-12));
    let back = s.unmix(&seen).unwrap();
    assert!((back[1] - 10.0).abs() < 1e-9 && back[0] < 1e-9 && back[2] < 1e-9);

    // by isotopes, the last reagent leaves the set and the first reaches the C channel, not the N one
    let l = Label::of("tmt10").unwrap();
    let names = l.channels().join(",0\n");
    let table = format!("channel,+13C\n{names},0\n").replace("126,0", "126,6 % (127C)");
    let s = l.shares(Some(&table)).unwrap().unwrap();
    let seen = s.give(&[100.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]);
    assert_eq!((seen[0], seen[1], seen[2]), (94.0, 0.0, 6.0));

    for (odd, row) in [
        ("channel,+1\n126,1\n", 1),
        ("channel,+1\n126,many\n", 2),
        ("channel,+1\n126,60\n", 2),
        ("channel,what\n126,1\n", 1),
        ("channel,+1\n126,1\n126,1\n", 3),
    ] {
        let e = Label::of("tmt6").unwrap().shares(Some(odd)).unwrap_err();
        assert_eq!(e.key, "err.proteins.impurities", "{odd}");
        assert_eq!(e.params[0].1, row.to_string(), "{odd}");
    }
    // the maker of iTRAQ gives one table for every lot; for TMT nothing is assumed
    assert!(Label::of("itraq8").unwrap().shares(None).unwrap().is_some());
    assert!(Label::of("tmt6").unwrap().shares(None).unwrap().is_none());
}

#[test]
fn amounts_below_zero_are_not_an_answer() {
    let s = Shares {
        n: 2,
        shares: vec![0.9, 0.1, 0.1, 0.9],
    };
    // less in the second row than the first alone puts there
    let x = s.unmix(&[90.0, 5.0]).unwrap();
    assert_eq!(x[1], 0.0);
    assert!(
        (x[0] - (0.9 * 90.0 + 0.1 * 5.0) / 0.82).abs() < 1e-9,
        "{x:?}"
    );
    assert_eq!(s.unmix(&[0.0, 0.0]).unwrap(), [0.0, 0.0]);
}

#[test]
fn a_design_joins_fractions_and_keeps_mixtures_apart() {
    let channels = ["126", "127", "128"];
    let table = "Channel,Sample,File,Plex,Role\n\
                 126,pool,a1.raw,A,bridge\n127,one,a1.raw,A,\n\
                 126,pool,a2.raw,A,bridge\n127,one,a2.raw,A,\n\
                 126,pool,b.raw,B,bridge\n128,,b.raw,B,blank\n";
    let runs = ["a1.mzML", "a2.mzML", "b.mzML"];
    let d = Design::new(Some(table), &channels, &runs).unwrap();
    assert_eq!(d.plexes, ["A", "B"]);
    assert_eq!(d.of, [0, 0, 1]);
    assert_eq!(d.samples.len(), 4);
    assert_eq!(d.samples[3].role, Role::Blank);
    assert_eq!(d.samples[3].channel, 2);

    // no table: each run is a mixture, each channel a sample
    let d = Design::new(None, &channels, &runs[..2]).unwrap();
    assert_eq!((d.plexes.len(), d.samples.len()), (2, 6));
    assert_eq!(d.samples[4].name, "a2 127");

    let key = |t: &str| Design::new(Some(t), &channels, &runs[..1]).unwrap_err();
    for (odd, name) in [
        ("sample\none\n", "err.proteins.design"),
        ("channel,sample\n129,one\n", "err.proteins.design"),
        ("channel,sample\n126,\n", "err.proteins.design"),
        ("channel,sample\n126,a\n126,b\n", "err.proteins.design"),
        ("channel,sample,role\n126,a,odd\n", "err.proteins.design"),
        (
            "channel,sample,file\n126,a,z.raw\n",
            "err.proteins.designFile",
        ),
    ] {
        assert_eq!(key(odd).key, name, "{odd}");
    }
    let one = "channel,sample,file\n126,a,a1.raw\n";
    let e = Design::new(Some(one), &channels, &runs).unwrap_err();
    assert_eq!(e.key, "err.proteins.designRun");
}

#[test]
fn an_envelope_counts_only_the_natural_atoms() {
    let plain = atoms(&[("C", 50), ("H", 80), ("N", 12), ("O", 15)]);
    let light = envelope(&plain, None, 8);
    assert!((light.iter().sum::<f64>() - 1.0).abs() < 1e-4);
    let heavy = envelope(&plain, Some(&atoms(&[("C", -6), ("N", -2)])), 8);
    let ratio = |v: &[f64]| v[1] / v[0];
    let less = 6.0 * 0.0107 / 0.9893 + 2.0 * 0.003_64 / 0.996_36;
    assert!((ratio(&light) - ratio(&heavy) - less).abs() < 2e-4);
}

/// Survey scans with a peak of a light and of a heavy form 4 Da apart, whose isotopes lie on each other, and with a neighbour on one of them.
fn survey(light: f64, heavy: f64, neighbour: f64, iso: &[f64]) -> Routes<Vec<u8>> {
    let mut w = MzmlWriter::new(Vec::new(), &Header::default()).unwrap();
    w.open_spectra(200).unwrap();
    let step = crate::elements::C13_STEP;
    for k in 0..200u32 {
        let rt = f64::from(k) * 0.01;
        let top = |at: f64| libm::exp(-((rt - at) / 0.05) * ((rt - at) / 0.05) / 2.0);
        let mut lines = vec![0.0; REACH + 4];
        for (j, s) in iso.iter().enumerate() {
            lines[j] += light * s * top(1.0);
            lines[j + 4] += heavy * s * top(1.0);
        }
        lines[5] += neighbour * top(1.1);
        let mz = (0..lines.len()).map(|j| 500.0 + j as f64 * step / 2.0);
        let kept: Vec<(f64, f64)> = mz.zip(lines).filter(|(_, y)| *y > 1.0).collect();
        w.spectrum(&Spectrum {
            id: format!("scan={}", k + 1),
            level: 1,
            polarity: 1,
            rt,
            filter: "FTMS + p NSI Full ms [300.00-1500.00]".into(),
            mz: kept.iter().map(|p| p.0).collect(),
            intensity: kept.iter().map(|p| p.1 as f32).collect(),
            ..Default::default()
        })
        .unwrap();
    }
    w.close_spectra().unwrap();
    let mzml = w.finish().unwrap();
    let p = crate::upload::prepare(&mut mzml.clone(), mzml.len() as u64, "a.mzML").unwrap();
    let idx = crate::mzidx::build_mzml_to_vec(&p.table, &mzml, 64 << 20);
    let idx = idx.unwrap().0;
    let n = idx.len() as u64;
    Routes::new(Index::open(idx, n).unwrap())
}

#[test]
fn forms_that_lie_on_each_other_are_told_apart() {
    let iso = envelope(
        &atoms(&[("C", 90), ("H", 140), ("N", 24), ("O", 28)]),
        None,
        REACH,
    );
    let family = Family {
        mz: 500.0,
        charge: 2,
        // a form moves by whole 13C here, so its isotopes fall exactly on those of the light one
        forms: vec![
            (0.0, iso.clone()),
            (4.0 * crate::elements::C13_STEP, iso.clone()),
        ],
        rt: vec![1.0],
    };
    let read = |light: f64, heavy: f64, neighbour: f64| {
        let mut r = survey(light, heavy, neighbour, &iso);
        let mut all = r
            .silac_areas(std::slice::from_ref(&family), Tolerance::Ppm(5.0))
            .unwrap();
        all.remove(0).unwrap()
    };
    let same = read(1e7, 1e7, 0.0);
    let (a, b) = (same.areas[0].unwrap(), same.areas[1].unwrap());
    assert!((b / a - 1.0).abs() < 0.01, "{same:?}");
    assert!(same.fit > 0.99);
    let little = read(1e7, 5e5, 0.0);
    let ratio = little.areas[1].unwrap() / little.areas[0].unwrap();
    assert!((ratio - 0.05).abs() < 0.005, "{ratio}");
    // the fifth isotope of the light one is not a heavy peptide
    let none = read(1e7, 0.0, 0.0);
    assert_eq!(none.areas[1], None, "{none:?}");
    assert!(none.areas[0].is_some());
    // another peptide on the second isotope of the heavy form is seen in the fit
    let odd = read(1e7, 1e7, 1e7);
    assert!(odd.fit < 0.9, "{odd:?}");
}
