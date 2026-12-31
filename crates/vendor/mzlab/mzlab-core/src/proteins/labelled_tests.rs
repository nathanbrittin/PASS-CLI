//! Invented labelled runs with known amounts, from the mzML to the numbers and to the exports: reporters in MS2, two mixtures with a bridge, SILAC.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use super::study_tests::{at, fasta, named, numbers, peptides, routes, One, PROTEINS};
use super::{Results, Study};
use crate::json::{parse, Value};
use crate::mzml::Spectrum;
use crate::mzmlwrite::{Header, MzmlWriter, SpectrumExtra};
use crate::pepsearch::route::Proteins;
use crate::peptide::Peptide;
use crate::routes::Query;

const TMT: [f64; 6] = [
    126.127_726,
    127.124_761,
    128.134_436,
    129.131_471,
    130.141_145,
    131.138_180,
];

/// What is in the channels of a mixture: the first protein changes, the last channel is empty.
fn channel(protein: usize, k: usize) -> f64 {
    match (protein, k) {
        (_, 5) => 0.0,
        (0, k) => [1.0, 2.0, 4.0, 1.0, 0.5][k],
        _ => 1.0,
    }
}

/// How a peptide is written in the run, the mass its spectrum was taken at and the lines beside its fragments.
struct Shown {
    text: String,
    more: Vec<(f64, f64)>,
}

/// The doubly charged m/z of a peptide and its fragments, all of one height.
fn ion(text: &str) -> (f64, Vec<(f64, f64)>) {
    let p = Peptide::parse(text).unwrap();
    let of = p.forms().unwrap();
    let lines = p.fragments(&of, &Default::default()).unwrap();
    let lines = lines.iter().map(|f| (f.mz, 1e5));
    (
        p.atoms(&of[0]).unwrap().mz(2),
        lines.filter(|l| l.0 > 150.0).collect(),
    )
}

/// Survey scans with the forms of each peptide (how it is written, how much of it), and one product-ion scan of each.
fn run(
    all: &[One],
    forms: &dyn Fn(&One) -> Vec<(String, f64)>,
    ms2: &dyn Fn(usize, &One) -> Shown,
) -> Vec<u8> {
    let mut survey = vec![];
    let mut picked = vec![];
    for (k, o) in all.iter().enumerate() {
        survey.extend(
            forms(o)
                .into_iter()
                .map(|(text, much)| (ion(&text).0, much * o.response, o.rt)),
        );
        let shown = ms2(k, o);
        let (mz, mut lines) = ion(&shown.text);
        lines.extend(shown.more);
        crate::sortc::slice_by(&mut lines, |a, b| a.0.total_cmp(&b.0));
        picked.push((mz, lines, o.rt));
    }
    let mut w = MzmlWriter::new(Vec::new(), &Header::default()).unwrap();
    let scans = 1150;
    w.open_spectra(scans + picked.len()).unwrap();
    let mut number = 0;
    let mut write = |s: Spectrum, peaks: &[(f64, f64)], extra: SpectrumExtra| {
        number += 1;
        let s = Spectrum {
            id: format!("controllerType=0 controllerNumber=1 scan={number}"),
            polarity: 1,
            mz: peaks.iter().map(|p| p.0).collect(),
            intensity: peaks.iter().map(|p| p.1 as f32).collect(),
            ..s
        };
        w.spectrum_with(&s, &extra).unwrap();
    };
    for k in 0..scans {
        let rt = k as f64 * 0.01;
        let mut peaks: Vec<(f64, f64)> = vec![(300.0, 1e3)];
        for (mz, much, top) in &survey {
            let x = (rt - top) / 0.03;
            let y = much * libm::exp(-x * x / 2.0);
            for (i, part) in [1.0, 0.6, 0.2]
                .into_iter()
                .enumerate()
                .filter(|_| y > 100.0)
            {
                peaks.push((mz + i as f64 * crate::elements::C13_STEP / 2.0, y * part));
            }
        }
        crate::sortc::slice_by(&mut peaks, |a, b| a.0.total_cmp(&b.0));
        let one = Spectrum {
            level: 1,
            rt,
            filter: "FTMS + p NSI Full ms [300.00-1500.00]".into(),
            ..Default::default()
        };
        write(one, &peaks, SpectrumExtra::default());
        for (mz, lines, _) in picked.iter().filter(|p| (p.2 - rt).abs() < 0.004) {
            let one = Spectrum {
                level: 2,
                rt: rt + 0.002,
                filter: "FTMS + c NSI d Full ms2 500.0000@hcd28.00 [100.00-1500.00]".into(),
                precursor: Some(*mz),
                ..Default::default()
            };
            let extra = SpectrumExtra {
                charge: Some(2),
                iso_half: Some(0.4),
                ..Default::default()
            };
            write(one, lines, extra);
        }
    }
    w.close_spectra().unwrap();
    w.finish().unwrap()
}

fn tagged(o: &One) -> String {
    format!("[TMT6plex]-{}[TMT6plex]", o.text)
}

/// A run of a TMT mixture, `level` times as strong; every tenth peptide was isolated with twice as much of another one.
fn mixture(all: &[One], level: f64) -> Vec<u8> {
    let reporters = |k: usize, o: &One| {
        let one = |(c, mz): (usize, &f64)| {
            let mut y = channel(o.protein, c) * o.response * level;
            // what the reagent of the next channel has of this mass
            y = y * if c == 0 { 1.0 } else { 0.97 }
                + 0.03 * channel(o.protein, (c + 1).min(5)) * o.response * level;
            if k % 10 == 9 {
                y += 2.0 * o.response;
            }
            (mz + 0.001, y)
        };
        Shown {
            text: tagged(o),
            more: TMT
                .iter()
                .enumerate()
                .map(one)
                .filter(|l| l.1 > 0.0)
                .collect(),
        }
    };
    run(all, &|o| vec![(tagged(o), 1.0)], &reporters)
}

fn study(q: &[(&str, &str)], runs: &[Vec<u8>]) -> crate::error::Result<Results> {
    let text = fasta(&peptides());
    let proteins = Proteins {
        name: "invented proteins.fasta",
        bytes: text.as_bytes(),
    };
    let q = Query(q.iter().map(|(k, v)| ((*k).into(), (*v).into())).collect());
    let mut s = Study::new(&q, &proteins)?;
    for (k, r) in runs.iter().enumerate() {
        s.add(&format!("run {k}.mzML"), &mut routes(r), 2, &mut |_, _| {
            true
        })?;
    }
    s.finish()
}

fn answer(q: &[(&str, &str)], runs: &[Vec<u8>]) -> Value {
    parse(study(q, runs).unwrap().json().as_bytes()).unwrap()
}

/// The lot of the invented reagents.
const LOT: &str = "channel,-1\n126,0\n127,3\n128,3\n129,3\n130,3\n131,3\n";
const DESIGN: &str =
    "channel,sample,role\n126,ref,bridge\n127,two,\n128,four,\n129,same,\n130,half,\n131,,blank\n";

#[test]
fn reporters_give_the_amounts_of_the_channels_back() {
    let runs = [mixture(&peptides(), 1.0)];
    let base = [
        ("protq", "0.1"),
        ("label", "tmt6"),
        ("design", DESIGN),
        ("normalize", "none"),
    ];
    let d = answer(&[&base[..], &[("impurities", LOT)]].concat(), &runs);
    assert_eq!(at(&d, "accepted.proteins").f64(), Some(PROTEINS as f64));
    assert_eq!(at(&d, "label.name").str(), Some("tmt6"));
    let samples = at(&d, "samples").arr();
    assert_eq!(samples.len(), 6);
    assert_eq!(at(&samples[5], "role").str(), Some("blank"));
    let v = numbers(at(named(&d, "INV0"), "abundance"));
    for (k, want) in [2.0, 4.0, 1.0, 0.5].into_iter().enumerate() {
        let ratio = v[k + 1].unwrap() / v[0].unwrap();
        assert!((ratio / want - 1.0).abs() < 0.03, "{k} {ratio}");
    }
    // nothing was put in the last channel: no amount, never zero
    assert_eq!(v[5], None);
    let shift = at(&at(&d, "runs").arr()[0], "reporters.shift")
        .f64()
        .unwrap();
    assert!((shift - 0.001).abs() < 2e-4, "{shift}");

    // without the certificate the signal of each neighbour stays in the channel
    let d = answer(&base, &runs);
    let v = numbers(at(named(&d, "INV0"), "abundance"));
    let raw = v[1].unwrap() / v[0].unwrap();
    assert!(raw < 1.97, "{raw}");
}

#[test]
fn two_mixtures_meet_at_their_bridge() {
    let all = peptides();
    let runs = [mixture(&all, 1.0), mixture(&all, 7.0)];
    let mut design = String::from("channel,sample,file,role\n");
    for r in 0..2 {
        for (k, c) in ["126", "127", "128", "129", "130"].iter().enumerate() {
            let role = if k == 0 { "bridge" } else { "sample" };
            design += &format!("{c},s{r}{k},run {r}.mzML,{role}\n");
        }
    }
    let base = [("protq", "0.1"), ("label", "tmt6"), ("normalize", "none")];
    let d = answer(&[&base[..], &[("design", &design)]].concat(), &runs);
    assert_eq!(at(&d, "samples").arr().len(), 10);
    for p in 0..PROTEINS {
        let v = numbers(at(named(&d, &format!("INV{p}")), "abundance"));
        for k in 0..5 {
            let ratio = v[k + 5].unwrap() / v[k].unwrap();
            assert!((ratio - 1.0).abs() < 0.03, "{p} {k} {ratio}");
        }
    }
    // the same table without the bridge leaves each mixture at its own level
    let alone = design.replace("bridge", "sample");
    let d = answer(&[&base[..], &[("design", &alone)]].concat(), &runs);
    let v = numbers(at(named(&d, "INV5"), "abundance"));
    assert!(v[6].unwrap() / v[1].unwrap() > 5.0, "{v:?}");
}

/// Light and heavy lysine: the heavy form of protein `p` is `silac(p)` of the light one, and half of the spectra are of the heavy form.
fn silac(protein: usize) -> f64 {
    match protein {
        0 => 4.0,
        1 => 0.0,
        _ => 0.5,
    }
}

fn pairs() -> Vec<u8> {
    let heavy = |o: &One| format!("{}[Label:13C(6)15N(2)]", o.text);
    let forms = |o: &One| vec![(o.text.clone(), 1.0), (heavy(o), silac(o.protein))];
    let ms2 = |k: usize, o: &One| Shown {
        text: match k % 2 == 1 && silac(o.protein) > 0.0 {
            true => heavy(o),
            false => o.text.clone(),
        },
        more: vec![],
    };
    run(&peptides(), &forms, &ms2)
}

#[test]
fn silac_pairs_are_measured_whichever_form_was_identified() {
    let q = [
        ("protq", "0.1"),
        ("label", "silac:K8"),
        ("normalize", "none"),
    ];
    let results = study(&q, &[pairs()]).unwrap();
    let d = parse(results.json().as_bytes()).unwrap();
    assert_eq!(at(&d, "accepted.proteins").f64(), Some(PROTEINS as f64));
    for p in 0..PROTEINS {
        let v = numbers(at(named(&d, &format!("INV{p}")), "abundance"));
        match silac(p) {
            0.0 => assert_eq!(v[1], None, "{p}"),
            want => {
                let ratio = v[1].unwrap() / v[0].unwrap();
                // the invented isotopes are not the ones of the peptide: only the ratio is asked
                assert!((ratio / want - 1.0).abs() < 0.05, "{p} {ratio}");
            }
        }
    }
    // the level of proteins that change in the same way is set on the ones known
    let d = answer(
        &[
            ("protq", "0.1"),
            ("label", "silac:K8"),
            ("reference", "INV0"),
        ],
        &[pairs()],
    );
    let v = numbers(at(named(&d, "INV0"), "abundance"));
    assert!((v[1].unwrap() / v[0].unwrap() - 1.0).abs() < 0.05, "{v:?}");
}

#[test]
fn the_exports_name_the_samples_and_their_reagents() {
    let q = [("protq", "0.1"), ("label", "tmt6"), ("design", DESIGN)];
    let results = study(&q, &[mixture(&peptides(), 1.0)]).unwrap();
    let csv = super::table::csv(&results.json(), "proteins").unwrap();
    let head = csv.lines().next().unwrap();
    for name in ["ref", "two", "four", "same", "half", "blank"] {
        assert!(head.contains(name), "{head}");
    }
    let tab = results.mztab();
    assert!(tab.contains("assay[2]-quantification_reagent\t[MS, MS:1002617, TMT reagent 127, ]"));
    assert!(tab.contains("assay[6]-ms_run_ref\tms_run[1]\n"));
    assert!(tab.contains("study_variable[3]-description\tfour\n"));
    assert!(tab.contains("MS:1002010"));
    let of = |start: &str| {
        let mut l = tab.lines().filter(|l| l.starts_with(start));
        l.next().unwrap().split('\t').count()
    };
    assert_eq!(of("PRH"), of("PRT"));
    assert_eq!(of("PEH"), of("PEP"));

    let results = study(&[("protq", "0.1"), ("label", "silac:K8")], &[pairs()]).unwrap();
    let tab = results.mztab();
    assert!(tab.contains("[MS, MS:1002612, SILAC heavy reagent, K8]"));
    assert!(tab.contains("\t[UNIMOD, UNIMOD:259, Label:13C(6)15N(2), ]"));
    let heavy = "fixedMod=\"false\" massDelta=\"8.014199\" residues=\"K\"";
    assert!(results.mzid().contains(heavy));
}

#[test]
fn a_label_asked_wrongly_stops_before_the_search() {
    for (q, key) in [
        (vec![("label", "tmt7")], "err.request.badValue"),
        (vec![("design", DESIGN)], "err.proteins.label"),
        (
            vec![("label", "tmt6"), ("design", "a,b\n1,2\n")],
            "err.proteins.design",
        ),
        (
            vec![("label", "tmt6"), ("impurities", "a,b\n1,2\n")],
            "err.proteins.impurities",
        ),
        (vec![("reference", "NOBODY")], "err.request.badValue"),
        (
            vec![("reference", "INV0"), ("normalize", "none")],
            "err.request.badValue",
        ),
        (vec![("purity", "1.5")], "err.request.badValue"),
    ] {
        let Err(e) = study(&q, &[]) else {
            panic!("{q:?}");
        };
        assert_eq!(e.key, key, "{q:?}");
    }
}
