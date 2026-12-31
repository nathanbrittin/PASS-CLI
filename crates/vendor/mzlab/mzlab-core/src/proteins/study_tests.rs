//! Three invented runs of the same proteins in known amounts, from the mzML to the numbers and to the two exports.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::fmt::Write as _;

use super::{Results, Study};
use crate::idxread::Index;
use crate::json::{parse, Value};
use crate::mzml::Spectrum;
use crate::mzmlwrite::{Header, MzmlWriter, SpectrumExtra};
use crate::pepsearch::route::Proteins;
use crate::peptide::Peptide;
use crate::routes::{Query, Routes};

pub(super) const PROTEINS: usize = 14;
const EACH: usize = 9;
/// Of the runs: how much was injected.
const INJECTED: [f64; 3] = [1.0, 0.5, 1.5];

/// A peptide of the invented proteins: its residues, its proteins' number, its response, when it comes, min.
pub(super) struct One {
    pub text: String,
    pub protein: usize,
    pub response: f64,
    pub rt: f64,
}

/// Peptides with invented residues, always the same ones.
pub(super) fn peptides() -> Vec<One> {
    let mut seed = 7u64;
    let mut next = |n: usize| {
        seed = seed
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        ((seed >> 33) as usize) % n
    };
    let letters = b"AGSVTLNDQEFYW";
    (0..PROTEINS * EACH)
        .map(|k| {
            let mut text: String = (0..9 + next(4))
                .map(|_| char::from(letters[next(13)]))
                .collect();
            text.push('K');
            One {
                text,
                protein: k / EACH,
                response: 1e6 * (1.0 + next(50) as f64),
                rt: 1.0 + 0.07 * k as f64,
            }
        })
        .collect()
}

/// The amount of a protein in each run before the injection: the first is four times higher in the second run, the second is not in the third.
fn amount(protein: usize, run: usize) -> f64 {
    match (protein, run) {
        (0, 1) => 4.0,
        (1, 2) => 0.0,
        _ => 1.0,
    }
}

pub(super) fn fasta(all: &[One]) -> String {
    let mut out = String::new();
    for p in 0..PROTEINS {
        let of = all
            .iter()
            .filter(|o| o.protein == p)
            .map(|o| o.text.as_str());
        let whole: String = of.collect();
        let _ = writeln!(out, ">INV{p} invented & <odd> protein {p}\n{whole}");
        if p == 2 {
            let _ = writeln!(out, ">TWIN the same peptides\nGGGK{whole}");
        }
        if p == 3 {
            let _ = writeln!(
                out,
                ">PART two of its peptides\n{}{}",
                all[p * EACH].text,
                all[p * EACH + 1].text
            );
        }
    }
    out
}

/// A run: a survey scan each 0.01 min, a product-ion scan at the top of each peptide.
fn run(all: &[One], run: usize) -> Vec<u8> {
    let ions: Vec<(f64, Vec<f64>, &One)> = all
        .iter()
        .map(|o| {
            let p = Peptide::parse(&o.text).unwrap();
            let forms = p.forms().unwrap();
            let lines = p.fragments(&forms, &Default::default()).unwrap();
            let mut lines: Vec<f64> = lines.iter().map(|f| f.mz).filter(|m| *m > 150.0).collect();
            crate::sortc::by(&mut lines, f64::total_cmp);
            (p.atoms(&forms[0]).unwrap().mz(2), lines, o)
        })
        .collect();
    let mut w = MzmlWriter::new(Vec::new(), &Header::default()).unwrap();
    let scans = 1150;
    w.open_spectra(scans + all.len()).unwrap();
    let mut number = 0;
    let mut write = |w: &mut MzmlWriter<Vec<u8>>, s: Spectrum, charge: Option<i32>| {
        number += 1;
        let id = format!("controllerType=0 controllerNumber=1 scan={number}");
        let extra = SpectrumExtra {
            charge,
            ..Default::default()
        };
        w.spectrum_with(
            &Spectrum {
                id,
                polarity: 1,
                ..s
            },
            &extra,
        )
        .unwrap();
    };
    for k in 0..scans {
        let rt = k as f64 * 0.01;
        let mut peaks: Vec<(f64, f64)> = vec![(300.0, 1e3)];
        for (mz, _, o) in &ions {
            let x = (rt - o.rt) / 0.03;
            let y = o.response * amount(o.protein, run) * INJECTED[run] * libm::exp(-x * x / 2.0);
            if y > 100.0 {
                for (i, part) in [1.0, 0.6, 0.2].into_iter().enumerate() {
                    peaks.push((mz + i as f64 * crate::elements::C13_STEP / 2.0, y * part));
                }
            }
        }
        crate::sortc::slice_by(&mut peaks, |a, b| a.0.total_cmp(&b.0));
        let s = Spectrum {
            level: 1,
            rt,
            filter: "FTMS + p NSI Full ms [300.00-1500.00]".into(),
            mz: peaks.iter().map(|p| p.0).collect(),
            intensity: peaks.iter().map(|p| p.1 as f32).collect(),
            ..Default::default()
        };
        write(&mut w, s, None);
        for (mz, lines, o) in &ions {
            if (o.rt - rt).abs() < 0.004 && amount(o.protein, run) > 0.0 {
                let s = Spectrum {
                    level: 2,
                    rt: rt + 0.002,
                    filter: "FTMS + c NSI d Full ms2 500.0000@hcd28.00 [100.00-1500.00]".into(),
                    precursor: Some(*mz),
                    intensity: vec![1e5; lines.len()],
                    mz: lines.clone(),
                    ..Default::default()
                };
                write(&mut w, s, Some(2));
            }
        }
    }
    w.close_spectra().unwrap();
    w.finish().unwrap()
}

pub(super) fn routes(mzml: &[u8]) -> Routes<Vec<u8>> {
    let size = mzml.len() as u64;
    let p = crate::upload::prepare(&mut mzml.to_vec(), size, "run.mzML").unwrap();
    let idx = crate::mzidx::build_mzml_to_vec(&p.table, mzml, 64 << 20)
        .unwrap()
        .0;
    let n = idx.len() as u64;
    Routes::new(Index::open(idx, n).unwrap())
}

fn study(q: &str, runs: &[usize]) -> Results {
    let all = peptides();
    let text = fasta(&all);
    let proteins = Proteins {
        name: "invented proteins.fasta",
        bytes: text.as_bytes(),
    };
    let mut s = Study::new(&Query::parse(q), &proteins).unwrap();
    for r in runs {
        s.add(
            &format!("run {r}.mzML"),
            &mut routes(&run(&all, *r)),
            2,
            &mut |_, _| true,
        )
        .unwrap();
    }
    s.finish().unwrap()
}

pub(super) fn at<'a>(v: &'a Value, path: &str) -> &'a Value {
    path.split('.').fold(v, |v, k| v.get(k).unwrap())
}

pub(super) fn numbers(v: &Value) -> Vec<Option<f64>> {
    v.arr().iter().map(Value::f64).collect()
}

/// The protein of the answer with this accession first.
pub(super) fn named<'a>(d: &'a Value, name: &str) -> &'a Value {
    let mut all = at(d, "proteins").arr().iter();
    all.find(|p| at(p, "accessions").arr()[0].str() == Some(name))
        .unwrap()
}

#[test]
fn known_amounts_come_back_and_what_is_missing_stays_missing() {
    let results = study("protq=0.1", &[0, 1, 2]);
    let d = parse(results.json().as_bytes()).unwrap();
    assert_eq!(at(&d, "schema").str(), Some("protein-quant/1"));
    assert_eq!(at(&d, "accepted.proteins").f64(), Some(PROTEINS as f64));
    let factors: Vec<f64> = at(&d, "runs")
        .arr()
        .iter()
        .map(|r| at(r, "factor").f64().unwrap())
        .collect();
    assert!((factors[1] / factors[0] - 2.0).abs() < 0.02, "{factors:?}");
    assert!(
        (factors[2] / factors[0] - 1.0 / 1.5).abs() < 0.02,
        "{factors:?}"
    );
    for p in 0..PROTEINS {
        let one = named(&d, &format!("INV{p}"));
        let v = numbers(at(one, "abundance"));
        for r in 1..3 {
            match (amount(p, r) > 0.0, v[r]) {
                (true, Some(x)) => {
                    let ratio = x / v[0].unwrap();
                    assert!((ratio / amount(p, r) - 1.0).abs() < 0.03, "{p} {r} {ratio}");
                }
                (false, None) => assert_eq!(numbers(at(one, "sum"))[r], None),
                odd => panic!("{p} {r} {odd:?}"),
            }
        }
        assert_eq!(at(one, "coverage").f64(), Some(1.0));
        assert_eq!(at(one, "own").f64(), Some(EACH as f64));
    }
    let twin = named(&d, "INV2");
    assert_eq!(at(twin, "accessions").arr()[1].str(), Some("TWIN"));
    let part = &at(named(&d, "INV3"), "explained").arr()[0];
    assert_eq!(
        (at(part, "accession").str(), at(part, "whole").bool()),
        (Some("PART"), Some(true))
    );
    // without the factors the injected amount is in the numbers
    let raw = parse(study("protq=0.1&normalize=none", &[0, 1]).json().as_bytes()).unwrap();
    let v = numbers(at(named(&raw, "INV5"), "abundance"));
    assert!((v[1].unwrap() / v[0].unwrap() - 0.5).abs() < 0.02, "{v:?}");
}

#[test]
fn the_tables_have_the_rows_of_the_json() {
    let answer = study("protq=0.1", &[0, 2]).json();
    let d = parse(answer.as_bytes()).unwrap();
    for (table, key) in [("proteins", "abundance"), ("ions", "area")] {
        let csv = super::table::csv(&answer, table).unwrap();
        let rows: Vec<Vec<String>> = csv.lines().map(crate::csv_out::csv_cells).collect();
        let of = at(&d, table).arr();
        assert_eq!(rows.len(), of.len() + 1);
        assert!(rows.iter().all(|r| r.len() == rows[0].len()));
        let column = (rows[0].iter())
            .position(|h| *h == format!("{key} run 2.mzML"))
            .unwrap();
        for (row, v) in rows[1..].iter().zip(of) {
            assert_eq!(row[column].parse().ok(), at(v, key).arr()[1].f64());
        }
    }
    // the protein that is not in the last run has an empty cell there
    assert!(super::table::csv(&answer, "proteins")
        .unwrap()
        .contains(",,"));
    assert!(super::table::csv(&answer, "peptides").is_err());
    assert!(super::table::csv("{}", "ions").is_err());
}

#[test]
fn the_exports_hold_the_same_proteins_and_spectra() {
    let results = study("protq=0.1", &[0, 2]);
    let d = parse(results.json().as_bytes()).unwrap();
    let accepted: f64 = at(&d, "runs")
        .arr()
        .iter()
        .map(|r| at(r, "accepted").f64().unwrap())
        .sum();
    let x = results.mzid();
    let times = |what: &str| x.matches(what).count();
    assert_eq!(times("<ProteinAmbiguityGroup "), PROTEINS);
    assert_eq!(times("<SpectrumIdentificationItem "), accepted as usize);
    assert_eq!(times("<SpectraData "), 2);
    assert!(x.contains("invented &amp; &lt;odd&gt; protein"));
    assert!(x.contains(r#"location="file:///invented%20proteins.fasta""#));
    assert!(x.contains(r#"name="sequence same-set protein" value="PDH_3""#));
    assert!(x.contains(r#"name="sequence sub-set protein""#));
    assert!(x.contains(r#"spectrumID="controllerType=0 controllerNumber=1 scan="#));
    let t = results.mztab();
    for (head, row, rows) in [
        ("PRH", "PRT", PROTEINS),
        ("PEH", "PEP", at(&d, "ions").arr().len()),
    ] {
        let head: Vec<&str> = t
            .lines()
            .find(|l| l.starts_with(head))
            .unwrap()
            .split('\t')
            .collect();
        let all: Vec<Vec<&str>> = (t.lines().filter(|l| l.starts_with(row)))
            .map(|l| l.split('\t').collect())
            .collect();
        assert_eq!(all.len(), rows);
        assert!(all.iter().all(|r| r.len() == head.len()));
    }
    let head: Vec<&str> = t
        .lines()
        .find(|l| l.starts_with("PRH"))
        .unwrap()
        .split('\t')
        .collect();
    let cell = |name: &str, column: &str| {
        let row = t
            .lines()
            .find(|l| l.starts_with(&format!("PRT\t{name}\t")))
            .unwrap();
        let k = head.iter().position(|h| *h == column).unwrap();
        row.split('\t').nth(k).unwrap().to_string()
    };
    assert_eq!(cell("INV1", "protein_abundance_assay[2]"), "null");
    assert_ne!(cell("INV1", "protein_abundance_assay[1]"), "null");
    assert_eq!(cell("INV2", "ambiguity_members"), "TWIN");
    assert_eq!(cell("INV3", "opt_global_subset_members"), "PART");
    assert_eq!(cell("INV1", "num_psms_ms_run[2]"), "0");
}

#[test]
fn wrong_settings_and_runs_are_refused() {
    let proteins = Proteins {
        name: "p",
        bytes: b">P\nAAGKLLDEFTGEVWKAA\n",
    };
    for wrong in [
        "protq=0",
        "protq=2",
        "normalize=mean",
        "common=0",
        "common=1.5",
    ] {
        assert!(
            Study::new(&Query::parse(wrong), &proteins).is_err(),
            "{wrong}"
        );
    }
    let new = || Study::new(&Query::parse(""), &proteins).unwrap();
    assert_eq!(new().finish().err().unwrap().key, "err.pepsearch.noMs2");
    let all = peptides();
    let mut r = routes(&run(&all[..2], 0));
    let stopped = new().add("a", &mut r, 1, &mut |_, _| false).unwrap_err();
    assert_eq!(stopped.key, "err.load.cancelled");
}
