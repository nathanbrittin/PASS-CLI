//! The glycopeptide search on the invented run of `tests/data/glycopepsearch` (`tests/glycopepsearch_data.py`), which knows what every scan is.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use super::Glycans;
use crate::csv_out::csv_cells;
use crate::idxread::Index;
use crate::json::{parse, Value};
use crate::pepsearch::route::Proteins;
use crate::routes::{Query, Routes};

const RUN: &[u8] = include_bytes!("../../../../../tests/data/glycopepsearch/run.mzML");
const FASTA: &[u8] = include_bytes!("../../../../../tests/data/glycopepsearch/proteins.fasta");
const TRUE: &[u8] = include_bytes!("../../../../../tests/data/glycopepsearch/true.json");

fn routes() -> Routes<Vec<u8>> {
    let size = RUN.len() as u64;
    let p = crate::upload::prepare(&mut RUN.to_vec(), size, "run.mzML").unwrap();
    let idx = crate::mzidx::build_mzml_to_vec(&p.table, RUN, 64 << 20)
        .unwrap()
        .0;
    let n = idx.len() as u64;
    Routes::new(Index::open(idx, n).unwrap())
}

fn ask(q: &str, threads: usize) -> crate::Result<String> {
    let proteins = Proteins {
        name: "proteins.fasta",
        bytes: FASTA,
    };
    let q = format!("of=glycopeptides&{q}");
    routes().peptide_search(&Query::parse(&q), &proteins, threads, &mut |_, _| true)
}

fn doc(q: &str) -> Value {
    parse(ask(q, 2).unwrap().as_bytes()).unwrap()
}

fn at<'a>(v: &'a Value, path: &str) -> &'a Value {
    path.split('.').fold(v, |v, k| v.get(k).unwrap())
}

fn n(v: &Value, path: &str) -> f64 {
    at(v, path).f64().unwrap()
}

fn text<'a>(v: &'a Value, path: &str) -> &'a str {
    at(v, path).str().unwrap()
}

/// What the scan of `m` is.
fn truth<'a>(all: &'a Value, m: &Value) -> Option<&'a Value> {
    all.arr().iter().find(|t| n(t, "scan") == n(m, "scan"))
}

#[test]
fn the_three_answers_are_the_true_ones() {
    let one = ask("", 1).unwrap();
    assert_eq!(one, ask("", 3).unwrap());
    let (d, all) = (parse(one.as_bytes()).unwrap(), parse(TRUE).unwrap());
    let found = at(&d, "matches").arr();
    assert!(found.len() > 125, "{}", found.len());
    let mut chosen = [0; 3];
    for m in found {
        let t = truth(&all, m).expect("a scan without a glycan is accepted");
        assert_eq!(text(m, "sequence"), text(t, "peptide"));
        assert_eq!(text(m, "glycan"), text(t, "glycan"));
        let sites: Vec<f64> = at(m, "site.at")
            .arr()
            .iter()
            .filter_map(Value::f64)
            .collect();
        assert!(sites.contains(&n(t, "site")), "{sites:?}");
        let several = n(t, "sites") > 1.0;
        let i = match text(m, "site.confidence") {
            "rule" => 0,
            "ions" => 1,
            _ => 2,
        };
        assert_eq!((i == 0, i == 2), (!several, sites.len() > 1));
        // the ions of a chain broken by collisions have lost the glycan
        assert!(i != 1 || at(t, "electrons").bool() == Some(true));
        chosen[i] += 1;
    }
    assert!(chosen.iter().all(|k| *k > 10), "{chosen:?}");
}

#[test]
fn an_unlisted_glycan_is_not_forced() {
    // only compositions no scan has
    let d = doc("glycans=Hex9HexNAc8,Hex3HexNAc3NeuAc1&q=1");
    let accepted = at(&d, "matches").arr();
    let sure = accepted.iter().filter(|m| n(m, "glycan_q") <= 0.01);
    assert_eq!(sure.count(), 0);
}

#[test]
fn the_tables_have_the_rows_of_the_json() {
    let d = doc("decoys=1&q=1");
    for (table, key) in [("spectra", "matches"), ("glycopeptides", "glycopeptides")] {
        let csv = ask(&format!("decoys=1&q=1&format=csv&table={table}"), 2).unwrap();
        let lines: Vec<Vec<String>> = csv.lines().map(csv_cells).collect();
        let rows = at(&d, key).arr();
        assert_eq!(lines.len(), rows.len() + 1);
        let column = |name: &str| lines[0].iter().position(|c| c == name).unwrap();
        for (line, row) in lines[1..].iter().zip(rows) {
            assert_eq!(line.len(), lines[0].len());
            assert_eq!(line[column("glycan")], text(row, "glycan"));
            assert_eq!(
                line[column("site_confidence")],
                text(row, "site.confidence")
            );
        }
    }
}

#[test]
fn a_list_of_compositions() {
    let names = |t: &str| -> Vec<String> {
        let all = Glycans::read(t).unwrap().all;
        all.iter().map(super::Glycan::name).collect()
    };
    let same = names("Hex5HexNAc4NeuAc2");
    assert_eq!(
        names("HexNAc(4)Hex(5)NeuAc(2) % 2204.77\n# a comment\n"),
        same
    );
    assert_eq!(names("hex5hexnac4neuac2; Hex5HexNAc4NeuAc2"), same);
    assert_eq!(names("Hex3HexNAc2Fuc1"), names("Hex3HexNAc2dHex1"));
    for odd in ["", "Hex", "Hex5Nope2", "Hex99", "5", "Hex0", "Hex(5", "%"] {
        let e = Glycans::read(odd);
        assert!(odd == "Hex(5" || e.is_err(), "{odd}");
    }
    assert!(Glycans::read("human").unwrap().all.len() < Glycans::read("mammal").unwrap().all.len());
}

#[test]
fn a_decoy_keeps_the_core_and_moves_the_rest() {
    let all = Glycans::read("Hex5HexNAc4dHex1NeuAc2,Hex3HexNAc2")
        .unwrap()
        .all;
    for g in all {
        let moved = g.decoy_mass - g.mass;
        assert!((1.0..=30.0).contains(&moved));
        for (i, (a, b)) in g.kept.iter().zip(&g.shifted).enumerate() {
            let d = b - a;
            assert!(if i < g.core {
                d == 0.0
            } else {
                (1.0..=30.0).contains(&d)
            });
        }
        assert!(g.kept.iter().all(|m| *m < g.mass));
    }
}

#[test]
fn a_question_it_cannot_answer() {
    for (q, key) in [
        ("glycans=Nope3", "err.pepsearch.glycan"),
        ("motif=NXY", "err.request.badValue"),
        ("table=peptides&format=csv", "err.request.badValue"),
    ] {
        assert_eq!(ask(q, 1).unwrap_err().key, key, "{q}");
    }
}
