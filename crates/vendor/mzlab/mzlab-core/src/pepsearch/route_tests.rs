//! `/api/pepsearch` on the invented run of `tests/data/pepsearch` (`tests/pepsearch_data.py`): what is read from the index, the settings, the answers.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use super::route::Proteins;
use crate::csv_out::csv_cells;
use crate::idxread::Index;
use crate::json::{parse, Value};
use crate::mzml::Spectrum;
use crate::mzmlwrite::{Header, MzmlWriter, SpectrumExtra};
use crate::routes::{Query, Routes};

const RUN: &[u8] = include_bytes!("../../../../tests/data/pepsearch/run.mzML");
const FASTA: &[u8] = include_bytes!("../../../../tests/data/pepsearch/proteins.fasta");

fn routes(mzml: &[u8]) -> Routes<Vec<u8>> {
    let size = mzml.len() as u64;
    let p = crate::upload::prepare(&mut mzml.to_vec(), size, "run.mzML").unwrap();
    let idx = crate::mzidx::build_mzml_to_vec(&p.table, mzml, 64 << 20)
        .unwrap()
        .0;
    let n = idx.len() as u64;
    Routes::new(Index::open(idx, n).unwrap())
}

fn ask(r: &mut Routes<Vec<u8>>, q: &str, threads: usize) -> crate::Result<String> {
    let proteins = Proteins {
        name: "proteins.fasta",
        bytes: FASTA,
    };
    r.peptide_search(&Query::parse(q), &proteins, threads, &mut |_, _| true)
}

fn doc(r: &mut Routes<Vec<u8>>, q: &str) -> Value {
    parse(ask(r, q, 2).unwrap().as_bytes()).unwrap()
}

fn at<'a>(v: &'a Value, path: &str) -> &'a Value {
    path.split('.').fold(v, |v, k| v.get(k).unwrap())
}

fn n(v: &Value, path: &str) -> f64 {
    at(v, path).f64().unwrap()
}

#[test]
fn the_run_is_read_searched_and_told() {
    let mut r = routes(RUN);
    let text = ask(&mut r, "", 1).unwrap();
    assert_eq!(text, ask(&mut r, "", 3).unwrap());
    let d = parse(text.as_bytes()).unwrap();
    assert_eq!(at(&d, "schema").str(), Some("peptide-search/1"));
    let counts = ["ms2", "searched", "centroided", "left.dia", "left.negative"];
    let counts = counts.map(|k| n(&d, &format!("spectra.{k}")));
    assert_eq!(counts, [130.0, 128.0, 0.0, 1.0, 1.0]);
    assert_eq!(n(&d, "fasta.proteins"), 16.0);
    assert_eq!(n(&d, "fasta.left.decoys"), 1.0);
    let named: Vec<_> = at(&d, "fasta.left.damaged_names").arr().iter().collect();
    assert_eq!(named[0].str(), Some("INV99"));
    let found = at(&d, "matches").arr();
    // the 120 peptides, each once: the noise is not among them
    assert_eq!(found.len(), 120);
    assert_eq!(at(&d, "peptides").arr().len(), 120);
    assert_eq!(n(&d, "spectra.accepted"), 120.0);
    for m in found {
        assert!(n(m, "ppm").abs() < 1.0 && n(m, "q") <= 0.01 && n(m, "peptide_q") <= 0.01);
        assert!(!at(m, "proteins").arr().is_empty());
        let peptide = at(m, "peptide").str().unwrap();
        assert_eq!(
            peptide.contains("[Oxidation]"),
            !at(m, "sites").arr().is_empty()
        );
    }
    let isotopes = found.iter().filter(|m| n(m, "isotope") == 1.0).count();
    assert_eq!(isotopes, 7);
}

#[test]
fn the_csv_has_the_rows_of_the_json() {
    let mut r = routes(RUN);
    let d = doc(&mut r, "decoys=1&q=1");
    for (table, name, key) in [
        ("spectra", "matches", "peptide"),
        ("peptides", "peptides", "sequence"),
    ] {
        let q = format!("decoys=1&q=1&format=csv&table={table}");
        let csv = ask(&mut r, &q, 1).unwrap();
        let mut lines = csv.lines().map(csv_cells);
        let head = lines.next().unwrap();
        let column = head.iter().position(|h| h == key).unwrap();
        let rows: Vec<_> = lines.collect();
        assert!(rows.iter().all(|r| r.len() == head.len()));
        let of_json: Vec<_> = at(&d, name)
            .arr()
            .iter()
            .map(|m| at(m, key).str().unwrap().to_string())
            .collect();
        let answer = ask(&mut r, "decoys=1&q=1", 1).unwrap();
        assert_eq!(csv, super::table::csv(&answer, table).unwrap());
        let of_csv: Vec<_> = rows.iter().map(|r| r[column].clone()).collect();
        assert_eq!(of_csv, of_json);
    }
}

#[test]
fn a_csv_is_made_of_an_answer_only() {
    let answer = r#"{"schema":"peptide-search/1","peptides":[{"sequence":"PEPTIDEK","proteins":[{"accession":"A,1","start":3},{"accession":"A,1","start":30},{"accession":"B","start":1}],"decoy":false,"score":30.5,"q":0.004,"spectra":2,"best_scan":7}],"matches":[]}"#;
    let want = "sequence,proteins,decoy,score,q,spectra,best_scan\nPEPTIDEK,\"A,1;B\",0,30.500,0.004000,2,7\n";
    assert_eq!(super::table::csv(answer, "peptides").unwrap(), want);
    for (text, table) in [(answer, "proteins"), ("{}", "peptides"), ("no", "spectra")] {
        assert!(super::table::csv(text, table).is_err(), "{table}");
    }
}

#[test]
fn a_gzip_fasta_is_read_as_it_is() {
    let mut z = flate2::write::GzEncoder::new(vec![], flate2::Compression::fast());
    std::io::Write::write_all(&mut z, FASTA).unwrap();
    let (whole, mut r) = (z.finish().unwrap(), routes(RUN));
    let mut go = |bytes: &[u8]| {
        let name = "proteins.fasta.gz";
        let proteins = Proteins { name, bytes };
        r.peptide_search(&Query(vec![]), &proteins, 1, &mut |_, _| true)
    };
    let d = parse(go(&whole).unwrap().as_bytes()).unwrap();
    assert_eq!(n(&d, "spectra.accepted"), 120.0);
    assert!(go(&whole[..whole.len() / 2]).is_err());
}

#[test]
fn settings_are_read_and_told() {
    let mut r = routes(RUN);
    let q = "enzyme=lys-c&missed=1&length=6-30&fixed=none&variable=Phospho@S,T,Y;Oxidation@M&maxvar=1&prec=0.01Da&frag=15 ppm&isotopes=0&charges=2-3&series=y&depth=6&minions=5&q=0.05";
    let d = doc(&mut r, q);
    let mut s = crate::json::Out(String::new());
    crate::json::write_value(&mut s, at(&d, "settings"));
    assert_eq!(s.0, "{\"enzyme\":\"lys-c\",\"missed\":1,\"length\":[6,30],\"fixed\":[],\"variable\":[\"Phospho@S,T,Y\",\"Oxidation@M\"],\"max_variable\":1,\"precursor\":{\"tol\":0.01,\"unit\":\"Da\",\"auto\":false},\"fragment\":{\"tol\":15,\"unit\":\"ppm\",\"auto\":false},\"isotopes\":0,\"charges\":[2,3],\"series\":[\"y\"],\"depth\":6,\"min_ions\":5,\"q\":0.05,\"decoys\":false}");
    for wrong in [
        "enzyme=nosuch",
        "missed=1.5",
        "missed=99",
        "length=a-b",
        "prec=10",
        "frag=0ppm",
        "variable=Nosuch@M",
        "series=q",
        "q=0",
        "format=xml",
        "table=spectra",
        "format=csv&table=proteins",
    ] {
        assert!(ask(&mut r, wrong, 1).is_err(), "{wrong}");
    }
}

/// The scans of one invented peptide: centroids or profile, with the words of an ion trap or of an Orbitrap.
fn one(profile: bool, filter: &str) -> Vec<u8> {
    let p = crate::peptide::Peptide::parse("LLDEFTGEVWK").unwrap();
    let forms = p.forms().unwrap();
    let ions = p.fragments(&forms, &Default::default()).unwrap();
    let mut lines: Vec<f64> = ions.iter().map(|f| f.mz).filter(|m| *m > 150.0).collect();
    crate::sortc::by(&mut lines, f64::total_cmp);
    let (mut mz, mut y): (Vec<f64>, Vec<f64>) = (vec![], vec![]);
    for m in lines {
        if profile {
            for k in -8..=8 {
                mz.push(m + f64::from(k) * 0.002);
                y.push(1e5 * libm::exp(-f64::from(k * k) / 12.0));
            }
        } else {
            mz.push(m);
            y.push(1e5);
        }
    }
    let mut w = MzmlWriter::new(Vec::new(), &Header::default()).unwrap();
    w.open_spectra(1).unwrap();
    let s = Spectrum {
        id: "scan=1".into(),
        level: 2,
        rt: 1.0,
        polarity: 1,
        profile,
        filter: filter.into(),
        precursor: Some(p.atoms(&forms[0]).unwrap().mz(2)),
        intensity: y.iter().map(|v| *v as f32).collect(),
        mz,
        ..Default::default()
    };
    let extra = SpectrumExtra {
        charge: Some(2),
        ..Default::default()
    };
    w.spectrum_with(&s, &extra).unwrap();
    w.close_spectra().unwrap();
    w.finish().unwrap()
}

#[test]
fn profile_spectra_become_centroids_and_the_run_chooses_the_tolerance() {
    let fasta = Proteins {
        name: "p",
        bytes: b">P\nAAGKLLDEFTGEVWKAA\n",
    };
    let sharp = "FTMS + p NSI d Full ms2 640.0000@hcd28.00 [100.00-1500.00]";
    let trap = "ITMS + c NSI d Full ms2 640.0000@cid35.00 [100.00-1500.00]";
    for (profile, filter, unit) in [(true, sharp, "ppm"), (false, trap, "Da")] {
        let mut r = routes(&one(profile, filter));
        let mut go = |step: &mut dyn FnMut(usize, usize) -> bool| {
            r.peptide_search(&Query::parse("q=1"), &fasta, 1, step)
        };
        let d = parse(go(&mut |_, _| true).unwrap().as_bytes()).unwrap();
        assert_eq!(n(&d, "spectra.centroided"), f64::from(u8::from(profile)));
        assert_eq!(at(&d, "settings.fragment.unit").str(), Some(unit));
        let m = &at(&d, "matches").arr()[0];
        assert_eq!(at(m, "peptide").str(), Some("LLDEFTGEVWK"));
        assert!(at(m, "ions").arr()[0].f64().unwrap() >= 15.0);
        let stopped = go(&mut |_, _| false).unwrap_err();
        assert_eq!(stopped.key, "err.load.cancelled");
    }
}
