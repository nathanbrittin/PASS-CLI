//! Which groups are paired by polarity, when, and what the document says of them.

use super::super::auto::{Facts, Options};
use super::super::batch::Pass;
use super::super::Room;
use super::*;
use crate::json::parse;
use crate::step::{registry_from_value, Step};

const ROOM: Room = Room {
    budget_mb: 512.0,
    workers: 2,
};

fn registry() -> Vec<Step> {
    let lists = [
        include_str!("../../../../docs/schemi/steps-1.json"),
        include_str!("../../../../docs/schemi/steps-cli-1.json"),
    ];
    let read = |t: &&str| registry_from_value(&parse(t.as_bytes()).unwrap()).unwrap();
    lists.iter().flat_map(read).collect()
}

fn file(name: &str, polarity: &[i8], lc: &str) -> Facts {
    Facts {
        name: name.into(),
        sha256: crate::budget::sha256_hex(name.as_bytes()),
        kind: "mzml".into(),
        acquisition: "full".into(),
        resolution: "hr".into(),
        polarity: polarity.to_vec(),
        mixed: polarity.len() > 1,
        lc: lc.into(),
        samples: 1,
        ..Facts::default()
    }
}

fn batch(facts: Vec<Facts>) -> Batch {
    Batch::new(facts, Options::default(), registry(), vec![]).unwrap()
}

fn done(b: &mut Batch) {
    for k in 0..b.auto.groups.len() {
        assert!(b.begin(k));
        b.report(k, Pass::default());
    }
}

/// `pairs` of the document as text; empty without the key.
fn pairs(b: &Batch, written: &[&str]) -> String {
    let text = b.json(ROOM, &|p| written.contains(&p));
    let doc = parse(text.as_bytes()).unwrap();
    let mut o = Out::default();
    if let Some(v) = doc.get("pairs") {
        write_value(&mut o, v);
    }
    o.0
}

#[test]
fn a_run_with_both_polarities_pairs_its_two_groups() {
    let mut b = batch(vec![
        file("a.mzML", &[1, -1], "m"),
        file("b.mzML", &[1, -1], "m"),
    ]);
    let id = |pol: i8| {
        let g = b.auto.groups.iter().find(|g| g.polarity == pol);
        g.unwrap().id.clone()
    };
    let (pos, neg) = (id(1), id(-1));
    // before the run nothing is ready, and the plan says the two groups go together
    assert!(b.twins().is_empty());
    let head = format!("[{{\"positive\":\"{pos}\",\"negative\":\"{neg}\"");
    assert_eq!(
        pairs(&b, &[]),
        format!("{head},\"csv\":null,\"pair\":null}}]")
    );
    done(&mut b);
    let t = b.twins().remove(0);
    assert_eq!(t.pos, format!("{pos}/run/gap.mzfeat"));
    assert_eq!(t.neg, format!("{neg}/run/gap.mzfeat"));
    let value = |n: &str| t.params.iter().find(|(k, _)| k == n).unwrap().1.clone();
    assert_eq!(value("rt_tol").f64(), Some(0.1));
    assert_eq!(value("mass_unit").str(), Some("ppm"));
    let page = parse(b.twins_json().as_bytes()).unwrap();
    assert_eq!(page.arr()[0].get("csv").unwrap().str(), Some(&*t.csv));
    let said = pairs(&b, &[&t.csv, &t.doc]);
    assert_eq!(
        said,
        format!("{head},\"csv\":\"{}\",\"pair\":\"{}\"}}]", t.csv, t.doc)
    );
    assert_eq!(b.code(), 0);
    assert!(b.text().contains(&t.csv));
    b.twins_failed(&t.csv, "err.pair.empty");
    assert!(pairs(&b, &[]).ends_with("\"error_key\":\"err.pair.empty\"}]"));
    assert_eq!(b.code(), 1);
}

#[test]
fn another_method_or_a_unit_resolution_group_is_never_paired() {
    let mut low = file("c.mzML", &[1, -1], "m");
    low.resolution = "lr".into();
    for facts in [
        vec![file("a.mzML", &[1], "m"), file("b.mzML", &[-1], "n")],
        vec![file("a.mzML", &[1], "m"), file("b.mzML", &[1], "m")],
        vec![low],
    ] {
        let mut b = batch(facts);
        done(&mut b);
        assert!(b.twins().is_empty());
        assert_eq!(pairs(&b, &[]), "");
    }
}

#[test]
fn a_group_without_a_table_has_no_pairs() {
    let mut b = batch(vec![file("a.mzML", &[1, -1], "m")]);
    assert!(b.begin(0));
    b.report(0, Pass::default());
    b.unreached(1);
    assert!(b.twins().is_empty());
    assert!(pairs(&b, &[]).contains("\"csv\":null"));
}

#[test]
fn a_blank_is_read_only_with_the_samples_of_its_polarity_and_method() {
    // no name says the polarity: the scans do
    let b = batch(vec![
        file("river_1.mzML", &[1], "m"),
        file("river_2.mzML", &[-1], "m"),
        file("blank_1.mzML", &[1], "m"),
        file("blank_2.mzML", &[1], "other"),
    ]);
    let group = |name: &str| {
        let holds = |g: &&super::super::auto::Group| g.roles.iter().any(|r| r.file == name);
        let g = b.auto.groups.iter().find(holds).unwrap();
        let mut files: Vec<&str> = g.roles.iter().map(|r| r.file.as_str()).collect();
        files.sort_unstable();
        files
    };
    assert_eq!(group("river_1.mzML"), ["blank_1.mzML", "river_1.mzML"]);
    // blanks of one polarity only: the other polarity has none
    assert_eq!(group("river_2.mzML"), ["river_2.mzML"]);
    assert_eq!(group("blank_2.mzML"), ["blank_2.mzML"]);
}
