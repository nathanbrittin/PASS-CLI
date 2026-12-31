use super::*;
use crate::readers::{riconosci_in, Member};

fn set(name: &str, bytes: Vec<u8>) -> FileSet {
    FileSet {
        members: vec![Member {
            name: name.into(),
            dim: bytes.len() as u64,
            data: Box::new(bytes),
            sha1: None,
        }],
    }
}

#[test]
fn a_meth_opens_as_one_sample_without_scans_and_gives_its_method() {
    let bytes = crate::method_raw::meth::synthetic_for_tests();
    let mut fs = set("run.meth", bytes.clone());
    assert_eq!(riconosci(&mut fs), Fiducia::Si);
    assert_eq!(riconosci(&mut set("run.raw", bytes.clone())), Fiducia::No);
    assert_eq!(
        riconosci(&mut set("run.meth", b"not ole".to_vec())),
        Fiducia::No
    );
    let mut r = open(fs, &Limits::held()).unwrap();
    assert_eq!(r.samples().len(), 1);
    assert!(r.index(0).unwrap().is_empty());
    assert!(r.method(0).unwrap().contains("\"q1\":200.1"));
    // the registry of the engine finds it by its bytes
    let found = riconosci_in(crate::readers::LETTORI, &mut set("a.meth", bytes));
    assert_eq!(found.map(|e| e.id), Some("thermo-meth"));
}

#[test]
fn the_mzml_of_a_meth_keeps_the_method_document_in_its_run() {
    let mut r = open(
        set("run.meth", crate::method_raw::meth::synthetic_for_tests()),
        &Limits::held(),
    )
    .unwrap();
    let h = r.mzml_header(0).unwrap().unwrap();
    let doc = h
        .run_params
        .iter()
        .find(|(k, _)| k == crate::method::USERPARAM)
        .map(|(_, v)| v.as_str())
        .unwrap();
    assert_eq!(doc, r.method(0).unwrap());
    assert!(h.no_ms1 && h.sources == ["run.meth"]);
}
