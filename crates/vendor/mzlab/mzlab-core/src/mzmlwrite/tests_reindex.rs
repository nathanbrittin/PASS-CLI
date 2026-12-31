//! `plain_to_indexed`: a plain file comes out as the writer's own indexed file, an indexed one as it went in, a broken index is rebuilt.
use super::plain_to_indexed;
use crate::mzml_validate::validate;
use crate::mzmlwrite::tests_index::indexed_sample;

fn wrap(b: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    let n = plain_to_indexed(b, &mut out).unwrap();
    assert_eq!(n, (2, 2));
    out
}

#[test]
fn a_plain_file_gets_the_index_the_writer_gives() {
    let (plain, indexed) = indexed_sample(Vec::new());
    assert_eq!(
        String::from_utf8(wrap(&plain)).unwrap(),
        String::from_utf8(indexed.clone()).unwrap()
    );
    assert_eq!(wrap(&indexed), indexed);
    let r = validate(&wrap(&plain)[..]).unwrap();
    assert!(r.indexed && r.is_valid(), "{:?}", r.problems);
}

#[test]
fn a_wrong_offset_is_rebuilt_and_a_file_that_is_not_mzml_refused() {
    let (_, indexed) = indexed_sample(Vec::new());
    let text = String::from_utf8(indexed.clone()).unwrap();
    let at = text.find("<offset idRef=\"scan=1\">").unwrap() + 23;
    let broken = format!("{}9{}", &text[..at], &text[at..]);
    assert!(!validate(broken.as_bytes()).unwrap().is_valid());
    assert_eq!(wrap(broken.as_bytes()), indexed);
    let mut out = Vec::new();
    let e = plain_to_indexed(&b"<?xml version=\"1.0\"?><mzXML>"[..], &mut out).unwrap_err();
    assert_eq!(e.key, "err.file.mzmlInvalid");
}
