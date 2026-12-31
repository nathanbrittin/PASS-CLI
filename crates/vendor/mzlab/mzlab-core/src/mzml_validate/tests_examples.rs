//! The public example files must pass the validator the site and the CLI share: no error and no warning.
use super::tests::{report, show_all};

#[test]
fn every_public_mzml_example_validates_clean() {
    let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../mzlab/web/esempi");
    let mut seen = 0;
    for e in std::fs::read_dir(&dir).unwrap() {
        let p = e.unwrap().path();
        if p.extension().is_none_or(|x| x != "mzML") {
            continue;
        }
        let r = report(&std::fs::read(&p).unwrap());
        assert!(r.problems.is_empty(), "{}: {}", p.display(), show_all(&r));
        seen += 1;
    }
    assert!(
        seen >= 5,
        "the examples were not found in {}",
        dir.display()
    );
}
