//! Default reference selection when recorded times disagree with filenames.
//! Planning and execution must ask for the same explicit reference.

use crate::statcmp::{compare, plan, CmpCol, CmpIn, CmpOpts};

#[test]
fn a_time_in_the_samples_document_overrides_zero_in_the_filename() {
    let sample = |time| {
        Some(CmpCol {
            name: String::new(),
            role: Some("sample".into()),
            time: Some(time),
        })
    };
    let meta = [sample(5.), sample(30.)];
    let opts = CmpOpts::default();
    for first in ["s_t0", "s_t5"] {
        let names = [first.to_string(), "s_t30".into()];
        let mut input = CmpIn {
            path: "t.csv",
            sha256: "00",
            ids: &[],
            mz: &[],
            rt: &[],
            matrix: &[],
            names: &names,
            meta: Some(&meta),
        };
        for result in [plan(&input, &opts), compare(&input, &opts)] {
            assert_eq!(result.unwrap_err().key, Some("err.compare.selector"));
        }
        let explicit = CmpOpts {
            ref_sel: first.into(),
            ..CmpOpts::default()
        };
        assert!(plan(&input, &explicit).is_ok());
        let partial = [None, sample(30.)];
        for source in [None, Some(partial.as_slice())] {
            input.meta = source;
            assert_eq!(plan(&input, &opts).is_ok(), first == "s_t0");
        }
    }
}
