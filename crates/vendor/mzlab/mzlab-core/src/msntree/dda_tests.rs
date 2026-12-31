//! A data-dependent (DDA) file reaches `msn_tree` with MS2 scans of many precursors and no MS3: the answer is a named error, never a missing route.

use super::{msn_tree, TreeScan};

/// One MS1 survey then `n` MS2 scans, each with its own invented precursor (a path of one stage).
fn dda(n: usize) -> Vec<TreeScan> {
    let mut v = vec![TreeScan {
        index: 0,
        level: 1,
        polarity: 1,
        path: vec![],
    }];
    for i in 0..n {
        let mz = 150.0 + i as f64 * 1.5;
        v.push(TreeScan {
            index: i + 1,
            level: 2,
            polarity: 1,
            path: vec![(mz, "cid".into(), 30.0)],
        });
    }
    v
}

fn key(scans: &[TreeScan]) -> String {
    msn_tree(scans, |_| Ok((vec![100.0], vec![1.0])), None, 5.0)
        .expect_err("a DDA file has no MSn tree")
        .key
        .to_string()
}

#[test]
fn a_dda_file_with_few_precursors_asks_for_a_second_stage() {
    assert_eq!(key(&dda(5)), "err.tree.needStages");
}

#[test]
fn a_dda_file_with_many_precursors_still_asks_for_a_second_stage() {
    // the stage check comes before the size check: the message names the cause, not the count
    assert_eq!(key(&dda(450)), "err.tree.needStages");
}

#[test]
fn a_file_without_any_ms2_has_no_path() {
    let only_ms1 = vec![TreeScan {
        index: 0,
        level: 1,
        polarity: 1,
        path: vec![],
    }];
    assert_eq!(key(&only_ms1), "err.tree.noPath");
}
