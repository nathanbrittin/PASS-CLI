use super::*;

fn p(kv: &[(&str, f64)]) -> Params {
    kv.iter()
        .map(|(k, v)| (k.to_string(), Value::Num(*v)))
        .collect()
}

#[test]
fn msn_graph_1_renames_and_moves_to_2() {
    let (v, out, m) = migrate_params(
        "spectra.msn_graph",
        1,
        &p(&[("formula", 1.0), ("mz_basso", 100.0), ("prove_min", 2.0)]),
    )
    .unwrap();
    assert_eq!(v, 2);
    assert_eq!(
        out,
        p(&[("formula", 1.0), ("low_mz", 100.0), ("min_evidence", 2.0)])
    );
    assert_eq!(
        m.renamed,
        [
            ("mz_basso".to_string(), "low_mz".to_string()),
            ("prove_min".to_string(), "min_evidence".to_string())
        ]
    );
}

#[test]
fn a_version_1_without_old_names_still_moves_to_2() {
    let (v, out, m) = migrate_params("spectra.msn_graph", 1, &p(&[("formula", 1.0)])).unwrap();
    assert_eq!((v, out.len(), m.renamed.len()), (2, 1, 0));
}

#[test]
fn version_2_with_old_names_is_renamed_and_the_new_name_wins() {
    let (v, out, m) = migrate_params(
        "spectra.msn_graph",
        2,
        &p(&[("isotopi", 0.0), ("isotopes", 1.0), ("regole", 1.0)]),
    )
    .unwrap();
    assert_eq!(v, 2);
    assert_eq!(out, p(&[("isotopes", 1.0), ("rules", 1.0)]));
    assert_eq!(m.renamed, [("regole".to_string(), "rules".to_string())]);
    assert!(migrate_params("spectra.msn_graph", 2, &p(&[("low_mz", 1.0)])).is_none());
    assert!(migrate_params("features.align", 1, &p(&[("mz_basso", 1.0)])).is_none());
}

#[test]
fn names_of_a_set() {
    assert_eq!(
        migrate_name("spectra.msn_graph", 2, "toll_perdita_mda").as_deref(),
        Some("loss_tol_mda")
    );
    assert_eq!(
        migrate_name("spectra.msn_graph", 1, "scelte").as_deref(),
        Some("pick")
    );
    assert_eq!(migrate_name("spectra.msn_graph", 2, "formula"), None);
    assert_eq!(migrate_name("spectra.match", 1, "prove_min"), None);
}

#[test]
fn the_table_has_fourteen_distinct_english_names() {
    assert_eq!(MSN_GRAPH_1_2.len(), 14);
    let mut new: Vec<&str> = MSN_GRAPH_1_2.iter().map(|r| r.1).collect();
    new.sort_unstable();
    new.dedup();
    assert_eq!(new.len(), 14);
}

#[test]
fn table_filter_1_keeps_the_filled_blank_cells_and_2_is_left_alone() {
    let (v, out, _) = migrate_params("table.filter", 1, &p(&[("blank_ratio", 3.0)])).unwrap();
    assert_eq!(v, 2);
    assert!(out.contains(&("blank_cells".to_string(), Value::Str("all".to_string()))));
    // a version 2 plan that leaves the option out takes the default of the step, it is not rewritten
    assert!(migrate_params("table.filter", 2, &p(&[("blank_ratio", 3.0)])).is_none());
    // a version 1 plan that names the option keeps its value
    let given = vec![(
        "blank_cells".to_string(),
        Value::Str("detected".to_string()),
    )];
    let (_, out, _) = migrate_params("table.filter", 1, &given).unwrap();
    assert_eq!(out, given);
}

#[test]
fn transitions_1_keeps_the_edge_line_and_2_keeps_zero() {
    let edges = ("baseline".to_string(), Value::Str("edges".to_string()));
    let (v, out, _) = migrate_params("chrom.transitions", 1, &p(&[("snr_min", 3.0)])).unwrap();
    assert_eq!(v, 3);
    assert!(out.contains(&edges));
    // version 2 measured from zero: its plan keeps it, a version 3 plan takes the default of the step (edges)
    let zero = ("baseline".to_string(), Value::Str("zero".to_string()));
    let (v, out, _) = migrate_params("chrom.transitions", 2, &p(&[("snr_min", 3.0)])).unwrap();
    assert_eq!(v, 3);
    assert!(out.contains(&zero) && !out.contains(&edges));
    assert!(migrate_params("chrom.transitions", 3, &p(&[("snr_min", 3.0)])).is_none());
    // a version 1 plan that chose zero keeps it
    let given = vec![("baseline".to_string(), Value::Str("zero".to_string()))];
    let (_, out, _) = migrate_params("chrom.transitions", 1, &given).unwrap();
    assert_eq!(out, given);
}

#[test]
fn features_detect_1_counts_max_gap_as_missed_scans_and_a_saved_plan_keeps_its_areas() {
    let zero = |mut v: Params| {
        v.push(("area_base".to_string(), Value::Str("zero".to_string())));
        v
    };
    // the scan distance N of version 1 is N - 1 missed scans, never below 0
    for (old, new) in [(0.0, 0.0), (1.0, 0.0), (2.0, 1.0), (3.0, 2.0), (6.0, 5.0)] {
        let (v, out, m) = migrate_params(
            "features.detect",
            1,
            &p(&[("floor", 5e3), ("max_gap", old)]),
        )
        .unwrap();
        assert_eq!((v, m.from, m.to), (3, 1, 3));
        assert_eq!(out, zero(p(&[("floor", 5e3), ("max_gap", new)])));
        assert!(m.renamed.is_empty());
    }
    // left out, the default of the step applies (2 at version 1, 1 at version 2: the same traces)
    let (v, out, _) = migrate_params("features.detect", 1, &p(&[("floor", 5e3)])).unwrap();
    assert_eq!((v, out), (3, zero(p(&[("floor", 5e3)]))));
    // version 2 already counted the missed scans, but measured the areas down to zero
    let (v, out, _) = migrate_params("features.detect", 2, &p(&[("max_gap", 3.0)])).unwrap();
    assert_eq!((v, out), (3, zero(p(&[("max_gap", 3.0)]))));
    // a base that is written stays, and a version 3 plan is left alone
    let foot = vec![("area_base".to_string(), Value::Str("foot".to_string()))];
    assert_eq!(migrate_params("features.detect", 2, &foot).unwrap().1, foot);
    assert!(migrate_params("features.detect", 3, &p(&[("max_gap", 3.0)])).is_none());
    // the name of a `--set` is not changed
    assert_eq!(migrate_name("features.detect", 1, "max_gap"), None);
}
