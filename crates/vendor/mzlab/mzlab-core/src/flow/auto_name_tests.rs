use super::*;

#[test]
fn auto_and_shared_sample_readers_agree_on_controls_and_doses() {
    let names = [
        "SolventBlank01.mzML",
        "C0__run.mzML",
        "40ppm_5min.mzML",
        "PMS_40ppm/run.mzML",
        "std_40ppm_10min.mzML",
    ];
    let facts = names.map(|name| Facts {
        name: name.into(),
        ..Facts::default()
    });
    let files = facts.iter().collect::<Vec<_>>();
    let (list, decisions, _) = roles(&files);
    for (i, expected) in ["blank", "t0", "sample", "sample", "std"]
        .iter()
        .enumerate()
    {
        assert_eq!(list[i].role(), *expected, "{}", names[i]);
        assert_eq!(decisions[i].role, *expected);
        assert_eq!(samples::role_and_minutes(names[i]).0, *expected);
        assert_eq!(samples::table_kind_of_name(names[i]), *expected);
    }
    assert_eq!(list[1].time_min, Some(0.0));
    assert_eq!(list[2].time_min, Some(5.0));
    let mut notes = Vec::new();
    role_notes(&files, &decisions, &mut notes);
    for expected in [
        "reaction time, chose sample",
        "reagent, chose sample",
        "reaction time, chose std",
    ] {
        assert!(notes.iter().any(|s| s.contains(expected)), "{notes:?}");
    }
}

/// The files of a series with their start times: `(name, acquired)`.
fn started(v: &[(&str, &str)]) -> Vec<Facts> {
    v.iter()
        .map(|(name, t)| Facts {
            name: name.to_string(),
            acquired: t.to_string(),
            ..Facts::default()
        })
        .collect()
}

#[test]
fn the_place_in_the_run_comes_from_the_start_time_and_not_from_the_name() {
    let facts = started(&[
        ("a_10min.mzML", "2031-02-03T10:20:00Z"),
        ("b_20min.mzML", "2031-02-03T10:40:00Z"),
        ("z_blank.mzML", "2031-02-03T10:00:00Z"),
    ]);
    let (list, _, note) = roles(&facts.iter().collect::<Vec<_>>());
    assert_eq!(list.iter().map(|s| s.order).collect::<Vec<_>>(), [2, 3, 1]);
    assert_eq!(list[2].acquired.as_deref(), Some("2031-02-03T10:00:00Z"));
    assert_eq!(note, None);
}

#[test]
fn a_file_without_a_start_time_leaves_the_order_unknown_and_the_note_names_it() {
    let facts = started(&[
        ("a_10min.mzML", "2031-02-03T10:20:00Z"),
        ("z_blank.mzML", ""),
    ]);
    let files: Vec<&Facts> = facts.iter().collect();
    let (list, _, note) = roles(&files);
    assert!(list.iter().all(|s| s.order == 0));
    assert_eq!(
        note.unwrap(),
        "the order of injection is not known: no start time in z_blank.mzML. Carry-over and drift are not computed"
    );
    // nothing is read along the order of a series with no blank and no QC
    assert_eq!(roles(&files[..1]).2, None);
}
