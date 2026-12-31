//! What the names of files without times propose (`cnd`): invented names.

use super::*;

fn of(files: &[&str]) -> Proposal {
    let names: Vec<(String, String, String)> = files
        .iter()
        .map(|f| (f.to_string(), String::new(), String::new()))
        .collect();
    let list: Vec<Sample> = crate::samples::propose(&names);
    proposal(&list)
}

#[test]
fn a_control_belongs_to_the_condition_its_name_starts() {
    let p = of(&[
        "XA_dark_1.mzML",
        "XA_light_1.mzML",
        "XA_light_acid_1.mzML",
        "XB_dark_1.mzML",
        "XB_light_1.mzML",
        "blank_1.mzML",
    ]);
    assert_eq!(
        p.conditions,
        "XA light=XA_light_1.mzML,XA_dark_1.mzML;XA light acid=XA_light_acid_1.mzML,XA_dark_1.mzML;XB light=XB_light_1.mzML,XB_dark_1.mzML"
    );
    assert!(p.control && p.controls.is_empty());
}

#[test]
fn replicates_join_and_the_name_of_the_study_goes() {
    let p = of(&[
        "Lab_acid_1.mzML",
        "Lab_acid_2.mzML",
        "Lab_base_rep1.mzML",
        "Lab_untreated_1.mzML",
    ]);
    assert_eq!(
        p.conditions,
        "acid=Lab_acid_1.mzML,Lab_acid_2.mzML;base=Lab_base_rep1.mzML"
    );
    assert_eq!(p.controls, "Lab_untreated_1.mzML");
}

#[test]
fn names_that_only_count_are_one_condition() {
    let p = of(&["run_1.mzML", "run_2.mzML", "run_3.mzML"]);
    assert_eq!(
        (p.replicates, p.control, p.conditions.as_str()),
        (false, false, "")
    );
    let many: Vec<String> = (0..20).map(|i| format!("river{i}x_1.mzML")).collect();
    let many: Vec<&str> = many.iter().map(String::as_str).collect();
    assert_eq!(of(&many).conditions, "");
}

#[test]
fn the_signs_of_the_syntax_never_split_a_name() {
    let p = of(&["a,b=1_x.mzML", "c;f_x.mzML"]);
    assert_eq!(p.conditions.split(';').count(), 2, "{}", p.conditions);
    assert!(p.conditions.contains("a?b?1_x.mzML") && p.conditions.contains("c?f_x.mzML"));
}

#[test]
fn the_words_every_name_ends_with_go_too() {
    let p = of(&["XA_dark_pos.mzML", "XA_acid_pos.mzML", "XA_base_pos.mzML"]);
    assert_eq!(p.conditions, "acid=XA_acid_pos.mzML;base=XA_base_pos.mzML");
}

#[test]
fn an_edit_for_the_whole_batch_keeps_the_files_of_each_group() {
    let names = ["acid_1.mzML", "ctrl_1.mzML"];
    let list: Vec<Sample> = names.iter().map(|n| Sample::new(n, "", 1)).collect();
    let said = "acid=ACID_*,acid_9.mzML;base=base_1.mzML";
    let (kept, gone) = only("conditions", said, &|n| answers(n, &list));
    assert_eq!(kept, "acid=ACID_*");
    assert_eq!(gone, ["acid_9.mzML", "base_1.mzML"]);
    // a part the step cannot read stays: the step says what is wrong with it
    assert_eq!(only("conditions", "acid", &|_| false).0, "acid");
    let kept = only("controls", "ctrl*,none*", &|n| answers(n, &list)).0;
    assert_eq!(kept, "ctrl*");
}
