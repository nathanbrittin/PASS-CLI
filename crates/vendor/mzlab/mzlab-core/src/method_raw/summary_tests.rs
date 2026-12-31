use super::*;

const TEXT: &str = "Orbitrap Fusion Method Summary\r\n\r\nGlobal Settings\r\n\tMethod Duration (min) = 30\r\n\r\nExperiment 1\r\n\tExperiment Name = MS\r\n\r\n\t\tScan MasterScan\r\n\t\t\tMSn Level = 1\r\n\t\t\tOrbitrap Resolution = 60K\r\n\t\t\tScan Range (m/z) = 150-800\r\n\t\t\tMaximum Injection Time (ms) = 100\r\n\t\t\tPolarity = Positive\r\n\r\n\t\tFilter IntensityThreshold\r\n\t\t\tMinimum Intensity = 9999\r\n\r\nScan Event 1\r\n\t\tScan ddMSnScan\r\n\t\t\tMSn Level = 2\r\n\t\t\tIsolation Window = Custom\r\n\t\t\tIsolation Window (m/z) = 1.5\r\n\t\t\tHCD Collision Energies (%) = 20, 35, 60\r\n\t\t\tOrbitrap Resolution = 22500\r\n";

#[test]
fn each_scan_block_is_an_experiment_with_its_level_range_and_energies() {
    let e = experiments(&[TEXT]);
    assert_eq!(e.len(), 2);
    let j = |v: &V| v.json();
    let (a, b) = (j(&e[0]), j(&e[1]));
    assert!(
        a.contains("\"type\":\"MasterScan\"") && a.contains("\"ms_level\":1"),
        "{a}"
    );
    assert!(
        a.contains("\"mz\":[150,800]") && a.contains("\"resolution\":60000"),
        "{a}"
    );
    assert!(a.contains("\"polarity\":\"Positive\""), "{a}");
    // the lines of a filter are not the scan's
    assert!(!a.contains("Minimum Intensity"), "{a}");
    assert!(
        b.contains("\"isolation_mz\":1.5") && b.contains("\"nce\":[20,35,60]"),
        "{b}"
    );
    assert!(b.contains("\"resolution\":22500"), "{b}");
}

#[test]
fn a_text_that_is_not_a_summary_or_has_no_scan_gives_none() {
    assert!(experiments(&["Experiment Type: SRM\nCompound Name | x"]).is_empty());
    assert!(experiments(&["Some Method Summary\n\tGlobal Settings\n\tA = 1"]).is_empty());
}

#[test]
fn global_settings_become_settings_with_units_and_lists() {
    let t = "Orbitrap Fusion Method Summary\r\n\r\nGlobal Settings\r\n\tMethod Duration (min) = 30\r\n\tUse Lock Masses = Off\r\n\tStepped Energies = 20, 35, 60\r\n\r\nExperiment 1\r\n\tOther Thing = 7\r\n";
    let (s, cut) = global_settings(&[t], &[]);
    assert!(!cut);
    let by = |id: &str| s.iter().find(|x| x.id == id).cloned();
    let d = by("method_duration").unwrap();
    assert_eq!((d.numbers, d.unit.as_str()), (vec![30.0], "min"));
    assert_eq!(d.label, "Method Duration (min)");
    assert_eq!(by("use_lock_masses").unwrap().text, "Off");
    assert_eq!(
        by("stepped_energies").unwrap().numbers,
        vec![20.0, 35.0, 60.0]
    );
    // nothing after the first experiment, and no repeat of a known id
    assert!(by("other_thing").is_none());
    assert!(global_settings(&[t], &s).0.is_empty());
    assert!(
        global_settings(&["Plain text\nGlobal Settings\n\tA = 1"], &[])
            .0
            .is_empty()
    );
}

#[test]
fn too_many_or_too_long_settings_are_cut_and_told() {
    let mut t = String::from("X Method Summary\nGlobal Settings\n");
    for i in 0..70 {
        t += &format!("\tSetting {i} = {i}\n");
    }
    t += &format!("\tLong One = {}\n", "a".repeat(300));
    let (s, cut) = global_settings(&[t.as_str()], &[]);
    assert!(cut && s.len() == 64);
    // a label with a huge unit is cut too
    let big = format!(
        "X Method Summary\nGlobal Settings\n\tA ({}) = 1\n",
        "u".repeat(600_000)
    );
    let (s, cut) = global_settings(&[big.as_str()], &[]);
    assert!(cut && s.is_empty());
}
