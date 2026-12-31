use super::*;
use crate::json;

/// A folder with invented names: what the disk lists, the members that make the run, and all the page sends, spelt as it does.
struct Case {
    folder: String,
    listed: Vec<String>,
    run: Vec<String>,
    sent: Vec<String>,
}

/// `tests/test_folder_identity.py` checks the page on the same list, `flow_set_tests.rs` of the CLI the folders on the disk.
fn cases() -> Vec<Case> {
    let at = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../tests/data/folder_identity/members.json"
    );
    let v = json::parse(&std::fs::read(at).unwrap()).unwrap();
    let one = |c: &Value| {
        let folder = c.get("folder").and_then(Value::str).unwrap().to_string();
        let list = |k: &str| -> Vec<String> {
            let own = c.get(k).or(c.get("run")).unwrap().arr().iter();
            own.map(|n| format!("{folder}/{}", n.str().unwrap()))
                .collect()
        };
        Case {
            listed: list("listed"),
            run: list("run"),
            sent: list("sent"),
            folder,
        }
    };
    v.arr().iter().map(one).collect()
}

/// The content of a file is its name, whatever the case it is spelt in.
fn print(name: &str) -> Fingerprint {
    let sha256 = hex(&Sha256::digest(name.to_lowercase().as_bytes()));
    Fingerprint {
        name: name.into(),
        dim: 1,
        probe: sha256[..40].into(),
        sha1: String::new(),
        sha256,
    }
}

fn prints(names: &[String]) -> Vec<Fingerprint> {
    names.iter().map(|n| print(n)).collect()
}

/// The identity up to 1.2: every member as it came.
fn as_it_came(m: &[Fingerprint], sample: u32) -> String {
    let all = m.iter().map(|m| (m.sha256.as_str(), m.probe.as_str()));
    digest(all, sample).0
}

#[test]
fn a_folder_has_one_identity_in_any_order_and_with_its_other_files() {
    for c in cases() {
        let (folder, run) = (c.folder, c.run);
        let names: Vec<&str> = c.listed.iter().map(String::as_str).collect();
        let kept: Vec<&str> = members_of(&names).iter().map(|&i| names[i]).collect();
        assert_eq!(kept, run, "{folder}");
        // the page sends the run, some with what the LC wrote, in the order of the disk
        let one = set_print(&prints(&c.listed), 1);
        let mut back = c.sent.clone();
        back.reverse();
        assert_eq!(set_print(&prints(&back), 1), one, "{folder}");
        assert_eq!(set_print(&prints(&c.sent), 1), one, "{folder}");
        assert_eq!(set_print(&prints(&run), 1), one, "{folder}");
        if let [file] = &run[..] {
            assert_eq!(one.0, print(file).sha256, "{folder}: the file itself");
            continue;
        }
        // the order the app has always given keeps the identity of 1.2
        assert_eq!(as_it_came(&prints(&run), 1), one.0, "{folder}");
        assert_ne!(set_print(&prints(&run), 2), one, "{folder}: another sample");
    }
}

#[test]
fn files_that_are_in_no_folder_count_as_they_come() {
    let pair = prints(&["b.wiff".into(), "b.wiff.scan".into()]);
    assert_eq!(set_print(&pair, 3).0, as_it_came(&pair, 3));
    let turned = prints(&["b.wiff.scan".into(), "b.wiff".into()]);
    assert_ne!(set_print(&turned, 3), set_print(&pair, 3));
    // a folder with none of the files of a run is what it holds
    let odd = prints(&["x.d/a.txt".into(), "x.d/b.txt".into()]);
    assert_eq!(set_print(&odd, 1).0, as_it_came(&odd, 1));
}

fn source(m: &[Fingerprint], sha256: &str) -> Value {
    let rows: Vec<String> = m
        .iter()
        .map(|m| format!(r#"{{"name":"{}","sha256":"{}"}}"#, m.name, m.sha256))
        .collect();
    let text = format!(
        r#"{{"sha256":"{sha256}","members":[{}],"sample":{{"id":1}}}}"#,
        rows.join(",")
    );
    json::parse(text.as_bytes()).unwrap()
}

#[test]
fn a_saved_work_knows_its_file_by_the_new_and_by_the_old_identity() {
    let run = cases().remove(0).run;
    let mut turned = run.clone();
    turned.reverse();
    let m = prints(&turned);
    let (now, before) = (set_print(&m, 1).0, as_it_came(&m, 1));
    assert_ne!(now, before);
    // an index made now opens a work saved before; an index made before opens a work saved in the app
    assert!(is_same(&source(&m, &now), &before));
    assert!(is_same(&source(&m, &before), &now));
    assert!(is_same(&source(&m, &now), &now));
    // a run of one file, saved with the whole folder by an earlier CLI or app
    let m = prints(&cases().pop().unwrap().listed);
    assert!(is_same(
        &source(&m, &set_print(&m, 1).0),
        &as_it_came(&m, 1)
    ));
    // another file, and a work that says nothing
    let mut other = m.clone();
    other[0].sha256 = print("other").sha256;
    assert!(!is_same(&source(&other, &set_print(&other, 1).0), &before));
    assert!(!is_same(&source(&m, &now), ""));
    let lone = json::parse(br#"{"sha256":"ab"}"#).unwrap();
    assert!(is_same(&lone, "ab") && !is_same(&lone, "cd"));
}

/// The members the page of 1.2 sent of each folder, in the order of the disk: a work saved then knows the folder the page of now sends, or the CLI lists.
#[test]
fn a_work_of_1_2_knows_a_folder_of_which_the_page_sent_less() {
    let sent = [
        (
            "agilent_tof.D",
            vec!["MSTS.xml", "MSScan.bin", "MSPeak.bin", "DAD1.sd"],
        ),
        ("chemstation.D", vec!["data.ms", "acqmeth.txt"]),
        ("old_gc.D", vec!["DATA.MS", "ACQMETH.TXT"]),
        ("baf.d", vec!["analysis.baf"]),
        ("baf_lc.d", vec!["analysis.baf"]),
        ("tims_lc.d", vec!["analysis.tdf", "analysis.tdf_bin"]),
        ("trap.d", vec!["analysis.yep"]),
    ];
    for (folder, files) in sent {
        let c = cases().into_iter().find(|c| c.folder == folder).unwrap();
        let at = |n: &&str| c.listed.iter().find(|l| l.ends_with(&format!("/{n}")));
        let then: Vec<String> = files.iter().map(|n| at(n).unwrap().clone()).collect();
        let before = match &prints(&then)[..] {
            [one] => one.sha256.clone(),
            all => as_it_came(all, 1),
        };
        let page: Vec<String> = c
            .listed
            .iter()
            .filter(|l| c.run.contains(l))
            .cloned()
            .collect();
        for now in [&c.listed, &page] {
            let m = prints(now);
            let one = set_print(&m, 1).0;
            assert!(is_same(&source(&m, &one), &before), "{folder}: {now:?}");
            assert!(!is_same(&source(&m, &one), &print("other").sha256));
        }
    }
}

#[test]
fn a_baf_with_another_name_is_the_run_in_the_site_and_in_the_cli() {
    let names = |l: &[&str]| l.iter().map(|n| n.to_string()).collect::<Vec<_>>();
    let listed = names(&[
        "r.d/extension.baf",
        "r.d/Calibrator.ami",
        "r.d/analysis.baf_idx",
        "r.d/S_1.baf",
        "r.d/desktop.ini",
    ]);
    let sent = names(&["r.d/S_1.baf", "r.d/analysis.baf_idx", "r.d/Calibrator.ami"]);
    assert_eq!(set_print(&prints(&listed), 1), set_print(&prints(&sent), 1));
}
