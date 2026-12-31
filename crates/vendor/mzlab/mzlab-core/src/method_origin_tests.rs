use super::*;

#[test]
fn a_path_is_joined_and_cut_to_its_name() {
    assert_eq!(
        join_path("D:\\Lab\\Study_A", "sample_01.raw"),
        "D:\\Lab\\Study_A\\sample_01.raw"
    );
    assert_eq!(join_path("D:\\Lab\\", "a.raw"), "D:\\Lab\\a.raw");
    assert_eq!(join_path("", "a.raw"), "a.raw");
    assert_eq!(join_path("D:\\Lab", "E:\\Other\\a.raw"), "E:\\Other\\a.raw");
    assert_eq!(join_path("", ""), "");
    assert_eq!(base_name("D:\\Lab\\a.raw"), "a.raw");
    assert_eq!(base_name("/data/x.d/"), "");
}

#[test]
fn the_path_of_a_wiff_is_found_in_a_text() {
    let t = "saved as D:\\Analyst Data\\Projects\\Example\\run_01.wiff by the driver";
    assert_eq!(
        path_ending(t, ".wiff").unwrap(),
        "D:\\Analyst Data\\Projects\\Example\\run_01.wiff"
    );
    assert!(path_ending("run_01.wiff", ".wiff").is_none());
    assert!(path_ending("no path here", ".wiff").is_none());
}

#[test]
fn the_scrub_keeps_the_name_and_drops_the_identity() {
    let doc = r#"{"schema":"method/1","origin":{"format":"thermo-raw","source_path":"D:\\Lab\\Study_A\\s1.raw","acquired":"2026-01-02T03:04:05"},"sample":{"method_file":"C:\\Methods\\m.meth","id":"s1"},"operator":{"user":"someone","computer":"PC-EXAMPLE"},"fields":[{"key":"Path","value":"D:\\Lab","identity":true},{"key":"Other","value":"E:\\x\\y"},{"key":"Keep","value":"1"}],"raw":[{"text":"free text"}]}"#;
    let out = scrub(doc);
    for gone in [
        "Study_A",
        "PC-EXAMPLE",
        "someone",
        "C:\\\\Methods",
        "D:\\\\Lab",
        "E:\\\\x",
        "method_file",
    ] {
        assert!(!out.contains(gone), "{gone} in {out}");
    }
    for kept in [
        "\"source_path\":\"s1.raw\"",
        "\"acquired\":\"2026-01-02T03:04:05\"",
        "\"Keep\"",
    ] {
        assert!(out.contains(kept), "{kept} not in {out}");
    }
    assert_eq!(scrub("not json"), "not json");
}

#[cfg(feature = "agilent-d")]
#[test]
fn the_paths_of_the_free_texts_are_cut_to_their_name() {
    let doc = r#"{"origin":{"format":"agilent-d"},"operator":{"user":"jdoe","computer":"PC-EXAMPLE"},"raw":[{"section":"Run start","text":"jdoe started D:\\Lab\\Study_A\\s1.d by user\nshare \\\\PC-EXAMPLE\\data\\x.d\nkept C:x and a:\\"}],"log":[{"text":"jdoe saved E:\\Bench\\b.m"}]}"#;
    let out = scrub(doc);
    for gone in ["Study_A", "PC-EXAMPLE", "Lab", "jdoe", "Bench"] {
        assert!(!out.contains(gone), "{gone} in {out}");
    }
    for kept in ["s1.d by user", "x.d", "C:x", "saved b.m"] {
        assert!(out.contains(kept), "{kept} not in {out}");
    }
    assert_eq!(cut_paths("no path, 5:3 ratio"), "no path, 5:3 ratio");
}

#[test]
fn only_an_agilent_run_has_its_free_texts_cut() {
    let doc = r#"{"origin":{"format":"thermo-raw"},"raw":[{"text":"D:\\Lab\\a.meth"}]}"#;
    assert!(scrub(doc).contains("D:\\\\Lab"));
}
