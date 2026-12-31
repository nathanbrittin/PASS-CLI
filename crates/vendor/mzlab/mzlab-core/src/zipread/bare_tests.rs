//! `bare.rs` on lists of invented names.
use super::*;

fn mended(names: &[&str], archive: &str) -> Vec<String> {
    let mut v: Vec<Entry> = names
        .iter()
        .map(|n| Entry {
            name: n.to_string(),
            ..Entry::default()
        })
        .collect();
    mend(&mut v, archive);
    v.into_iter().map(|e| e.name).collect()
}

#[test]
fn the_content_of_a_folder_takes_the_name_of_the_archive() {
    let agilent = ["AcqData/MSScan.bin", "AcqData/m.m/a.xml", "desktop.ini"];
    for archive in ["S1.d.zip", "S1.ZIP", "/data/S1.zip", "C:\\data\\S1.d.zip"] {
        assert_eq!(
            mended(&agilent, archive),
            [
                "S1.d/AcqData/MSScan.bin",
                "S1.d/AcqData/m.m/a.xml",
                "S1.d/desktop.ini"
            ],
            "{archive}"
        );
    }
    assert_eq!(
        mended(&["_FUNC001.DAT", "_HEADER.TXT"], "S1.raw.zip"),
        ["S1.raw/_FUNC001.DAT", "S1.raw/_HEADER.TXT"]
    );
    assert_eq!(mended(&["_func001.dat"], ""), ["run.raw/_func001.dat"]);
}

#[test]
fn a_folder_without_its_suffix_gets_it() {
    assert_eq!(
        mended(
            &[
                "x/A/AcqData/MSTS.xml",
                "x/B/_FUNC012.DAT",
                "x/B/_FUNCTNS.INF",
                "x/note.txt"
            ],
            "set.zip"
        ),
        [
            "x/A.d/AcqData/MSTS.xml",
            "x/B.raw/_FUNC012.DAT",
            "x/B.raw/_FUNCTNS.INF",
            "x/note.txt"
        ]
    );
}

#[test]
fn whole_folders_and_other_files_keep_their_names() {
    let v = [
        "S1.D/AcqData/MSScan.bin",
        "W.raw/_FUNC001.DAT",
        "run.mzML",
        "_FUNCTNS.INF",
        "__MACOSX/AcqData/._a",
        "_FUNCx.DAT",
    ];
    assert_eq!(mended(&v, "set.zip"), v);
}
