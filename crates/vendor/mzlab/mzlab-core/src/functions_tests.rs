//! The corrections of a Waters function on invented files: the two directions, the way back, the noted automatic reading, the refusals.
use super::*;
use crate::idxread::Index;
use crate::scantable::tests_undeclared::fixture::Waters;
use std::io::{Cursor, Read as _, Seek as _, SeekFrom, Write};

/// A lock mass by the automatic rule (3 scans of function 2 for 60 survey scans).
const LOCKED: Waters = Waters {
    surveys: 60,
    every: 20,
    step: 0.013,
    energy: Some(6.0),
    reference: true,
    declared: false,
};
/// MSe: read as MS2.
const MSE: Waters = Waters {
    every: 1,
    energy: Some(30.0),
    reference: false,
    ..LOCKED
};

struct Mem(Cursor<Vec<u8>>);
impl ReadAt for Mem {
    fn read_at(&mut self, off: u64, buf: &mut [u8]) -> Result<()> {
        self.0.seek(SeekFrom::Start(off)).unwrap();
        self.0
            .read_exact(buf)
            .map_err(|_| Error::new("error.badIndex"))
    }
}
impl Write for Mem {
    fn write(&mut self, b: &[u8]) -> std::io::Result<usize> {
        self.0.write(b)
    }
    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}
impl std::io::Seek for Mem {
    fn seek(&mut self, p: SeekFrom) -> std::io::Result<u64> {
        self.0.seek(p)
    }
}

fn index(w: Waters) -> Vec<u8> {
    index_of(w.mzml())
}

fn index_of(mut data: Vec<u8>) -> Vec<u8> {
    let n = data.len() as u64;
    let p = crate::upload::prepare(&mut data, n, "w.mzML").unwrap();
    crate::mzidx::build_mzml_to_vec(&p.table, &data, 64 << 20)
        .unwrap()
        .0
}

fn corrected(idx: &[u8], text: &str) -> Result<Vec<u8>> {
    let mut m = Mem(Cursor::new(idx.to_vec()));
    let n = apply(&mut m, idx.len() as u64, &parse(text)?)?;
    let mut v = m.0.into_inner();
    v.truncate(n as usize);
    Ok(v)
}

fn open(idx: &[u8]) -> Index<Vec<u8>> {
    Index::open(idx.to_vec(), idx.len() as u64).unwrap()
}

fn locks(idx: &[u8]) -> usize {
    open(idx).scans.iter().filter(|s| s.is_lock()).count()
}

fn mode(idx: &[u8]) -> Option<(&'static str, &'static str)> {
    let i = open(idx);
    let (a, b): (Vec<&Scan>, Vec<&Scan>) = i.scans.iter().partition(|s| s.level == 1);
    crate::acquisition::of_file(&a, &b).0
}

#[test]
fn a_lock_mass_goes_back_to_the_spectra_of_the_sample() {
    let auto = index(LOCKED);
    let fixed = corrected(&auto, "2=ms2").unwrap();
    assert_eq!((locks(&auto), locks(&fixed)), (3, 0));
    assert_eq!(mode(&auto).unwrap().0, LOCK);
    assert_eq!(mode(&fixed).unwrap().0, "DIA");
}

#[test]
fn a_function_written_with_a_leading_zero_is_found() {
    let xml = String::from_utf8(LOCKED.mzml()).unwrap();
    let zero = xml.replace("function=2 ", "function=02 ");
    assert_ne!(zero, xml);
    let idx = index_of(zero.into_bytes());
    assert_eq!(locks(&idx), 3);
    for text in ["02=ms2", "2=ms2"] {
        assert_eq!(locks(&corrected(&idx, text).unwrap()), 0, "{text}");
    }
}

#[test]
fn an_ms2_function_becomes_the_lock_mass() {
    let auto = index(MSE);
    let fixed = corrected(&auto, "2=lock").unwrap();
    assert_eq!((locks(&auto), locks(&fixed)), (0, 60));
    assert_eq!(mode(&auto).unwrap().0, "DIA");
    assert_eq!(mode(&fixed).unwrap().0, LOCK);
}

/// The rows are the ones a build that read the function so would have written: the only other difference is the note.
#[test]
fn the_rows_are_those_of_the_same_reading_made_by_the_rule() {
    let i = open(&corrected(&index(LOCKED), "2=ms2").unwrap());
    let plain = open(&index(Waters {
        energy: None,
        ..LOCKED
    }));
    assert!(i
        .scans
        .iter()
        .zip(plain.scans.iter())
        .all(|(a, b)| a.kind == b.kind && a.native == b.native && a.rt == b.rt));
    let rows = |b: &[u8]| {
        Head::read(&mut b.to_vec(), b.len() as u64)
            .unwrap()
            .rows
            .unwrap()
    };
    let auto = index(MSE);
    let there = corrected(&auto, "2=lock").unwrap();
    assert!(String::from_utf8(rows(&there))
        .unwrap()
        .contains("scan=1\",\"LOCK\"]"));
    assert_eq!(rows(&corrected(&there, "").unwrap()), rows(&auto));
}

#[test]
fn no_correction_and_the_way_back_give_the_same_bytes() {
    for (w, text, same) in [(LOCKED, "2=ms2", "2=lock"), (MSE, "2=lock", "2=ms2")] {
        let auto = index(w);
        assert!(corrected(&auto, "").unwrap() == auto);
        assert!(
            corrected(&auto, same).unwrap() == auto,
            "a correction that says what the rule says is none"
        );
        let fixed = corrected(&auto, text).unwrap();
        assert!(corrected(&fixed, text).unwrap() == fixed);
        assert!(corrected(&fixed, "").unwrap() == auto);
        assert!(corrected(&fixed, same).unwrap() == auto);
    }
}

#[test]
fn the_automatic_reading_stays_beside_the_correction() {
    let auto = index(LOCKED);
    let i = open(&auto);
    assert!(corrections(&i.run).is_empty());
    assert_eq!(
        list_json(&list(&i.scans, &i.run)),
        r#"{"schema":"functions/1","functions":[{"function":"2","scans":3,"level":2,"auto":"lock","read":"lock","by_user":false}]}"#
    );
    let i = open(&corrected(&auto, "2=ms2").unwrap());
    assert_eq!(text(&corrections(&i.run)), "2=ms2");
    assert_eq!(
        list_json(&list(&i.scans, &i.run)),
        r#"{"schema":"functions/1","functions":[{"function":"2","scans":3,"level":2,"auto":"lock","read":"ms2","by_user":true}]}"#
    );
    // the peaks and what the meta says of the file are the same
    assert_eq!(i.run.get("hr1"), open(&auto).run.get("hr1"));
    assert_eq!(i.source, open(&auto).source);
}

#[test]
fn a_missing_function_the_survey_and_the_other_level_are_refused_and_nothing_is_written() {
    for text in ["3=lock", "1=lock", "1=ms1", "2=ms1"] {
        let e = corrected(&index(LOCKED), text).unwrap_err();
        assert_eq!(e.key, "err.function.unknown", "{text}");
    }
}

/// Six functions, five of them MS1: the first is the survey, function 6 the lock mass of the automatic rule.
#[test]
fn a_lock_mass_written_as_ms1_is_corrected_both_ways() {
    let auto = index_of(
        Waters {
            surveys: 300,
            ..LOCKED
        }
        .six_functions(),
    );
    let rows = |idx: &[u8]| -> Vec<(String, Reading, Reading)> {
        let i = open(idx);
        let all = list(&i.scans, &i.run);
        all.into_iter().map(|f| (f.id, f.auto, f.read)).collect()
    };
    let all = rows(&auto);
    assert_eq!(
        all.iter().map(|f| f.0.as_str()).collect::<Vec<_>>(),
        ["2", "3", "4", "5", "6"]
    );
    assert_eq!(all[4], ("6".into(), Reading::Lock, Reading::Lock));
    assert_eq!(all[1], ("3".into(), Reading::Ms1, Reading::Ms1));
    assert_eq!(locks(&auto), 15);
    let fixed = corrected(&auto, "6=ms1").unwrap();
    assert_eq!(locks(&fixed), 0);
    assert_eq!(rows(&fixed)[4], ("6".into(), Reading::Lock, Reading::Ms1));
    assert_eq!(text(&corrections(&open(&fixed).run)), "6=ms1");
    let other = corrected(&auto, "3=lock").unwrap();
    assert_eq!(locks(&other), 315);
    for idx in [fixed, other] {
        assert!(corrected(&idx, "").unwrap() == auto, "the way back");
    }
    assert!(corrected(&auto, "6=lock,3=ms1").unwrap() == auto);
    for bad in ["6=ms2", "1=lock", "2=ms1"] {
        assert_eq!(
            corrected(&auto, bad).unwrap_err().key,
            "err.function.unknown",
            "{bad}"
        );
    }
}

/// A row that has later columns keeps their places; a name with brackets and quotes does not confuse the walk.
#[test]
fn later_columns_keep_their_place() {
    let row = |tail: &str| {
        format!(
            r#"[[0,9,2,0.1,1,5,null,6,"a ],[ \" b",false,null,[1,2],"cid",null,"?",null,null,[{{"ref":"x,y"}}],null,"function=2 process=0 scan=1"{tail}]]"#
        )
    };
    let set = |tail: &str, lock| {
        let read = if lock { Reading::Lock } else { Reading::Ms2 };
        String::from_utf8(rows_with(row(tail).as_bytes(), &[("2".into(), read)]).unwrap()).unwrap()
    };
    assert_eq!(set("", true), row(",\"LOCK\""));
    assert_eq!(set(",\"LOCK\"", false), row(""));
    assert_eq!(
        set(",null,[1.5,\"ms\"],3.0", true),
        row(",\"LOCK\",[1.5,\"ms\"],3.0")
    );
    assert_eq!(set(",\"LOCK\",null,3.0", false), row(",null,null,3.0"));
}

#[test]
fn the_text_of_a_correction() {
    let t = |s: &str| parse(s).map(|c| text(&c));
    assert_eq!(t("2=lock, 03=ms2").unwrap(), "2=lock,3=ms2");
    assert_eq!(
        t("a, b=1.raw:2=lock,3=ms2").unwrap(),
        "a, b=1.raw:2=lock,3=ms2"
    );
    assert_eq!(t("6=ms1").unwrap(), "6=ms1");
    assert_eq!(t("").unwrap(), "");
    for bad in [
        "2",
        "2=dia",
        "x=lock",
        "0=lock",
        ":2=lock",
        "2=lock,2=ms2",
        "2=ms1,2=ms2",
        "2=lock,3",
    ] {
        assert_eq!(t(bad).unwrap_err().key, "err.function.form", "{bad}");
    }
    let all = parse("a.raw:2=ms2,2=lock,3=lock,b.raw:3=ms2").unwrap();
    assert_eq!(text(&for_file(&all, "a.raw")), "2=ms2,3=lock");
    assert_eq!(text(&for_file(&all, "c.raw")), "2=lock,3=lock");
}
