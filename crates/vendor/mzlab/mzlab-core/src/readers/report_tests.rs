use super::*;

fn note(key: &str, place: &str) -> Value {
    Value::Obj(vec![("key".into(), s(key)), ("place".into(), s(place))])
}

#[test]
fn a_whole_read_is_complete_and_says_read_everywhere() {
    let r = build(&Losses::complete(40), &[], None);
    assert_eq!(r.get("schema").unwrap().str(), Some("read-report/1"));
    assert_eq!(r.get("read_percent").unwrap().f64(), Some(100.0));
    assert_eq!(r.get("complete").unwrap().bool(), Some(true));
    assert!(r.get("version").unwrap().is_null());
    assert_eq!(r.get("parts").unwrap().arr().len(), 1);
}

#[test]
fn a_lost_scan_and_an_undecoded_part_are_two_parts_and_a_percent() {
    let l = Losses::of(40, 39, "warn.file.truncated");
    let notes = [note("meta.notDecoded", "Scan trailer: records not found")];
    let r = build(&l, &notes, None);
    assert_eq!(r.get("read_percent").unwrap().f64(), Some(97.5));
    assert_eq!(r.get("complete").unwrap().bool(), Some(false));
    let parts = r.get("parts").unwrap().arr();
    let state = |i: usize| parts[i].get("state").unwrap().str().unwrap().to_string();
    assert_eq!(
        (state(0), state(1)),
        (SKIPPED.to_string(), NOT_DECODED.to_string())
    );
    assert_eq!(
        parts[0].get("key").unwrap().str(),
        Some("warn.file.truncated")
    );
    assert_eq!(
        r.get("losses").unwrap().get("read").unwrap().f64(),
        Some(39.0)
    );
}

#[test]
fn a_version_that_was_not_checked_is_an_assumed_part() {
    let v = Version {
        format: "thermo-raw",
        mark: "version",
        found: "70",
        read_as: "66",
        verified: false,
        head: "",
    };
    let r = build(&Losses::complete(3), &[], Some(v));
    assert_eq!(r.get("complete").unwrap().bool(), Some(false));
    assert_eq!(
        r.get("version").unwrap().get("read_as").unwrap().str(),
        Some("66")
    );
    let last = r.get("parts").unwrap().arr().last().unwrap();
    assert_eq!(last.get("state").unwrap().str(), Some(ASSUMED));
    let checked = Version {
        verified: true,
        ..v
    };
    assert_eq!(
        build(&Losses::complete(3), &[], Some(checked))
            .get("complete")
            .unwrap()
            .bool(),
        Some(true)
    );
}

#[test]
fn the_version_of_the_notes_is_one_part_and_not_two() {
    let guess = |mark, found: &str| crate::version_guess::Guess {
        format: "bruker-tdf",
        mark,
        found: found.into(),
        read_as: "3.8".into(),
        place: "a sentence".into(),
        head: String::new(),
    };
    let doc = |g: &[crate::version_guess::Guess]| -> Vec<Value> {
        let text = |g: &crate::version_guess::Guess| g.note().unwrap().json();
        g.iter()
            .map(|g| crate::json::parse(text(g).as_bytes()).unwrap())
            .collect()
    };
    assert_eq!(version_in(&doc(&[])), None);
    let notes = doc(&[guess("schema", "9.0"), guess("compression", "7")]);
    let v = version_in(&notes).unwrap();
    assert_eq!((v.mark, v.found, v.verified), ("schema", "9.0", false));
    let r = build(&Losses::complete(3), &notes, Some(v));
    let parts = r.get("parts").unwrap().arr();
    assert_eq!(parts.len(), 2);
    assert_eq!(parts[1].get("part").unwrap().str(), Some("version"));
}

#[test]
fn damaged_chromatograms_and_an_empty_file_are_counted() {
    let l = Losses::complete(10).with_damaged(0, 2);
    let r = build(&l, &[], None);
    assert!(r
        .get("parts")
        .unwrap()
        .arr()
        .iter()
        .any(|p| p.get("part").unwrap().str() == Some("chromatograms")));
    assert_eq!(read_percent(&Losses::complete(0)), 100.0);
    assert_eq!(
        build(
            &Losses::complete(5),
            &[Value::Null, note("meta.truncated", "cut")],
            None
        )
        .get("parts")
        .unwrap()
        .arr()
        .len(),
        2
    );
}

#[test]
fn an_archive_with_a_damaged_member_is_partial_even_when_every_scan_is_read() {
    let l = Losses::complete(4).with_members(1, "warn.file.checksum");
    assert!(l.partial() && l.lost() == 0);
    let r = build(&l, &[], None);
    assert_eq!(r.get("complete").unwrap().bool(), Some(false));
    let parts = r.get("parts").unwrap().arr();
    assert_eq!(parts[0].get("state").unwrap().str(), Some(READ));
    assert_eq!(
        parts[1].get("detail").unwrap().str(),
        Some("parts of the archive missing or damaged: 1")
    );
    assert_eq!(l.note().get("members").unwrap().f64(), Some(1.0));
    let line = l.report(std::path::Path::new("a.mzpeak")).unwrap();
    assert!(line.starts_with("warn.file.checksum: a.mzpeak: 4 of 4 spectra read, parts of"));
    assert_eq!(Losses::complete(4).with_members(0, ""), Losses::complete(4));
}

#[test]
fn a_lost_detector_makes_the_read_partial_and_leaves_the_scans_whole() {
    let l = Losses::complete(40).with_detectors(2);
    assert_eq!(
        (l.lost(), l.shown(), l.cause),
        (0, 2, "warn.raw.detectorLost")
    );
    let r = build(&l, &[], None);
    assert_eq!(r.get("read_percent").unwrap().f64(), Some(100.0));
    assert_eq!(r.get("complete").unwrap().bool(), Some(false));
    let part = &r.get("parts").unwrap().arr()[1];
    assert_eq!(
        part.get("detail").unwrap().str(),
        Some("detectors not read: 2")
    );
    assert_eq!(part.get("state").unwrap().str(), Some(SKIPPED));
    let line = l.report(std::path::Path::new("a.raw")).unwrap();
    assert!(line.ends_with("40 of 40 spectra read, detectors not read: 2"));
    // a cut that also took scans keeps its own cause and count
    let cut = Losses::of(40, 39, "warn.file.truncated").with_detectors(1);
    assert_eq!((cut.cause, cut.shown()), ("warn.file.truncated", 1));
    assert_eq!(Losses::complete(5).with_detectors(0), Losses::complete(5));
}

#[test]
fn scans_with_a_damaged_header_are_read_but_the_read_is_partial_and_says_so() {
    let l = Losses::complete(40).with_headers(3);
    assert!(l.partial());
    assert_eq!((l.lost(), l.cause), (0, "warn.raw.headerDamaged"));
    let r = build(&l, &[], None);
    // every scan is read: 100 %, but not complete, and the spectra part stays "read"
    assert_eq!(r.get("read_percent").unwrap().f64(), Some(100.0));
    assert_eq!(r.get("complete").unwrap().bool(), Some(false));
    let parts = r.get("parts").unwrap().arr();
    let st = |i: usize| parts[i].get("state").unwrap().str().unwrap().to_string();
    assert_eq!((st(0), st(1)), (READ.to_string(), NOT_DECODED.to_string()));
    assert_eq!(
        parts[1].get("detail").unwrap().str(),
        Some("damaged headers: 3 scans")
    );
    assert_eq!(l.note().get("headers").unwrap().f64(), Some(3.0));
    let line = l.report(std::path::Path::new("a.raw")).unwrap();
    assert!(line
        .starts_with("warn.raw.headerDamaged: a.raw: 40 of 40 spectra read, damaged headers: 3"));
    // a read that already misses scans keeps its own cause
    let cut = Losses::of(40, 39, "warn.file.truncated").with_headers(2);
    assert_eq!(cut.cause, "warn.file.truncated");
    // none damaged changes nothing
    assert_eq!(Losses::complete(5).with_headers(0), Losses::complete(5));
}

/// A recalibration that cannot be used is a part of its own: every spectrum is read, and the m/z are said to be of the acquisition.
#[test]
fn a_recalibration_not_used_is_an_assumed_calibration() {
    let l = Losses::complete(8).with_lost_recalibration(true);
    let r = build(&l, &[], None);
    assert_eq!(r.get("complete").unwrap().bool(), Some(false));
    let parts = r.get("parts").unwrap().arr();
    let said = |k: &str| parts[1].get(k).unwrap().str().unwrap().to_string();
    assert_eq!(parts.len(), 2);
    assert_eq!(
        (said("part"), said("state"), said("key")),
        (
            "m/z calibration".into(),
            "assumed".into(),
            "warn.bruker.recalibration".into()
        )
    );
    let line = l.report(std::path::Path::new("a.d")).unwrap();
    assert_eq!(
        line,
        "warn.bruker.recalibration: a.d: 8 of 8 spectra read, m/z of the acquisition calibration"
    );
    let l = Losses::complete(8).with_other_mz(crate::readers::AGILENT_MASS_CAL);
    let r = build(&l, &[], None);
    let part = &r.get("parts").unwrap().arr()[1];
    assert_eq!(part.get("state").unwrap().str(), Some("assumed"));
    assert_eq!(part.get("key").unwrap().str(), Some("warn.agilent.massCal"));
}

#[test]
fn a_file_without_times_is_complete_and_one_part_says_so() {
    let r = build(&Losses::complete(40).with_no_times(true), &[], None);
    assert_eq!(r.get("complete").unwrap().bool(), Some(true));
    let keys: Vec<_> = r
        .get("parts")
        .unwrap()
        .arr()
        .iter()
        .filter_map(|p| p.get("key")?.str())
        .collect();
    assert_eq!(keys, ["", "warn.file.noTimes"]);
}
