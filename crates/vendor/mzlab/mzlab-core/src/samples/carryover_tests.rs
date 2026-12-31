//! Carry-over on the synthetic sequence of `tests/data/carryover/` (sample, blank, blank, sample, wash; invented areas).

use super::carryover::{carryover, route, CSV_HEAD};
use super::from_json;

const DATA: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../tests/data/carryover/");

fn read(name: &str) -> String {
    std::fs::read_to_string(format!("{DATA}{name}"))
        .unwrap()
        .replace("\r\n", "\n") // a Windows checkout writes CRLF
}

#[test]
fn blanks_follow_the_injection_order_and_count_their_position() {
    let s = from_json(read("samples.json").as_bytes()).unwrap();
    let r = carryover(&s, &read("areas.csv"), None).unwrap();
    assert_eq!(r.order_source, "injection_order");
    assert_eq!(r.ids, ["ionA", "ionB"]);
    let a: Vec<_> = r.rows.iter().filter(|x| x.id == "ionA").collect();
    assert_eq!(a.len(), 3);
    assert_eq!(
        (a[0].blank.as_str(), a[0].position, a[0].previous.as_deref()),
        ("B1.mzML", 1, Some("S1.mzML"))
    );
    assert_eq!(
        (a[1].blank.as_str(), a[1].position, a[1].previous.as_deref()),
        ("B2.mzML", 2, Some("S1.mzML"))
    );
    assert_eq!(
        (a[2].blank.as_str(), a[2].position, a[2].previous.as_deref()),
        ("W1.mzML", 1, Some("S2.mzML"))
    );
    assert_eq!(
        a.iter().map(|x| x.percent).collect::<Vec<_>>(),
        [Some(1.5), Some(0.2), Some(1.0)]
    );
    assert_eq!(a[1].blk.as_ref().unwrap().state, "forced");
    assert_eq!(a[2].blank_kind.as_deref(), Some("wash"));
}

#[test]
fn a_previous_sample_without_a_peak_gives_its_state_not_a_number() {
    let s = from_json(read("samples.json").as_bytes()).unwrap();
    let r = carryover(&s, &read("areas.csv"), None).unwrap();
    let b: Vec<_> = r.rows.iter().filter(|x| x.id == "ionB").collect();
    assert_eq!(b[0].percent, None);
    assert_eq!(b[0].reason, "previous_absent");
    assert_eq!(b[0].prev.as_ref().unwrap().state, "absent");
    assert_eq!((b[2].percent, b[2].reason), (None, "blank_absent"));
}

#[test]
fn the_threshold_is_off_by_default_and_flags_when_set() {
    let s = from_json(read("samples.json").as_bytes()).unwrap();
    let off = carryover(&s, &read("areas.csv"), None).unwrap();
    assert!(!off.json().contains("\"flag\""));
    assert!(off.csv().starts_with(CSV_HEAD));
    let on = carryover(&s, &read("areas.csv"), Some(1.0)).unwrap();
    let flags: Vec<_> = on.rows.iter().map(|r| on.flag(r)).collect();
    assert_eq!(
        flags,
        [
            Some(true),
            Some(false),
            Some(true),
            Some(false),
            Some(false),
            Some(false)
        ]
    );
}

#[test]
fn the_route_answers_the_json_of_the_report() {
    let body = format!(
        "{{\"samples\":{},\"table\":{:?},\"threshold_pct\":null}}",
        read("samples.json"),
        read("areas.csv")
    );
    if std::env::var_os("MZLAB_UPDATE_CARRYOVER").is_some() {
        std::fs::write(format!("{DATA}carryover.json"), route(&body).unwrap()).unwrap();
    }
    let want = read("carryover.json");
    assert_eq!(route(&body).unwrap(), want);
    assert_eq!(super::route_all("carryover", &body).unwrap(), want);
    let csv = route(&body.replace("\"threshold_pct\":null", "\"format\":\"csv\"")).unwrap();
    assert!(csv.starts_with(CSV_HEAD) && csv.lines().count() == 7);
}

#[test]
fn without_a_known_order_no_blank_has_an_injection_before_it() {
    let mut s = from_json(read("samples.json").as_bytes()).unwrap();
    let t = "channel,sample,label,area,file\nXIC 1,S2,p,100,S2.raw\nXIC 1,W1,p,5,W1.raw\nXIC 1,sum,,105,\n";
    let r = carryover(&s, t, None).unwrap();
    assert_eq!(r.ids, ["XIC 1 / p"]);
    let w = r.rows.iter().find(|x| x.blank == "W1.mzML").unwrap();
    assert_eq!(
        (w.previous.as_deref(), w.percent),
        (Some("S2.mzML"), Some(5.0))
    );
    // nobody gave a place (0), or two files have the same one: the order of the document is not the one of the run
    for place in [0, 1] {
        s.iter_mut().for_each(|x| x.order = place);
        let r = carryover(&s, t, None).unwrap();
        assert_eq!(r.order_source, "unknown");
        assert!(r.rows.iter().all(|x| x.previous.is_none()
            && x.percent.is_none()
            && x.position == 0
            && x.reason == "order_unknown"));
    }
}

#[test]
fn a_table_without_areas_or_a_bad_threshold_is_refused() {
    let s = from_json(read("samples.json").as_bytes()).unwrap();
    assert_eq!(
        carryover(&s, "file,id\nS1,a\n", None).unwrap_err().key,
        "err.carryover.table"
    );
    let body = format!(
        "{{\"samples\":{},\"table\":\"file,id,area\\n\",\"threshold_pct\":-1}}",
        read("samples.json")
    );
    assert_eq!(route(&body).unwrap_err().key, "err.carryover.param");
}

#[test]
fn exact_paths_win_and_absent_peaks_cannot_be_denominators() {
    let source = read("samples.json")
        .replace("S1.mzML", "a/X.mzML")
        .replace("B1.mzML", "b/X.mzML");
    let samples = from_json(source.as_bytes()).unwrap();
    let data = "file,id,area,origin\nb/X.mzML,i,5,manual\na/X.mzML,i,100,manual\n";
    let report = carryover(&samples, data, None).unwrap();
    assert_eq!(report.rows[0].percent, Some(5.0));
    let missing = data.replace("100,manual", "100,no_peak");
    let report = carryover(&samples, &missing, None).unwrap();
    assert_eq!(report.rows[0].reason, "previous_absent");
    let report = carryover(&samples, "file,id,area\nX.mzML,i,5\n", None).unwrap();
    assert!(report.rows.iter().all(|r| r.percent.is_none()));
}

#[test]
fn same_label_in_different_panels_keeps_two_traces() {
    let s = from_json(read("samples.json").as_bytes()).unwrap();
    let csv = "file,panel,label,area\nf,UV,A,1\nf,MS,A,2\n";
    let report = carryover(&s, csv, None).unwrap();
    assert_eq!(report.ids, ["UV / A", "MS / A"]);
    assert_eq!(report.duplicates, 0);
}

#[test]
fn sub_samples_in_one_file_have_distinct_areas() {
    let mut a = super::Sample::new("run.wiff", "", 1);
    a.sub = "first".into();
    let mut b = a.clone();
    b.order = 2;
    b.sub = "wash".into();
    b.kind = "blank".into();
    let samples = [a, b];
    assert!(carryover(
        &samples,
        "file,id,area\nrun.wiff,x,5\nrun.wiff,x,100\n",
        None
    )
    .is_err());
    for table in [
        "file,id,area,sub_sample\nrun.wiff,x,5,wash\nrun.wiff,x,100,first\n",
        "file,id,area\nrun.wiff@wash,x,5\nrun.wiff@first,x,100\n",
    ] {
        let report = carryover(&samples, table, None).unwrap();
        assert_eq!(report.duplicates, 0);
        assert!(report.unmatched.is_empty());
        let row = &report.rows[0];
        assert_eq!(row.previous.as_deref(), Some("run.wiff@first"));
        assert_eq!(row.blank, "run.wiff@wash");
        assert_eq!(row.percent, Some(5.0));
    }
}

#[test]
fn repeated_windows_match_by_bounds_not_row_order() {
    let s = from_json(read("samples.json").as_bytes()).unwrap();
    let table = "file,channel,label,area,start_min,end_min\nS1,A,,100,1,2\nS1,A,,200,3,4\nB1,A,,20,3.0,4.0\nB1,A,,5,1,2\n";
    let r = carryover(&s, table, None).unwrap();
    assert_eq!(r.duplicates, 0);
    assert_eq!(r.ids, ["A [1-2 min]", "A [3-4 min]"]);
    let ratios: Vec<_> = r
        .rows
        .iter()
        .filter(|x| x.blank == "B1.mzML")
        .map(|x| x.percent)
        .collect();
    assert_eq!(ratios, [Some(5.0), Some(10.0)]);
    for invalid in [table.replace("3,4", "1,2"), table.replace("3,4", ",")] {
        assert_eq!(
            carryover(&s, &invalid, None).unwrap_err().key,
            "err.carryover.table"
        );
    }
}

#[test]
fn shortcut_collision_across_paths_requires_a_sub_sample_column() {
    let mut loaded = super::Sample::new("a/run.wiff", "", 1);
    loaded.sub = "A".into();
    let mut blank = super::Sample::new("b/run@A.mzML", "", 2);
    blank.kind = "blank".into();
    let samples = [loaded, blank];
    let ambiguous = "file,id,area\nRUN@A,x,100\nb/run@A.mzML,x,5\n";
    assert!(carryover(&samples, ambiguous, None).is_err());
    let explicit = "file,sub_sample,id,area\na/run.wiff,A,x,100\nb/run@A.mzML,,x,5\n";
    let report = carryover(&samples, explicit, None).unwrap();
    assert_eq!(report.rows[0].percent, Some(5.0));
}

#[test]
fn preserve_quoted_identity_and_compare_before_rounding() {
    let loaded = super::Sample::new(" S", "", 1);
    let mut blank = super::Sample::new("S", "", 2);
    blank.kind = "blank".into();
    let table = "file,id,area\n\" S\",x,1000\nS,x,9.96\n";
    let report = carryover(&[loaded, blank], table, Some(1.0)).unwrap();
    let row = &report.rows[0];
    assert!((row.percent.unwrap() - 0.996).abs() < 1e-12);
    assert_eq!(report.flag(row), Some(false));
}

#[test]
fn sum_is_a_sample_when_window_bounds_are_present() {
    let loaded = super::Sample::new("sum.mzML", "", 1);
    let mut blank = super::Sample::new("B", "", 2);
    blank.kind = "blank".into();
    let table = "sample,channel,area,start_min,end_min\nsum,x,100,1,2\nB,x,5,1,2\nsum,x,105,,\n";
    let report = carryover(&[loaded, blank], table, None).unwrap();
    assert_eq!(report.rows.len(), 1);
    assert_eq!(report.rows[0].percent, Some(5.0));
}

#[test]
fn exact_decimal_threshold_is_inclusive() {
    let loaded = super::Sample::new("A", "", 1);
    let mut blank = super::Sample::new("B", "", 2);
    blank.kind = "blank".into();
    let samples = [loaded, blank];
    for (prev, area, threshold, expected) in [
        ("10000", "7", 0.07, true),
        ("29", "0.29", 1.0, true),
        ("29", "0.289999999999", 1.0, false),
        ("29", "0", 1e-20, false),
    ] {
        let table = format!("file,id,area\nA,x,{prev}\nB,x,{area}\n");
        let report = carryover(&samples, &table, Some(threshold)).unwrap();
        assert_eq!(report.flag(&report.rows[0]), Some(expected), "{table}");
    }
}

#[test]
fn rows_without_a_file_or_an_ion_are_counted_not_dropped_silently() {
    let s = from_json(read("samples.json").as_bytes()).unwrap();
    let text = read("areas.csv");
    assert_eq!(carryover(&s, &text, None).unwrap().skipped, 0);
    // two rows with an empty file column and one with an empty ion column
    let head = text.lines().next().unwrap().to_string();
    let cols = head.split(',').count();
    let blank = |file: &str, id: &str| {
        let mut f = vec![String::new(); cols];
        for (i, h) in head.split(',').enumerate() {
            match h.trim() {
                "file" | "sample" => f[i] = file.to_string(),
                "id" => f[i] = id.to_string(),
                "area" => f[i] = "10".to_string(),
                _ => {}
            }
        }
        f.join(",")
    };
    let more = format!(
        "{text}\n{}\n{}\n{}\n",
        blank("", "ionA"),
        blank("", "ionB"),
        blank("S1.mzML", "")
    );
    let r = carryover(&s, &more, None).unwrap();
    assert_eq!(r.skipped, 3);
    assert!(r.json().ends_with("\"skipped\":3}\n"));
}

/// Our own CSV puts a `'` before a name that starts like a formula: the injection is still found.
#[test]
fn a_name_that_starts_like_a_formula_is_found_in_the_table() {
    let doc = read("samples.json").replace("S1.mzML", "-S1.mzML");
    let s = from_json(doc.as_bytes()).unwrap();
    let plain = read("areas.csv").replace("S1.mzML", "-S1.mzML");
    let guarded = plain.replace("-S1.mzML", "'-S1.mzML");
    let (a, b) = (
        carryover(&s, &plain, None).unwrap(),
        carryover(&s, &guarded, None).unwrap(),
    );
    assert!(b.unmatched.is_empty(), "{:?}", b.unmatched);
    assert_eq!(a.csv(), b.csv());
    assert_eq!(b.rows[0].previous.as_deref(), Some("-S1.mzML"));
}

/// A spreadsheet of many countries saves `;` between the cells and a comma in the areas.
#[test]
fn areas_with_a_decimal_comma_are_read() {
    let s = from_json(read("samples.json").as_bytes()).unwrap();
    let plain = read("areas.csv").replacen("3000", "3000.5", 1);
    assert!(plain.contains("3000.5"));
    let saved = plain.replace(',', ";").replace("3000.5", "3000,5");
    assert_eq!(
        carryover(&s, &plain, None).unwrap().csv(),
        carryover(&s, &saved, None).unwrap().csv()
    );
}
