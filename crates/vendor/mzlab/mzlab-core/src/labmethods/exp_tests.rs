use super::*;
use crate::labmethods::{document, is_kept, method_json, Lab};

const HEAD: &str = "GENERAL INFORMATION\r\nExperimentDuration,12\r\nNumberOfFunctions,";

fn function(n: usize, kind: &str, lines: &str) -> String {
    format!("FUNCTION {n}\r\n\r\nFunctionType,{kind}\r\nFunctionPolarity,Positive\r\nFunctionStartMass,50\r\nFunctionEndMass,600\r\nFunctionOnOffState,1\r\n{lines}\r\n")
}

fn file(functions: &[String]) -> String {
    format!("{HEAD}{}\r\n\r\n{}", functions.len(), functions.concat())
}

const TWO: &str = "UseTunePageCE,0\r\nNoOfChannels,2\r\nMass(amu)_1,301.2000\r\nMass2(amu)_1,111.1000\r\n AutoDwell_1,0\r\nDwell(s)_1,0.0250\r\nCollisionEnergy(V)_1,18.0000\r\nCompoundName_1,Alfa, first\r\nMass(amu)_2,255.3000\r\nMass2(amu)_2,137.6000\r\nDwell(s)_2,0.1000\r\nCollisionEnergy(V)_2,22.0000\r\nCompoundName_2,";

fn parsed(t: &str) -> Method {
    read("x.EXP", t.as_bytes()).unwrap()
}

fn transitions(m: &Method, i: usize) -> &[Transition] {
    match &m.experiments[i].kind {
        Kind::Mrm(t) => t,
        k => panic!("{k:?}"),
    }
}

#[test]
fn an_mrm_method_gives_its_channels_the_polarities_and_the_run_time() {
    let neg = function(2, "MRM", TWO).replace("Positive", "Negative");
    let m = parsed(&file(&[function(1, "MRM", TWO), neg]));
    let t = transitions(&m, 0);
    assert_eq!(
        (t[0].q1, t[0].q3, t[0].dwell, t[0].ce),
        (301.2, 111.1, 25.0, Some(18.0))
    );
    assert_eq!(t[0].name, "Alfa, first");
    assert_eq!((t.len(), t[1].dwell), (2, 100.0));
    assert_eq!(m.polarity, ["negative", "positive"]);
    assert_eq!(m.lc.unwrap().run_time, Some(12.0));
    assert_eq!(m.maker, "Waters");
}

#[test]
fn the_energy_of_the_tune_page_is_absent() {
    let m = parsed(&file(&[function(
        1,
        "MRM",
        &TWO.replace("UseTunePageCE,0", "UseTunePageCE,1"),
    )]));
    assert_eq!(transitions(&m, 0)[0].ce, None);
}

#[test]
fn a_scan_has_its_range_and_only_a_product_scan_an_energy_and_a_precursor() {
    let set = "SetMass,402.5\r\nCollisionEnergy,24\r\nUseTunePageCE,0";
    let m = parsed(&file(&[
        function(1, "MS1 Scan", set),
        function(2, "Daughter Scan", set),
        function(3, "Tof MSMS", "TOFSetMass,152\r\nTOFCollisionEnergy,30\r\nTOFUseTunePageCollisionEnergy,0\r\nUseSampleListSetMass,1"),
        function(4, "Daughter Scan", &format!("{set}\r\nUseCERamp,1")),
    ]));
    let got: Vec<_> = m
        .experiments
        .iter()
        .map(|e| match &e.kind {
            Kind::Scan {
                range,
                ce,
                precursor,
                ..
            } => (range.unwrap(), ce.clone(), *precursor),
            k => panic!("{k:?}"),
        })
        .collect();
    let r = [50.0, 600.0];
    assert_eq!(got[0], (r, vec![], None));
    assert_eq!(got[1], (r, vec![24.0], Some(402.5)));
    assert_eq!(
        got[2],
        (r, vec![30.0], None),
        "the mass comes from the sample list"
    );
    assert_eq!(got[3], (r, vec![], Some(402.5)), "a ramp is not one energy");
}

#[test]
fn a_function_switched_off_is_left_out() {
    let off = function(1, "MS1 Scan", "").replace("OnOffState,1", "OnOffState,0");
    let m = parsed(&file(&[off, function(2, "MRM", TWO)]));
    assert_eq!(m.experiments.len(), 1);
    assert_eq!(m.experiments[0].index, 1);
}

#[test]
fn a_cut_or_foreign_file_is_refused_with_the_reason() {
    let whole = file(&[function(1, "MRM", TWO), function(2, "MRM", TWO)]);
    let why = |t: &str| Lab::read("x.exp", t.as_bytes().to_vec()).res.unwrap_err();
    assert_eq!(
        why(&whole[..whole.find("FUNCTION 2").unwrap()]),
        "1 of 2 functions"
    );
    assert_eq!(
        why(&whole[..whole.rfind("Mass(amu)_2").unwrap()]),
        "function 2: 1 of 2 channels"
    );
    assert_eq!(
        why(&whole[..whole.rfind("Mass2(amu)_2").unwrap()]),
        "function 2: channel 2 has no product mass"
    );
    assert_eq!(why("Symbol table\r\n"), "not a MassLynx method");
    assert_eq!(why(""), "not a MassLynx method");
}

#[test]
fn a_code_page_name_and_a_byte_order_mark_are_read() {
    let mut b = b"\xEF\xBB\xBF".to_vec();
    b.extend(file(&[function(1, "MRM", TWO)]).into_bytes());
    assert!(read("x.EXP", &b).is_ok());
    let t = file(&[function(1, "MRM", &TWO.replace("Alfa", "B\u{1}ta"))]);
    let b: Vec<u8> = t.bytes().map(|c| if c == 1 { 0xE9 } else { c }).collect();
    assert_eq!(
        transitions(&read("x.EXP", &b).unwrap(), 0)[0].name,
        "B\u{e9}ta, first"
    );
}

/// The rows against a run: the same transitions agree, no diode-array row is invented, a Waters instrument agrees; the document says where it comes from.
#[test]
fn it_is_checked_like_the_other_methods() {
    let lab = Lab::read("run.EXP", file(&[function(1, "MRM", TWO)]).into_bytes());
    let data = r#"{"file":"run.mzML","kind":"mrm","rt_max":11.9,"pda":false,"polarity":"positive","instrument":"Xevo TQ-S","transitions":[{"q1":301.2,"q3":111.1,"ce":18,"dwell":0.025},{"q1":255.3,"q3":137.6,"ce":22,"dwell":0.1}]}"#;
    let j = method_json(data, std::slice::from_ref(&lab), "run.mzML").unwrap();
    assert!(!j.contains(r#""status":"diff""#), "{j}");
    assert!(!j.contains("chk.pda"), "{j}");
    assert!(
        j.contains(r#""method":"Waters","data":"Xevo TQ-S","status":"ok""#),
        "{j}"
    );
    let sciex = method_json(
        &data.replace("Xevo TQ-S", "3200 QTRAP"),
        std::slice::from_ref(&lab),
        "run.mzML",
    )
    .unwrap();
    assert!(
        sciex.contains(r#""data":"3200 QTRAP","status":"diff""#),
        "{sciex}"
    );
    let doc = document(data, &[lab], "run.mzML").unwrap();
    assert!(
        doc.contains(r#""format":"waters-exp""#) && doc.contains(r#""duration_min":12"#),
        "{doc}"
    );
}

/// A SIR function against a run of single ions: matched by the m/z alone, named «Ion», never a transition to an invented fragment.
#[test]
fn single_ions_are_matched_without_a_fragment() {
    let sir = "NoOfChannels,2\r\nMass(amu)_1,222.2000\r\nDwell(s)_1,0.0500\r\nMass(amu)_2,333.3000\r\nDwell(s)_2,0.0500";
    let lab = Lab::read("s.EXP", file(&[function(1, "SIR", sir)]).into_bytes());
    let data = r#"{"file":"s.mzML","kind":"mrm","transitions":[{"q1":222.2,"q3":null,"ce":null,"dwell":0.05},{"q1":444.4,"q3":null,"ce":null,"dwell":null}]}"#;
    let j = method_json(data, std::slice::from_ref(&lab), "s.mzML").unwrap();
    let row = |q: &str, method: &str, got: &str, st: &str| {
        let want = format!(
            r#"{{"what":{{"key":"chk.ion","params":{{"q1":"{q}"}}}},"method":{method},"data":{got},"status":"{st}"}}"#
        );
        assert!(j.contains(&want), "{want}\n{j}");
    };
    row("222.2", r#""dwell 50 ms""#, r#""dwell 50 ms""#, "ok");
    row(
        "333.3",
        r#""dwell 50 ms""#,
        r#"{"key":"chk.absentFile","params":{}}"#,
        "diff",
    );
    row(
        "444.4",
        r#"{"key":"chk.absentMethod","params":{}}"#,
        r#"{"key":"chk.presentFile","params":{}}"#,
        "diff",
    );
    assert!(j.contains(r#""q3":null"#));
    assert!(!document(data, &[lab], "s.mzML").unwrap().contains("q3"));
}

#[test]
fn the_kept_methods_are_told_by_their_extension() {
    assert!(is_kept("a.EXP") && is_kept("a.dam"));
    assert!(!is_kept("a.meth") && !is_kept("exp") && !is_kept("a.exp.mzML"));
}

/// A method with transitions and a scan: each item of the run is compared with its own part, so the run it made differs in nothing.
#[test]
fn a_mixed_method_is_compared_part_by_part() {
    let t = file(&[function(1, "MRM", TWO), function(2, "MS2 Scan", "")]);
    let lab = Lab::read("m.EXP", t.into_bytes());
    let mrm = r#"{"file":"m.mzML#MRM","kind":"mrm","transitions":[{"q1":301.2,"q3":111.1},{"q1":255.3,"q3":137.6}]}"#;
    let full = r#"{"file":"m.mzML#MS1","kind":"full","scan_window":[50,600]}"#;
    for data in [mrm, full] {
        let j = method_json(data, std::slice::from_ref(&lab), "m.mzML").unwrap();
        assert!(
            j.contains(r#""status":"ok""#) && !j.contains(r#""status":"diff""#),
            "{j}"
        );
    }
    let other = method_json(&mrm.replace("255.3", "266.3"), &[lab], "m.mzML").unwrap();
    assert!(
        other.contains("chk.absentFile") && other.contains("chk.absentMethod"),
        "{other}"
    );
}
