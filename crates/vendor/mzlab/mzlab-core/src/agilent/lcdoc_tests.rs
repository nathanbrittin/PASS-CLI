use super::*;

fn method() -> LcMethod {
    let esc = |s: &str| {
        s.replace('&', "&amp;")
            .replace('<', "&lt;")
            .replace('>', "&gt;")
    };
    let row = |module: &str,
               kind: &str,
               table: Option<(&str, usize)>,
               name: &str,
               v: &str,
               unit: &str| {
        let t = table
            .map(|(t, r)| format!("<TableName>{t}</TableName><RowIndex>{r}</RowIndex>"))
            .unwrap_or_default();
        format!("<Section><ModuleDisplayName>{module}</ModuleDisplayName><DeviceType>{kind}</DeviceType>{t}<ParameterName>{name}</ParameterName><ParameterValue>{v}</ParameterValue><ParameterUnit>{unit}</ParameterUnit></Section>")
    };
    let mut rc = String::new();
    for (r, (t, b, f)) in [("0.00", "5", "0.4"), ("10.00", "95", "0.4")]
        .iter()
        .enumerate()
    {
        let tt = Some(("Timetable", r));
        rc += &row("Binary Pump", "Binary Pump", tt, "Time", t, "min");
        rc += &row("Binary Pump", "Binary Pump", tt, "B", b, "%");
        rc += &row("Binary Pump", "Binary Pump", tt, "Flow", f, "mL/min");
    }
    rc += &row(
        "Binary Pump",
        "Binary Pump",
        None,
        "Flow",
        "0.400",
        "mL/min",
    );
    rc += &row(
        "Column Comp.",
        "Column Comp.",
        None,
        "Temperature",
        "40.00",
        "°C",
    );
    rc += &row(
        "DAD",
        "DAD",
        None,
        "Peakwidth",
        ">0.05 min (1.0 s response time) (5 Hz)",
        "",
    );
    rc += &row("DAD", "DAD", None, "UV Lamp Required", "Yes", "");
    for (name, v, unit) in [
        ("Use Sig.", "Yes", ""),
        ("Wavelength", "254.0", "nm"),
        ("Use Ref.", "Yes", ""),
        ("Ref Wavel.", "360.0", "nm"),
    ] {
        rc += &row("DAD", "DAD", Some(("Signal table", 0)), name, v, unit);
    }
    let cell = |r: usize, c: usize, col: &str, v: &str| {
        format!("<SectionInfo><SectionType>Column</SectionType><Name>{col}</Name><RowIndex>{r}</RowIndex><ColumnIndex>{c}</ColumnIndex><Value>{v}</Value></SectionInfo>")
    };
    let mut ms = String::from("<SectionInfo><SectionType>Repeater</SectionType><Name>Time Segment 1</Name></SectionInfo><SectionInfo><SectionType>Table</SectionType><Name>Scan Segments</Name></SectionInfo>");
    for (r, (q1, q3)) in [("399.1", "250.2"), ("399.1", "180.0")].iter().enumerate() {
        ms += &cell(r, 0, "Prec Ion", q1);
        ms += &cell(r, 1, "Prod Ion", q3);
        ms += &cell(r, 2, "Dwell", "50");
        ms += &cell(r, 3, "CE (V)", "20");
        ms += &cell(r, 4, "Ret Time (min)", "2.5");
    }
    let text = format!(
        "<R><RCDevicesXml>{}</RCDevicesXml><SCICDevicesXml>{}</SCICDevicesXml></R>",
        esc(&format!("<D>{rc}</D>")),
        esc(&format!("<N>{ms}</N>"))
    );
    LcMethod::parse(&text).unwrap()
}

#[test]
fn gradient_oven_and_detector_come_from_the_rows() {
    let m = method();
    let doc = lc(&m).unwrap().json();
    assert!(doc.contains("\"oven_C\":40"), "{doc}");
    assert!(doc.contains("\"flow_mL_min\":0.4"), "{doc}");
    assert!(
        doc.contains("{\"t_min\":10,\"B_pct\":95,\"flow_mL_min\":0.4}"),
        "{doc}"
    );
    let det = V::Arr(detectors(&m)).json();
    assert!(det.contains("\"frequency_Hz\":5"), "{det}");
    assert!(det.contains("\"lamp\":\"UV\""), "{det}");
    assert!(det.contains("\"reference_nm\":360"), "{det}");
}

#[test]
fn the_scan_segments_become_transitions() {
    let m = method();
    let t = transitions(m.table("Scan Segments", Some(1)).unwrap());
    assert_eq!(t.len(), 2);
    let j = V::Arr(t).json();
    assert!(j.contains("\"q1\":399.1,\"q3\":180"), "{j}");
    assert!(j.contains("\"rt_min\":2.5"), "{j}");
    // the cells are carried by the transitions: not repeated in campi
    assert!(items(&m).iter().all(|i| !i.name.contains("Scan Segments[")));
}

/// A pump as MassHunter lists it: the start of the run in `Solvent Composition`, the changes in `Timetable`.
/// The table a value stands in, with its row.
type Place = Option<(&'static str, usize)>;

fn pump(rows: &[(Place, &str, &str)]) -> LcMethod {
    let rc = rows
        .iter()
        .map(|(table, name, v)| super::super::lcmethod::Rc {
            module: "Binary Pump".into(),
            kind: "Binary Pump".into(),
            table: table.map(|t| t.0.into()),
            row: table.map(|t| t.1),
            name: (*name).into(),
            value: (!v.is_empty()).then(|| (*v).into()),
            ..Default::default()
        });
    LcMethod {
        rc: rc.collect(),
        ..Default::default()
    }
}

const A: Place = Some(("Solvent Composition", 0));
const B: Place = Some(("Solvent Composition", 1));
const FIRST: Place = Some(("Timetable", 0));

#[test]
fn the_run_starts_at_the_composition_of_the_pump_when_the_timetable_starts_later() {
    let later = |t: &'static str| {
        pump(&[
            (None, "Flow", "0.3"),
            (A, "Channel", "A"),
            (A, "Percent", "80.0"),
            (B, "Channel", "B"),
            (B, "Percent", "20.0"),
            (FIRST, "Time", t),
            (FIRST, "B", "90.0"),
        ])
    };
    let doc = lc(&later("12.00")).unwrap().json();
    let start =
        "\"gradient\":[{\"t_min\":0,\"B_pct\":20,\"flow_mL_min\":0.3},{\"t_min\":12,\"B_pct\":90}]";
    assert!(doc.contains(start), "{doc}");
    // a timetable that has its own row at 0 is left as it is
    let doc = lc(&later("0.00")).unwrap().json();
    assert!(
        doc.contains("\"gradient\":[{\"t_min\":0,\"B_pct\":90}]"),
        "{doc}"
    );
}

#[test]
fn a_pump_of_four_solvents_gives_the_share_of_each_one() {
    let more: Place = Some(("Solvent Composition", 2));
    let second: Place = Some(("Timetable", 1));
    let doc = lc(&pump(&[
        (None, "Flow", "0.3"),
        (A, "Channel", "A"),
        (A, "Percent", "10.0"),
        (B, "Channel", "B"),
        (B, "Percent", "20.0"),
        (more, "Channel", "C"),
        (more, "Percent", "70.0"),
        (FIRST, "Time", "2.00"),
        (FIRST, "Function", "Change Solvent Composition"),
        (
            FIRST,
            "Parameter",
            "Solvent composition A: 30.0 % B: 45.0 % C: 25.0 %",
        ),
        (second, "Time", "3.00"),
        (second, "Function", "Change Flow"),
        (second, "Parameter", "Flow: 0.4 mL/min"),
    ]))
    .unwrap()
    .json();
    let rows = "\"gradient\":[{\"t_min\":0,\"A_pct\":10,\"B_pct\":20,\"C_pct\":70,\"flow_mL_min\":0.3},{\"t_min\":2,\"A_pct\":30,\"B_pct\":45,\"C_pct\":25},{\"t_min\":3,\"flow_mL_min\":0.4}]";
    assert!(doc.contains(rows), "{doc}");
}

#[test]
fn the_eluents_are_the_bottles_selected_with_the_names_the_user_gave() {
    let m = pump(&[
        (A, "Channel", "A"),
        (A, "Ch. 1 Solv.", "100.0 % Water V.03"),
        (A, "Name 1", "0.2% acetic acid"),
        (A, "Ch2 Solv.", "100.0 % Methanol V.03"),
        (A, "Selected", "Ch. 1"),
        (A, "Used", "Yes"),
        (B, "Channel", "B"),
        (B, "Solvent 1", "ACN"),
        (B, "Solvent 2", "MeOH"),
        (B, "Name 2", "meoh"),
        (B, "Selected", "Ch. 2"),
        (B, "Used", "Yes"),
        (Some(("Solvent Composition", 2)), "Channel", "C"),
        (Some(("Solvent Composition", 2)), "Name 1", "wash"),
        (Some(("Solvent Composition", 2)), "Used", "No"),
    ]);
    let doc = lc(&m).unwrap().json();
    let eluents = "\"solvents\":[{\"channel\":\"A\",\"name\":\"Water, 0.2% acetic acid\"},{\"channel\":\"B\",\"name\":\"MeOH\"}]";
    assert!(doc.contains(eluents), "{doc}");
    assert!(
        doc.contains("AcqMethod.xml#RC / Binary Pump/Solvent Composition"),
        "{doc}"
    );
    // a method that says nothing of the pump has no section, not one with sources alone
    assert!(lc(&LcMethod::default()).is_none());
}
