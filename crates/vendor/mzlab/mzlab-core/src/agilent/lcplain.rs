//! An older `AcqMethod.xml` in plain XML (MassHunter of a 6490, 2014): one element per module (`BinPump`, `TCC`) and per setting, `timeSegment` and
//! `scanSegment` for the mass spectrometer. It becomes the same rows and tables as the method report (`lcmethod.rs`), so `lc`, `ms` and the Method window
//! are built once. The other settings stay in `fields`, where every element of the file already is.

use super::lcmethod::{blocks, tag, LcMethod, MsTable, Rc};

const PUMP: &str = "Binary Pump";

fn row(table: Option<(&str, usize)>, name: &str, value: Option<String>) -> Rc {
    Rc {
        module: PUMP.into(),
        kind: PUMP.into(),
        table: table.map(|t| t.0.into()),
        row: table.map(|t| t.1),
        name: name.into(),
        value,
        ..Default::default()
    }
}

/// The pump: its own settings are the ones outside the rows of the timetable, which use the same names.
fn pump(text: &str) -> Vec<Rc> {
    let steps = blocks(text, "FPTimetable");
    let own = steps
        .iter()
        .fold(text.to_string(), |t, s| t.replacen(s, "", 1));
    let mut out = vec![
        row(None, "Flow", tag(&own, "Flow")),
        row(None, "Stoptime", tag(&own, "Stoptime")),
    ];
    for (k, c) in ["A", "B", "C", "D"].iter().enumerate() {
        let name = tag(&own, &format!("SolvName{c}"));
        let share = tag(&own, &format!("SolvRatio{c}"));
        if name.is_none() && share.is_none() {
            continue;
        }
        let at = Some(("Solvent Composition", k));
        out.push(row(at, "Channel", Some((*c).into())));
        out.push(row(at, "Name 1", name));
        out.push(row(at, "Percent", share));
    }
    for (k, s) in steps.iter().enumerate() {
        let at = Some(("Timetable", k));
        for (name, element) in [("Time", "Time"), ("B", "SolvRatioB"), ("Flow", "Flow")] {
            out.push(row(at, name, tag(s, element)));
        }
    }
    out
}

/// The transitions of a time segment, a row for each product.
fn transitions(seg: u32, text: &str) -> Option<MsTable> {
    const COLUMNS: [(&str, &str); 10] = [
        ("Cpd Name", "compoundName"),
        ("ISTD?", "isISTD"),
        ("Prec Ion", "ms1LowMz"),
        ("MS1 Res", "ms1Res"),
        ("Prod Ion", "ms2LowMz"),
        ("MS2 Res", "ms2Res"),
        ("Frag (V)", "fragmentor"),
        ("CE (V)", "collisionEnergy"),
        ("Cell Acc (V)", "cellAccVoltage"),
        ("Dwell", "dwell"),
    ];
    const OF_THE_SCAN: [(&str, &str); 3] = [
        ("Polarity", "ionPolarity"),
        ("Ret Time (min)", "scheduledTime"),
        ("Ret Window", "timeWindow"),
    ];
    let mut rows = Vec::new();
    for s in blocks(text, "scanSegment") {
        let Some(kind) = tag(s, "scanType").filter(|k| k.contains("MRM")) else {
            continue;
        };
        // the software sets the dwell of a scheduled method from the number of transitions of the moment: the one written there is not used
        let scheduled = kind == "DynamicMRM";
        for e in blocks(s, "scanElement") {
            let own = COLUMNS.iter().map(|(column, name)| match *column {
                "Dwell" if scheduled => None,
                "ISTD?" => tag(e, name).map(|v| if v == "true" { "Yes" } else { "No" }.into()),
                _ => tag(e, name),
            });
            let shared = OF_THE_SCAN.iter().map(|(_, name)| tag(s, name));
            rows.push(own.chain(shared).collect());
        }
    }
    let columns = COLUMNS.iter().chain(&OF_THE_SCAN);
    (!rows.is_empty()).then(|| MsTable {
        seg,
        name: "Scan Segments".into(),
        columns: columns.map(|c| c.0.into()).collect(),
        rows,
    })
}

/// `None` when the text has none of these elements.
pub(super) fn parse(text: &str) -> Option<LcMethod> {
    let mut rc: Vec<Rc> = blocks(text, "BinPump").into_iter().flat_map(pump).collect();
    let oven = blocks(text, "TCC").into_iter().map(|t| Rc {
        module: "Column Comp.".into(),
        kind: "Column Comp.".into(),
        name: "Temperature".into(),
        value: tag(t, "LeftTemp"),
        ..Default::default()
    });
    rc.extend(oven);
    rc.retain(|r| r.value.is_some());
    let segments = blocks(text, "timeSegment").into_iter().zip(1..);
    let tables: Vec<MsTable> = segments.filter_map(|(t, k)| transitions(k, t)).collect();
    (!rc.is_empty() || !tables.is_empty()).then(|| LcMethod {
        name: tag(text, "MethodName"),
        rc,
        tables,
        ..Default::default()
    })
}

#[cfg(test)]
mod tests {
    use super::super::lcmodules::lc;
    use super::parse;

    #[test]
    fn the_plain_method_gives_the_program_of_the_pump_and_the_transitions() {
        let step = |t: &str, b: &str| {
            format!("<FPTimetable>\n<Time>{t}</Time><Flow>0.3</Flow><SolvRatioB>{b}</SolvRatioB></FPTimetable>")
        };
        let element = |q3: &str| {
            format!("<scanElement><compoundName>Alpha</compoundName><isISTD>false</isISTD><ms1LowMz>301.5</ms1LowMz><ms2LowMz>{q3}</ms2LowMz><dwell>200</dwell><collisionEnergy>12</collisionEnergy></scanElement>")
        };
        let scan = |kind: &str| {
            format!("<scanSegment><ionPolarity>Negative</ionPolarity><scanType>{kind}</scanType><scheduledTime>4.5</scheduledTime><timeWindow>2</timeWindow><scanElements>{}{}</scanElements></scanSegment>", element("120.5"), element("90.5"))
        };
        let text = format!(
            "<AcqMethod><BinPump><Stoptime>9</Stoptime><Flow>0.25</Flow><SolvRatioA>70</SolvRatioA><SolvNameA>Water</SolvNameA>{}{}<SolvRatioB>30</SolvRatioB><SolvNameB>Methanol</SolvNameB><SolvNameC /></BinPump><TCC><LeftTemp>35</LeftTemp></TCC><timeSegments><timeSegment><index>1</index><scanSegments>{}</scanSegments></timeSegment><timeSegment><scanSegments>{}</scanSegments></timeSegment></timeSegments></AcqMethod>",
            step("2", "40"), step("6", "95"), scan("DynamicMRM"), scan("MRM"));
        let m = parse(&text).unwrap();
        let doc = lc(&m).unwrap().json();
        for part in [
            "\"gradient\":[{\"t_min\":0,\"B_pct\":30,\"flow_mL_min\":0.25},{\"t_min\":2,\"B_pct\":40,\"flow_mL_min\":0.3},{\"t_min\":6,\"B_pct\":95",
            "{\"channel\":\"A\",\"name\":\"Water\"},{\"channel\":\"B\",\"name\":\"Methanol\"}]",
            "\"oven_C\":35",
            "\"duration_min\":9",
        ] {
            assert!(doc.contains(part), "{part} not in {doc}");
        }
        assert_eq!(m.segments(), [1, 2]);
        let t = &m.tables[0];
        assert_eq!((t.rows.len(), t.cell(1, "Prod Ion")), (2, Some("90.5")));
        assert_eq!(t.cell(0, "Ret Time (min)"), Some("4.5"));
        // the dwell of a scheduled method is not the one the instrument used
        let dwell = [0, 1].map(|k| m.tables[k].cell(0, "Dwell"));
        assert_eq!(dwell, [None, Some("200")]);
        assert!(parse("<AcqMethod><MethodName>x</MethodName></AcqMethod>").is_none());
    }
}
