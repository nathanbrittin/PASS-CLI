use super::super::lcmethod::{LcMethod, MsTable};
use super::*;

/// The first row of the first time segment.
const FIRST: At = At {
    segment: 1,
    method: 1,
};

#[test]
fn a_transition_takes_its_energy_from_the_method_rows_that_agree() {
    let columns = ["Prec Ion", "Prod Ion", "CE (V)", "Polarity"];
    let rows = [
        ["300.1", "100.2", "11", "Positive"],
        ["300.1", "120.2", "22", "Positive"],
        ["300.1", "120.2", "-33", "Negative"],
        ["300.1", "140.2", "14", "Positive"],
        ["300.1", "140.2", "15", "Positive"],
        ["300.1", "150.2", "", "Positive"],
    ];
    let method = LcMethod {
        tables: vec![MsTable {
            seg: 1,
            name: "Scan Segments".into(),
            columns: columns.map(String::from).to_vec(),
            rows: rows
                .iter()
                .map(|r| r.map(|c| Some(c.to_string())).to_vec())
                .collect(),
        }],
        ..LcMethod::default()
    };
    let rows = rows_of(&method);
    let ce = |q3, polarity| energy_in(&rows, (300.1, q3, polarity), FIRST);
    assert_eq!(ce(100.2, 1), Some(11.0));
    // the stored Q3 moves a little; the polarity picks the row
    assert_eq!(ce(120.203, 1), Some(22.0));
    assert_eq!(ce(120.2, -1), Some(33.0));
    // a run that does not say its polarity meets both rows
    assert_eq!(ce(120.2, 0), None);
    // rows that do not agree, a row without an energy, a transition the method has not
    for q3 in [140.2, 150.2, 160.2] {
        assert_eq!(ce(q3, 1), None, "{q3}");
    }
}

/// An invented method in plain XML, one segment per `(polarity, center, width, [(name, Q1, Q3, energy)])`.
type Segment<'a> = (&'a str, f64, f64, &'a [(&'a str, f64, f64, f64)]);

fn plain(segments: &[Segment]) -> Vec<Row> {
    let mut x = String::from("<AcqMethod><scanSegments>");
    for (polarity, center, width, elements) in segments {
        x += &format!("<scanSegment><index>1</index><ionPolarity>{polarity}</ionPolarity><scanType>DynamicMRM</scanType>");
        x += &format!(
            "<scheduledTime>{center}</scheduledTime><timeWindow>{width}</timeWindow><scanElements>"
        );
        for (name, q1, q3, ce) in *elements {
            x += &format!("<scanElement><index>1</index><compoundName>{name}</compoundName><ms1LowMz>{q1}</ms1LowMz><ms2LowMz>{q3}</ms2LowMz><collisionEnergy>{ce}</collisionEnergy></scanElement>");
        }
        x += "</scanElements></scanSegment>";
    }
    x += "</scanSegments></AcqMethod>";
    plain_rows(&x)
}

#[test]
fn a_transition_takes_the_compound_of_its_row() {
    let rows = plain(&[
        (
            "Negative",
            5.0,
            2.0,
            &[
                ("alfa &amp;\n beta", 300.1, 100.2, 10.0),
                ("alfa &amp;\n beta", 300.1, 120.2, 20.0),
            ],
        ),
        ("Positive", 5.0, 2.0, &[("gamma", 300.1, 100.2, 10.0)]),
        ("Positive", 5.0, 2.0, &[("", 400.1, 100.2, 10.0)]),
    ]);
    let name = |q1, q3, polarity| compound_in(&rows, ((q1, q3, polarity), FIRST), None, (4.0, 6.0));
    assert_eq!(name(300_100, 100_203, -1).as_deref(), Some("alfa & beta"));
    assert_eq!(name(300_100, 100_200, 1).as_deref(), Some("gamma"));
    // a run that does not say its polarity fits both; a row with no name; a transition the method has not
    assert_eq!(name(300_100, 100_200, 0), None);
    assert_eq!(name(400_100, 100_200, 1), None);
    assert_eq!(name(300_100, 140_200, -1), None);
    // the energy of the older method reaches the visits too
    assert_eq!(energy_in(&rows, (300.1, 120.2, -1), FIRST), Some(20.0));
}

#[test]
fn two_compounds_with_the_same_masses_are_told_by_energy_or_window() {
    let same = |a: (f64, f64, f64), b: (f64, f64, f64)| {
        plain(&[
            ("Negative", a.0, a.1, &[("alfa", 300.1, 100.2, a.2)]),
            ("Negative", b.0, b.1, &[("beta", 300.1, 100.2, b.2)]),
        ])
    };
    let key = (300_100, 100_200, -1);
    let windows = same((5.0, 2.0, 10.0), (9.0, 2.0, 10.0));
    let name = |span| compound_in(&windows, (key, FIRST), Some(10.0), span);
    assert_eq!(name((4.03, 5.98)).as_deref(), Some("alfa"));
    assert_eq!(name((8.03, 9.98)).as_deref(), Some("beta"));
    // one trace over both windows is of neither
    assert_eq!(name((4.03, 9.98)), None);
    let energies = same((5.0, 8.0, 10.0), (5.0, 8.0, 30.0));
    let name = |ce| compound_in(&energies, (key, FIRST), ce, (1.0, 9.0));
    assert_eq!(name(Some(30.0)).as_deref(), Some("beta"));
    assert_eq!(name(None), None);
}

/// A GC triple quadrupole numbers its time segments and says no polarity: the same masses in two of them are two rows.
#[test]
fn a_transition_takes_the_row_of_its_time_segment() {
    let segment = |name: &str, ce: u8| {
        format!("<timeSegment><index>1</index><scanSegments><scanSegment><index>3</index><scanType>MRM</scanType><scanElements><scanElement><compoundName>{name}</compoundName><ms1LowMz>300</ms1LowMz><ms2LowMz>100</ms2LowMz><collisionEnergy>{ce}</collisionEnergy></scanElement></scanElements></scanSegment></scanSegments></timeSegment>")
    };
    let rows = plain_rows(&format!(
        "<MSAcqMethod><timeSegments>{}{}</timeSegments></MSAcqMethod>",
        segment("alfa", 6),
        segment("beta", 20)
    ));
    let of = |segment, method| {
        let at = At { segment, method };
        let ce = energy_in(&rows, (300.0, 100.0, 1), at);
        let name = compound_in(&rows, ((300_000, 100_000, 1), at), None, (1.0, 2.0));
        (ce, name)
    };
    assert_eq!(of(1, 3), (Some(6.0), Some("alfa".into())));
    assert_eq!(of(2, 3), (Some(20.0), Some("beta".into())));
    // a segment the method has not: both rows are left, and they do not agree
    assert_eq!(of(7, 3), (None, None));
}

/// Two compounds of one time segment with the same masses: the number of the row, which the visits have too, tells them.
#[test]
fn a_transition_takes_the_row_of_its_number_when_nothing_else_tells() {
    let row = |k: u8, name: &str, ce: u8| {
        format!("<scanSegment><index>{k}</index><scanType>MRM</scanType><scanElement><compoundName>{name}</compoundName><ms1LowMz>300</ms1LowMz><ms2LowMz>100</ms2LowMz><collisionEnergy>{ce}</collisionEnergy></scanElement></scanSegment>")
    };
    let rows = plain_rows(&(row(3, "alfa", 6) + &row(4, "beta", 20)));
    let of = |method| {
        let at = At { segment: 1, method };
        let name = compound_in(&rows, ((300_000, 100_000, 1), at), None, (1.0, 2.0));
        (energy_in(&rows, (300.0, 100.0, 1), at), name)
    };
    assert_eq!(of(3), (Some(6.0), Some("alfa".into())));
    assert_eq!(of(4), (Some(20.0), Some("beta".into())));
    assert_eq!(of(5), (None, None));
}

#[test]
fn a_method_of_scans_has_no_transitions() {
    let x = "<scanSegment><scanType>MS2Scan</scanType><scanElement><ms1LowMz>100</ms1LowMz><ms2LowMz>900</ms2LowMz></scanElement></scanSegment>";
    assert!(plain_rows(x).is_empty());
}
