use super::super::lcms::tests::visit;
use super::super::srm_method::plain_rows;
use super::Srm;

#[test]
fn an_srm_trace_carries_the_polarity_of_its_visits_and_two_polarities_stay_apart() {
    let mut srm = Srm::default();
    // one transition seen in both polarities, one in a visit that does not say (code 7), one positive
    for (q1, code, t) in [
        (300.0, 0, 0.1),
        (300.0, 1, 0.2),
        (400.0, 7, 0.1),
        (500.0, 0, 0.1),
    ] {
        let r = visit(q1, code, t);
        let pol = match r.polarity {
            0 => 1,
            1 => -1,
            _ => 0,
        };
        srm.add(&r, pol, &[100.0], &[5.0], &|_| None);
    }
    let ids: Vec<String> = srm.finish(0, &[]).into_iter().map(|c| c.id).collect();
    assert_eq!(
        ids,
        [
            "SRM SIC Q1=300 Q3=100 polarity=negative",
            "SRM SIC Q1=300 Q3=100 polarity=positive",
            "SRM SIC Q1=400 Q3=100",
            "SRM SIC Q1=500 Q3=100 polarity=positive",
        ]
    );
}

#[test]
fn a_transition_whose_stored_q3_moves_a_little_stays_one_trace() {
    let mut s = Srm::default();
    // the second transition is stored as 250.348, then as 250.35; the third lies 4 thousandths from it in every visit
    for (k, q3) in [250.348, 250.348, 250.35].into_iter().enumerate() {
        let r = visit(400.0, 1, k as f64);
        s.add(&r, 1, &[100.2, q3, q3 + 0.004], &[1.0, 2.0, 3.0], &|_| None);
    }
    let v = s.finish(0, &[]);
    let got: Vec<_> = v.iter().map(|c| (c.q3, c.intensity.clone())).collect();
    assert_eq!(
        got,
        [
            (Some(100.2), vec![1.0; 3]),
            (Some(250.348), vec![2.0; 3]),
            (Some(250.352), vec![3.0; 3]),
        ]
    );
}

#[test]
fn a_damaged_q3_at_the_end_of_the_numbers_is_a_trace_and_not_a_panic() {
    let mut s = Srm::default();
    for (k, q3) in [1e300, -1e300, 1e300].into_iter().enumerate() {
        s.add(&visit(400.0, 1, k as f64), 1, &[q3], &[1.0], &|_| None);
    }
    assert_eq!(s.finish(0, &[]).len(), 2);
}

#[test]
fn a_trace_has_an_energy_only_when_all_its_visits_have_the_same() {
    let mut s = Srm::default();
    for (q1, energies) in [
        (300.0, [Some(12.0), Some(12.0), Some(12.0)]),
        (400.0, [Some(12.0), Some(18.0), Some(12.0)]),
        (500.0, [None, Some(12.0), Some(12.0)]),
        (600.0, [Some(12.0), None, Some(12.0)]),
    ] {
        for (k, ce) in energies.into_iter().enumerate() {
            s.add(&visit(q1, 1, k as f64), -1, &[100.0], &[1.0], &|_| ce);
        }
    }
    let ids: Vec<String> = s.finish(0, &[]).into_iter().map(|c| c.id).collect();
    assert_eq!(
        ids,
        [
            "SRM SIC Q1=300 Q3=100 ce=12 polarity=negative",
            "SRM SIC Q1=400 Q3=100 polarity=negative",
            "SRM SIC Q1=500 Q3=100 polarity=negative",
            "SRM SIC Q1=600 Q3=100 polarity=negative",
        ]
    );
}

#[test]
fn the_id_ends_with_the_compound_of_the_method() {
    let mut s = Srm::default();
    s.add(&visit(300.0, 1, 1.0), -1, &[100.0], &[1.0], &|_| None);
    let method = plain_rows(
        "<scanSegment><scanType>MRM</scanType><scanElement><compoundName>alfa beta</compoundName><ms1LowMz>300</ms1LowMz><ms2LowMz>100</ms2LowMz></scanElement></scanSegment>",
    );
    let v = s.finish(0, &method);
    assert_eq!(
        v[0].id,
        "SRM SIC Q1=300 Q3=100 polarity=negative name=alfa beta"
    );
}

/// Rows are numbered again in each time segment: the same number and masses with another energy, or after a segment without them, are another transition.
#[test]
fn the_same_row_of_two_time_segments_is_one_trace_only_when_it_goes_on() {
    let mut s = Srm::default();
    for (q1, visits) in [
        // the energy changes at the border
        (300.0, [(1, 10.0), (1, 10.0), (2, 12.0), (2, 12.0)]),
        // goes on with the same energy
        (400.0, [(1, 10.0), (1, 10.0), (2, 10.0), (2, 10.0)]),
        // a segment in between has no such row
        (500.0, [(1, 10.0), (1, 10.0), (3, 10.0), (3, 10.0)]),
    ] {
        for (k, (segment, ce)) in visits.into_iter().enumerate() {
            let mut r = visit(q1, 0, k as f64);
            r.segment = segment;
            s.add(&r, 1, &[100.0], &[1.0], &|_| Some(ce));
        }
    }
    let v = s.finish(0, &[]);
    let got: Vec<_> = v.iter().map(|c| (c.id.as_str(), c.time.clone())).collect();
    let row = |q1, rest| format!("SRM SIC Q1={q1} Q3=100{rest} polarity=positive");
    assert_eq!(
        got,
        [
            (
                row(300, " method=1 segment=1 ce=10").as_str(),
                vec![0.0, 1.0]
            ),
            (
                row(300, " method=1 segment=2 ce=12").as_str(),
                vec![2.0, 3.0]
            ),
            (row(400, " ce=10").as_str(), vec![0.0, 1.0, 2.0, 3.0]),
            (
                row(500, " method=1 segment=1 ce=10").as_str(),
                vec![0.0, 1.0]
            ),
            (
                row(500, " method=1 segment=3 ce=10").as_str(),
                vec![2.0, 3.0]
            ),
        ]
    );
}
