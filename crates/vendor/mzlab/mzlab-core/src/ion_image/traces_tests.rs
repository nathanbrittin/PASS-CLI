//! The image of a transition on an invented run of a stage: two transitions, one with a point missing, and what is refused.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use super::{has_stage, places_image, trace_image, trace_places};
use crate::error::Result;
use crate::ion_image::csv;
use crate::json::{decode_f32, parse, Value};
use crate::mzml::{ChromKind, Chromatogram};
use crate::mzmlhead::{Chrom, Mzml};
use crate::mzmlwrite::{Header, MzmlWriter};
use crate::routes::Query;

fn trace(id: &str, kind: ChromKind, points: &[(f64, f64)]) -> Chromatogram {
    Chromatogram {
        index: 0,
        id: id.into(),
        kind,
        q1: None,
        q3: None,
        unit: "number of detector counts".into(),
        time: points.iter().map(|p| p.0).collect(),
        intensity: points.iter().map(|p| p.1).collect(),
    }
}

/// Two lines of three points, 0.1 mm apart; the second transition misses the point at 0.3 min. Function 2 has no stage.
fn run(stage: bool) -> Mzml<Vec<u8>> {
    let at = |v: [f64; 6]| -> Vec<(f64, f64)> {
        v.into_iter()
            .enumerate()
            .map(|(i, v)| (0.1 * (i + 1) as f64, v))
            .collect()
    };
    let srm = |q: &str, f: u8, p: &[(f64, f64)]| {
        trace(
            &format!("SRM SIC {q} function={f} offset=0 name=A"),
            ChromKind::Srm,
            p,
        )
    };
    let mut second = at([1.0, 2.0, 3.0, 4.0, 5.0, 6.0]);
    second.remove(2);
    let mut all = vec![
        srm(
            "Q1=300.1 Q3=100.2",
            1,
            &at([10.0, 20.0, 30.0, 40.0, 50.0, 60.0]),
        ),
        srm("Q1=310.1 Q3=110.2", 1, &second),
        srm("Q1=320.1 Q3=120.2", 2, &at([7.0; 6])),
    ];
    if stage {
        all.push(trace(
            "Aim X Position function=1",
            ChromKind::Analog,
            &at([5.0, 5.1, 5.2, 5.0, 5.1, 5.2]),
        ));
        all.push(trace(
            "Aim Y Position function=1",
            ChromKind::Analog,
            &at([2.0, 2.0, 2.0, 2.1, 2.1, 2.1]),
        ));
    }
    let mut w = MzmlWriter::new(Vec::new(), &Header::default()).unwrap();
    w.open_chromatograms(all.len()).unwrap();
    for (i, mut c) in all.into_iter().enumerate() {
        c.index = i;
        w.chromatogram(&c).unwrap();
    }
    w.close_chromatograms().unwrap();
    let b = w.finish().unwrap();
    let n = b.len() as u64;
    Mzml::new(b, n)
}

fn image(m: &mut Mzml<Vec<u8>>, q: &str) -> Result<String> {
    let chroms: Vec<Chrom> = m.chromatograms(0).unwrap();
    trace_image(m, &chroms, &Query::parse(q))
}

fn cells(v: &Value, k: &str) -> Vec<f32> {
    decode_f32(v.get(k).unwrap().str().unwrap()).unwrap()
}

#[test]
fn every_point_of_a_transition_is_at_its_place() {
    let mut m = run(true);
    let t = image(&mut m, "tr=0").unwrap();
    let v = parse(t.as_bytes()).unwrap();
    assert_eq!(cells(&v, "data"), [10.0, 20.0, 30.0, 40.0, 50.0, 60.0]);
    assert_eq!(cells(&v, "scan"), [0.0, 1.0, 2.0, 3.0, 4.0, 5.0]);
    assert!((cells(&v, "rt")[5] - 0.6).abs() < 1e-6);
    let tr = v.get("transition").unwrap();
    let n = |k: &str| tr.get(k).unwrap().f64().unwrap();
    assert_eq!((n("id"), n("q1"), n("q3")), (0.0, 300.1, 100.2));
    assert_eq!(tr.get("name").unwrap().str(), Some("A"));
    assert!(
        matches!(v.get("mz"), Some(Value::Null)) && matches!(v.get("level"), Some(Value::Null))
    );
    assert_eq!(v.get("unit").unwrap().str(), Some("mm"));
    assert!(csv(&t)
        .unwrap()
        .starts_with("x,y,intensity,scan\n5,2,10,0\n5.1,2,20,1\n"));
    // the point the trace does not have is a hole, not a 0, and the next points keep their places
    let v = parse(image(&mut m, "tr=1").unwrap().as_bytes()).unwrap();
    let d = cells(&v, "data");
    assert!(d[2].is_nan() && cells(&v, "rt")[2].is_nan());
    assert_eq!([d[0], d[1], d[3], d[5]], [1.0, 2.0, 4.0, 6.0]);
}

#[test]
fn the_sum_and_the_share_of_the_transitions_of_the_function() {
    let mut m = run(true);
    let v = parse(image(&mut m, "tr=all").unwrap().as_bytes()).unwrap();
    assert_eq!(cells(&v, "data"), [11.0, 22.0, 30.0, 44.0, 55.0, 66.0]);
    assert_eq!(v.get("transition").unwrap().str(), Some("all"));
    let v = parse(image(&mut m, "tr=0&norm=tic").unwrap().as_bytes()).unwrap();
    let want = [10.0 / 11.0, 20.0 / 22.0, 1.0];
    assert!(cells(&v, "data")
        .iter()
        .zip(want)
        .all(|(a, b)| (f64::from(*a) - b).abs() < 1e-6));
}

#[test]
fn the_two_steps_of_the_site_are_the_one_of_the_app() {
    let mut m = run(true);
    let chroms = m.chromatograms(0).unwrap();
    for q in ["tr=1", "tr=all&norm=tic"] {
        let q = Query::parse(q);
        let places = trace_places(&mut m, &chroms, &q).unwrap();
        assert_eq!(
            places_image(&places, &q).unwrap(),
            trace_image(&mut m, &chroms, &q).unwrap()
        );
    }
}

#[test]
fn a_run_without_a_stage_and_a_bad_request_are_refused() {
    let key = |stage: bool, q: &str| image(&mut run(stage), q).unwrap_err().key;
    assert_eq!(key(false, "tr=all"), "err.image.none");
    // its function has no stage
    assert_eq!(key(true, "tr=2"), "err.image.none");
    // the trace of the stage is no transition
    for q in ["tr=3", "tr=9", "tr=x", "tr=0&norm=max"] {
        assert_eq!(key(true, q), "err.request.badValue", "{q}");
    }
    let stage = [
        "TIC",
        "Aim X Position function=1",
        "Aim Y Position function=1",
    ];
    assert!(has_stage(stage.iter().copied()));
    assert!(!has_stage(stage[..2].iter().copied()));
}
