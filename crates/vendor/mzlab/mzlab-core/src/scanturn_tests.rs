//! `scanturn`: which runs take turns, and the points a trace keeps.
use super::*;

fn of(s: &str) -> Vec<bool> {
    s.bytes().map(|b| b == b'S').collect()
}

#[test]
fn only_runs_that_alternate_take_turns() {
    for s in [
        "",
        "FFFF",
        "SSSS",
        "FFFFSSSS",
        "SSSSFFFFSSSS",
        "FSSSSS",
        "FFFFFFSF",
    ] {
        assert_eq!(turns(&of(s)), None, "{s}");
    }
    for s in ["FSFSFS", "SFSF", "FSSSFSSSFSSS", "FFFSFFFSFFF"] {
        let t = turns(&of(s)).unwrap();
        let back: String = t
            .iter()
            .map(|t| if *t == Turn::Sim { 'S' } else { 'F' })
            .collect();
        assert_eq!(back, s);
    }
}

#[test]
fn a_sim_only_stretch_stays_in_every_trace() {
    let t = turns(&of("FSFSFSFSSSSSSSSFSFSF")).unwrap();
    assert_eq!(t.iter().filter(|t| **t == Turn::Alone).count(), 8);
    let rt: Vec<f64> = (0..t.len()).map(|i| i as f64).collect();
    let y = vec![5.0; t.len()];
    let (x, _) = one_type(Some(&t), rt, y);
    assert_eq!(
        x,
        [0.0, 2.0, 4.0, 6.0, 7.0, 8.0, 9.0, 10.0, 11.0, 12.0, 13.0, 14.0, 15.0, 17.0, 19.0]
    );
}

#[test]
fn the_sim_scans_answer_only_where_the_full_scans_are_empty() {
    let t = turns(&of("FSFSFS")).unwrap();
    let rt: Vec<f64> = (0..6).map(f64::from).collect();
    let run = |y: [f64; 6]| one_type(Some(&t), rt.clone(), y.to_vec());
    assert_eq!(
        run([1.0, 9.0, 0.0, 8.0, 0.0, 7.0]),
        (vec![0.0, 2.0, 4.0], vec![1.0, 0.0, 0.0])
    );
    assert_eq!(
        run([0.0, 9.0, 0.0, 8.0, 0.0, 7.0]),
        (vec![1.0, 3.0, 5.0], vec![9.0, 8.0, 7.0])
    );
    assert_eq!(run([0.0; 6]), (vec![0.0, 2.0, 4.0], vec![0.0; 3]));
    assert_eq!(
        one_type(None, rt.clone(), rt.clone()),
        (rt.clone(), rt.clone())
    );
}
