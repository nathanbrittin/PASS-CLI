//! Invented peptides and traces: Gaussian peaks on a noisy background, with a known area.

use super::*;
use crate::calib::{Model, Weight};
use crate::srm::Trace;
use crate::target_traces::{Collector, RunTraces};

const HEAVY: &str = "K[Label:13C(6)15N(2)]";

/// A light and a labelled peptide with three ions, expected at 10 min.
pub(super) fn list() -> String {
    let mut s = String::from("peptide,charge,ion,rt,window,amount\n");
    for (pep, amount) in [
        ("AGLTSVEK".to_string(), ""),
        (format!("AGLTSVE{HEAVY}"), "50"),
    ] {
        for ion in ["y4", "y5", "y6"] {
            s.push_str(&format!("{pep},2,{ion},10,4,{amount}\n"));
        }
    }
    s
}

/// A repeatable noise between -1 and 1.
fn noise(i: usize, seed: u32) -> f64 {
    let mut x = (i as u32 + 1).wrapping_mul(2_654_435_761) ^ seed.wrapping_mul(0x9E37_79B9);
    x ^= x >> 15;
    x = x.wrapping_mul(0x85EB_CA6B);
    x ^= x >> 13;
    f64::from(x) / f64::from(u32::MAX) * 2.0 - 1.0
}

const SIGMA: f64 = 0.06;

/// The trace of a transition from 8 to 12 min: peaks as (time, height) over a background of 20 counts.
fn trace(t: &Transition, peaks: &[(f64, f64)], seed: u32) -> Trace {
    let time: Vec<f64> = (0..=200).map(|i| 8.0 + 0.02 * i as f64).collect();
    let y = (time.iter().enumerate())
        .map(|(i, x)| {
            let sum: f64 = (peaks.iter())
                .map(|(rt, h)| h * (-0.5 * ((x - rt) / SIGMA).powi(2)).exp())
                .sum();
            20.0 + 2.0 * noise(i, seed) + sum
        })
        .collect();
    Trace {
        q1: t.q1,
        q3: t.q3,
        t: time,
        y,
        ..Trace::default()
    }
}

/// Heights of the light and of the labelled ions, the same shares in both: the ratio is 0.5.
const LIGHT: [f64; 3] = [500.0, 1000.0, 250.0];

pub(super) fn run(
    panel: &Panel,
    change: impl Fn(usize, usize, &mut Vec<(f64, f64)>),
) -> Vec<Trace> {
    let g = &panel.groups[0];
    let mut out = vec![];
    for (c, ch) in g.channels.iter().enumerate() {
        for (i, t) in ch.transitions.iter().enumerate() {
            let mut peaks = vec![(10.1, LIGHT[i] * (c + 1) as f64)];
            change(c, i, &mut peaks);
            out.push(trace(t.as_ref().unwrap(), &peaks, (10 * c + i) as u32));
        }
    }
    out
}

fn result(panel: &Panel, run: &[Trace]) -> GroupResult {
    let p = Params::default();
    measure(panel, run, &assign(panel, run, &p), &p).remove(0)
}

fn ion(r: &GroupResult, c: usize, i: usize) -> &Measured {
    r.channels[c].ions[i].as_ref().unwrap()
}

pub(super) fn near(a: f64, b: f64, part: f64) {
    assert!((a / b - 1.0).abs() < part, "{a} is not {b}");
}

#[test]
fn the_list_pairs_the_labels_and_computes_the_masses() {
    let panel = Panel::parse(&list()).unwrap();
    assert_eq!(panel.groups.len(), 1);
    let g = &panel.groups[0];
    assert_eq!(g.ions, ["y4", "y5", "y6"]);
    assert_eq!(
        g.channels.iter().map(|c| c.heavy).collect::<Vec<_>>(),
        [0, 8]
    );
    assert_eq!((g.standard(), g.channels[1].amount), (Some(1), Some(50.0)));
    // the label is worth 8.0142 Da: half of it at charge 2, all of it on a y ion
    near(g.channels[1].mz - g.channels[0].mz, 8.0142 / 2.0, 1e-4);
    let y4 = |c: usize| g.channels[c].transitions[0].as_ref().unwrap().q3;
    near(y4(1) - y4(0), 8.0142, 1e-4);
}

#[test]
fn a_rule_and_a_written_modification_are_one_peptide_but_two_sites_are_not() {
    let text = "peptide;charge;ion;rt\n<[Carbamidomethyl]@C>ACDK;2;y2;5,5\nAC[Carbamidomethyl]DK[Label:13C(6)15N(2)];2;y2;5,5\n";
    let panel = Panel::parse(text).unwrap();
    assert_eq!((panel.groups.len(), panel.groups[0].rt), (1, Some(5.5)));
    let text = "peptide,charge,ion\nAS[Phospho]TDK,2,y4\nAST[Phospho]DK[Label:13C(6)15N(2)],2,y4\n";
    let panel = Panel::parse(text).unwrap();
    assert_eq!((panel.groups.len(), panel.labelled()), (2, false));
}

#[test]
fn ions_are_read_with_their_charge_and_loss() {
    let text = "peptide,charge,ion\nAS[Phospho]TDK,2,y4-H3PO4\nAS[Phospho]TDK,2,y4^2\nAS[Phospho]TDK,2,y4++\n";
    let t = |i: usize| {
        Panel::parse(text).unwrap().groups[0].channels[0].transitions[i]
            .clone()
            .unwrap()
    };
    near(t(1).mz, t(2).mz, 1e-12);
    near(2.0 * t(1).mz - t(0).mz, 97.9769 + 1.00728, 1e-5);
}

#[test]
fn a_wrong_row_says_its_line_and_why() {
    let head = "peptide,charge,ion,rt,window\n";
    for (row, why) in [
        ("AGK,0,y1,,", "charge"),
        ("AGK,2,k1,,", "ion"),
        ("AGK,2,y0,,", "no_such_ion"),
        ("AGK,2,y9,,", "no_such_ion"),
        ("AGK,2,y1,abc,", "rt"),
        ("AGK,2,y1,5,-1", "window"),
        ("[Phospho]?ASTK,2,y1,,", "open_site"),
        ("AGK,2,y2,5,\nAGK,2,y1,6,", "rt"),
        ("AGK,2,y1,,\nAGK,2,y1,,", "repeated"),
        (
            "AGC[Carbamidomethyl]K,2,y1,,\n<[Carbamidomethyl]@C>AGCK,2,y1,,",
            "same_label",
        ),
    ] {
        let e = Panel::parse(&format!("{head}{row}\n")).unwrap_err();
        let line = (1 + row.lines().count()).to_string();
        let said = [("row", line), ("detail", why.to_string())];
        assert_eq!(
            (e.key, e.params.as_slice()),
            ("err.peptidePanel.row", &said[..]),
            "{row}"
        );
    }
    assert_eq!(
        Panel::parse(head).unwrap_err().key,
        "err.peptidePanel.empty"
    );
}

#[test]
fn a_clean_pair_gives_its_areas_and_ratio_without_flags() {
    let panel = Panel::parse(&list()).unwrap();
    let r = result(&panel, &run(&panel, |_, _, _| ()));
    assert_eq!(r.flags, []);
    let full = |h: f64| h * SIGMA * (2.0 * std::f64::consts::PI).sqrt() * 60.0;
    for c in 0..2 {
        for (i, h) in LIGHT.iter().enumerate() {
            let m = ion(&r, c, i);
            assert_eq!((m.state, m.flags.as_slice()), (State::Detected, &[][..]));
            near(m.area, full(h * (c + 1) as f64), 0.03);
        }
    }
    let ratio = r.channels[0].ratio.unwrap();
    near(ratio.value, 0.5, 0.02);
    near(ratio.amount.unwrap(), 25.0, 0.02);
    assert_eq!(
        (ratio.ions, ratio.clean, r.channels[1].ratio),
        (3, None, None)
    );
}

#[test]
fn an_interference_is_named_and_the_ratio_without_it_is_given() {
    let panel = Panel::parse(&list()).unwrap();
    // y6 of the light peptide has as much again from something else, at the same time
    let add = |c: usize, i: usize, v: &mut Vec<(f64, f64)>| {
        if (c, i) == (0, 2) {
            v.push((10.1, 250.0));
        }
    };
    let r = result(&panel, &run(&panel, add));
    assert_eq!(ion(&r, 0, 2).flags, [IonFlag::ShareHigh]);
    near(ion(&r, 0, 2).deviation.unwrap(), 1.0, 0.1);
    assert!(ion(&r, 0, 0).flags.is_empty() && ion(&r, 0, 1).flags.is_empty());
    let ratio = r.channels[0].ratio.unwrap();
    near(ratio.value, 2000.0 / 3500.0, 0.02);
    near(ratio.clean.unwrap(), 0.5, 0.02);
    // in the standard instead: the same transition of the light peptide looks too small
    let add = |c: usize, i: usize, v: &mut Vec<(f64, f64)>| {
        if (c, i) == (1, 2) {
            v.push((10.1, 1000.0));
        }
    };
    assert_eq!(
        ion(&result(&panel, &run(&panel, add)), 0, 2).flags,
        [IonFlag::ShareLow]
    );
}

#[test]
fn two_transitions_that_disagree_are_both_unclear() {
    let text: String = list()
        .lines()
        .filter(|l| !l.contains("y6"))
        .map(|l| format!("{l}\n"))
        .collect();
    let panel = Panel::parse(&text).unwrap();
    let add = |c: usize, i: usize, v: &mut Vec<(f64, f64)>| {
        if (c, i) == (0, 0) {
            v.push((10.1, 1500.0));
        }
    };
    let r = result(&panel, &run(&panel, add));
    for i in 0..2 {
        assert_eq!(ion(&r, 0, i).flags, [IonFlag::ShareUnclear]);
    }
    assert_eq!(r.channels[0].ratio.unwrap().clean, None);
}

#[test]
fn a_taller_foreign_peak_of_one_transition_does_not_move_the_peptide() {
    let panel = Panel::parse(&list()).unwrap();
    let add = |c: usize, i: usize, v: &mut Vec<(f64, f64)>| {
        if (c, i) == (0, 0) {
            v.push((11.2, 200_000.0));
        }
    };
    let r = result(&panel, &run(&panel, add));
    let peak = r.peak.unwrap();
    near(peak.rt, 10.1, 0.003);
    near(peak.second.unwrap().0, 11.2, 0.003);
    near(r.channels[0].ratio.unwrap().value, 0.5, 0.03);
}

#[test]
fn a_transition_with_no_signal_is_missing_only_where_it_had_to_be_seen() {
    let panel = Panel::parse(&list()).unwrap();
    let off = |c: usize, i: usize, v: &mut Vec<(f64, f64)>| {
        if (c, i) == (0, 1) {
            v.clear();
        }
    };
    let r = result(&panel, &run(&panel, off));
    assert_eq!(
        (ion(&r, 0, 1).state, ion(&r, 0, 1).flags.as_slice()),
        (State::Low, &[IonFlag::Missing][..])
    );
    assert_eq!(r.channels[0].ratio.unwrap().ions, 2);
    // a light peptide near the noise: its smallest ion is low, and nobody expected more
    let weak = |c: usize, i: usize, v: &mut Vec<(f64, f64)>| {
        if c == 0 {
            v[0].1 = LIGHT[i] / 100.0;
        }
    };
    let r = result(&panel, &run(&panel, weak));
    assert_eq!(
        (ion(&r, 0, 2).state, ion(&r, 0, 2).flags.as_slice()),
        (State::Low, &[][..])
    );
}

#[test]
fn a_transition_the_run_does_not_have_is_not_measured() {
    let panel = Panel::parse(&list()).unwrap();
    let mut all = run(&panel, |_, _, _| ());
    all.remove(1);
    let r = result(&panel, &all);
    assert_eq!(
        (ion(&r, 0, 1).state, ion(&r, 0, 1).trace),
        (State::NotMeasured, None)
    );
    near(r.channels[0].ratio.unwrap().value, 0.5, 0.02);
    assert_eq!(result(&panel, &[]).flags, [GroupFlag::NotInRun]);
}

#[test]
fn an_empty_window_a_cut_one_and_a_lost_standard_are_told() {
    let panel = Panel::parse(&list()).unwrap();
    let r = result(&panel, &run(&panel, |_, _, v| v.clear()));
    assert_eq!(
        (r.peak, r.flags.as_slice()),
        (None, &[GroupFlag::NoPeak][..])
    );
    assert_eq!(r.channels[0].ratio, None);
    let mut all = run(&panel, |_, _, _| ());
    for t in &mut all {
        let n = t.t.partition_point(|x| *x < 10.13);
        t.t.truncate(n);
        t.y.truncate(n);
    }
    let r = result(&panel, &all);
    assert_eq!(r.flags, [GroupFlag::WindowCut, GroupFlag::PeakCut]);
    let r = result(&panel, &run(&panel, |c, _, v| v.truncate(1 - c)));
    assert_eq!(
        (r.flags.as_slice(), r.channels[0].ratio),
        (&[GroupFlag::StandardLow][..], None)
    );
}

#[test]
fn a_transition_that_elutes_beside_the_others_is_told_by_its_shape() {
    let panel = Panel::parse(&list()).unwrap();
    let late = |c: usize, i: usize, v: &mut Vec<(f64, f64)>| {
        if (c, i) == (0, 0) {
            v[0].0 = 10.22;
        }
    };
    let r = result(&panel, &run(&panel, late));
    let flags = &ion(&r, 0, 0).flags;
    assert!(
        flags.contains(&IonFlag::Shape) && flags.contains(&IonFlag::Shifted),
        "{flags:?}"
    );
}

#[test]
fn without_a_label_the_shares_come_from_the_runs_of_a_standard() {
    let text: String = list()
        .lines()
        .filter(|l| !l.contains("Label"))
        .map(|l| format!("{l}\n"))
        .collect();
    let panel = Panel::parse(&text).unwrap();
    let p = Params::default();
    let measured = |run: &[Trace], s: Option<&Shares>| {
        let mut r = measure(&panel, run, &assign(&panel, run, &p), &p);
        if let Some(s) = s {
            compare(&panel, &mut r, s, &p);
        }
        r
    };
    let pure = measured(&run(&panel, |_, _, _| ()), None);
    let empty = measured(&run(&panel, |_, _, v| v.clear()), None);
    assert_eq!(ion(&pure[0], 0, 0).deviation, None);
    // a standard run without the peptide says nothing
    let shares = Shares::of(&[&pure, &empty, &pure]);
    near(shares.0[0][0][1].unwrap(), 1000.0 / 1750.0, 0.02);
    let add = |_: usize, i: usize, v: &mut Vec<(f64, f64)>| {
        if i == 2 {
            v.push((10.1, 250.0));
        }
    };
    let r = measured(&run(&panel, add), Some(&shares)).remove(0);
    assert_eq!(ion(&r, 0, 2).flags, [IonFlag::ShareHigh]);
}

#[test]
fn of_two_traces_the_nearest_mass_wins_and_the_other_is_told() {
    let panel = Panel::parse(&list()).unwrap();
    let mut all = run(&panel, |_, _, _| ());
    let mut other = all[0].clone();
    other.q3 += 0.03;
    other.y.iter_mut().for_each(|v| *v = 20.0);
    all.insert(0, other);
    let r = result(&panel, &all);
    assert_eq!(
        (ion(&r, 0, 0).trace, r.flags.as_slice()),
        (Some(1), &[GroupFlag::SeveralTraces][..])
    );
    // the same masses scheduled again outside the window are another peptide
    let mut later = all[1].clone();
    later.t.iter_mut().for_each(|t| *t += 20.0);
    all[0] = later;
    let r = result(&panel, &all);
    assert_eq!(
        (ion(&r, 0, 0).trace, r.flags.as_slice()),
        (Some(1), &[][..])
    );
}

#[test]
fn prm_scans_give_the_same_answer_as_the_traces_they_were_made_from() {
    let panel = Panel::parse(&list()).unwrap();
    let srm = run(&panel, |_, _, _| ());
    let mut c = Collector::new(&panel.targets(), 10.0);
    for k in 0..srm[0].t.len() {
        for (ch, part) in srm.chunks(3).enumerate() {
            // a foreign peak 40 ppm away stays out
            let mut peaks: Vec<(f64, f64)> = part.iter().map(|t| (t.q3, t.y[k])).collect();
            peaks.push((part[0].q3 * (1.0 + 40e-6), 1e6));
            peaks.sort_by(|a, b| a.0.total_cmp(&b.0));
            let (mz, y): (Vec<f64>, Vec<f64>) = peaks.into_iter().unzip();
            let target = panel.groups[0].channels[ch].mz + 0.2;
            c.scan(srm[0].t[k], target, (target - 0.7, target + 0.7), &mz, &y);
        }
    }
    let p = Params::default();
    let made = RunTraces::Prm(c.finish());
    assert_eq!(RunTraces::unpack(&made.pack()).unwrap(), made);
    let (traces, places) = place(&panel, made, &p);
    let r = measure(&panel, &traces, &places, &p).remove(0);
    let want = result(&panel, &srm);
    assert_eq!((r.peak, &r.flags), (want.peak, &want.flags));
    for i in 0..3 {
        assert_eq!(ion(&r, 0, i).area, ion(&want, 0, i).area);
    }
}

#[test]
fn a_ratio_outside_the_standards_is_told() {
    let points = [(0.0, 0.0), (1.0, 0.02), (10.0, 0.2), (100.0, 2.0)];
    let c = Curve::of(&points, Weight::InvX, Model::Linear).unwrap();
    assert_eq!((c.lo, c.hi, c.left_out), (1.0, 100.0, 1));
    for (ratio, amount, range) in [
        (0.01, 0.5, Range::Below),
        (1.0, 50.0, Range::Inside),
        (3.0, 150.0, Range::Above),
    ] {
        let r = c.read(ratio).unwrap();
        near(r.amount, amount, 1e-6);
        assert_eq!(r.range, range);
    }
    assert!(Curve::of(&points[..1], Weight::One, Model::Linear).is_err());
}
