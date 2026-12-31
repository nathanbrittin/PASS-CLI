//! Reads invented experiments: traces, sweeps, resumed, stopped, cut and damaged runs.
#[allow(dead_code)]
#[path = "fixture.rs"]
mod fixture;

use super::*;
use fixture::{env, parked, scn, Data, Scan as Written};

const GAUGE: Written = Written {
    name: "",
    over: "none",
    input: "vacuum",
    range: [0.4, 0.4, 0.01],
};
const SWEEP: Written = Written {
    name: "",
    over: "mass",
    input: "SEM",
    range: [10.0, 11.0, 0.25],
};

fn members(files: &[(&str, Vec<u8>)]) -> FileSet {
    let file = |(name, b): &(&str, Vec<u8>)| Member {
        name: (*name).into(),
        dim: b.len() as u64,
        data: Box::new(b.clone()),
        sha1: None,
    };
    FileSet {
        members: files.iter().map(file).collect(),
    }
}

fn opened(files: &[(&str, Vec<u8>)]) -> Result<Box<dyn Reader>> {
    let mut fs = members(files);
    assert_eq!(recognize(&mut fs), Fiducia::Si);
    open(fs, &Limits::sito())
}

fn run(scans: &[Written], d: &Data) -> Box<dyn Reader> {
    opened(&[
        ("a.exp", d.exp.clone()),
        ("a.DAT", d.dat.clone()),
        ("a.scn", scn(7, scans)),
        ("a.env", env()),
    ])
    .unwrap()
}

fn traces(r: &mut dyn Reader) -> Vec<Chromatogram> {
    let ids = r.chromatograms(0).unwrap();
    let all = ids.iter().map(|c| r.chromatogram(0, &c.id).unwrap());
    all.collect()
}

fn three_cycles() -> Data {
    let mut d = Data::default().mark();
    for k in 0..3 {
        let t = f64::from(k) * 6000.0;
        let y = f64::from(k);
        d = d.cycle(&[(t + 600.0, &[y + 0.1]), (t + 1200.0, &[y + 0.2])]);
    }
    d
}

#[test]
fn parked_scans_are_traces_with_their_own_clock_across_a_resume() {
    let d = Data::default()
        .mark()
        .cycle(&[(600.0, &[1e-9]), (1200.0, &[2e-9]), (1800.0, &[3e-6])])
        .mark()
        .cycle(&[(6600.0, &[4e-9]), (7200.0, &[5e-9]), (7800.0, &[6e-6])]);
    for version in [6, 7] {
        let mut r = opened(&[
            ("a.dat", d.dat.clone()),
            (
                "a.scn",
                scn(version, &[parked("Neon", 20.0), parked("21", 21.0), GAUGE]),
            ),
            ("a.env", env()),
        ])
        .unwrap();
        let t = traces(&mut *r);
        let ids: Vec<&str> = t.iter().map(|t| t.id.as_str()).collect();
        assert_eq!(
            ids,
            [
                "SIM SIC Q1=20 channel=1 dwell=250 polarity=positive name=Neon",
                "SIM SIC Q1=21 channel=2 dwell=250 polarity=positive",
                "vacuum channel=3",
            ]
        );
        assert_eq!(t[0].q1, Some(20.0));
        assert_eq!(t[0].time, [0.01, 0.11]);
        assert_eq!(t[1].intensity, [2e-9, 5e-9]);
        assert_eq!((t[2].kind, t[2].unit.as_str()), (ChromKind::Analog, "torr"));
        assert!(!r.losses(0).unwrap().partial());
    }
}

#[test]
fn the_document_has_the_instrument_the_date_and_the_settings_of_the_mode() {
    let mut r = run(&[parked("", 20.0), parked("", 21.0)], &three_cycles());
    let m = r.method(0).unwrap();
    for part in [
        "2020-01-02T03:04:05Z",
        "HAL invented",
        "Hiden Analytical",
        "25 uA",
        "-90",
        "dwell 250 ms, settle 200%",
    ] {
        assert!(m.contains(part), "{part} not in {m}");
    }
    assert!(!m.contains("\"0 uA\""), "{m}");
}

#[test]
fn a_sweep_is_a_spectrum_for_each_cycle_and_a_short_one_says_so() {
    let d = Data::default()
        .mark()
        .cycle(&[(600.0, &[1.0, 2.0, 5.0, 2.0, 1.0])])
        .cycle(&[(6600.0, &[1.0, 3.0])]);
    let mut r = run(&[SWEEP], &d);
    assert_eq!(r.index(0).unwrap().len(), 2);
    let s = r.scan(0, 0).unwrap();
    assert_eq!(s.mz, [10.0, 10.25, 10.5, 10.75, 11.0]);
    assert_eq!(s.intensity, [1.0, 2.0, 5.0, 2.0, 1.0]);
    assert_eq!((s.rt, s.polarity, s.profile), (0.01, 1, true));
    assert_eq!(r.scan(0, 1).unwrap().mz, [10.0, 10.25]);
    let said = r.scan_header(0, 1).unwrap();
    assert!(said.iter().any(|f| f.valore == "2 of 5"));
    assert!(!r.losses(0).unwrap().partial());
}

#[test]
fn a_run_stopped_inside_a_cycle_loses_nothing() {
    let d = three_cycles().cycle(&[(18_600.0, &[9.0]), (18_000.0, &[])]);
    let mut r = run(&[parked("", 20.0), parked("", 21.0)], &d);
    let t = traces(&mut *r);
    assert_eq!((t[0].time.len(), t[1].time.len()), (4, 3));
    assert!(!r.losses(0).unwrap().partial());
}

#[test]
fn a_damaged_part_is_passed_and_the_scans_stay_in_step() {
    let whole = three_cycles();
    let mut d = three_cycles();
    // a block is 46 bytes: the second of the first cycle and the first of the next one
    d.dat[5 + 46..5 + 3 * 46].fill(0);
    let cycles = dat::cycles(&d.exp).0;
    assert_eq!(cycles, dat::cycles(&whole.exp).0);
    let w = dat::walk(&d.dat, 2, &cycles);
    assert_eq!(w.lost, 3);
    let places: Vec<usize> = w.blocks.iter().map(|b| b.scan).collect();
    assert_eq!(places, [0, 0, 1]);
    let mut r = run(&[parked("", 20.0), parked("", 21.0)], &d);
    assert_eq!(traces(&mut *r)[1].intensity, [2.2]);
    assert!(r.losses(0).unwrap().partial());
}

#[test]
fn a_cut_file_keeps_what_comes_before() {
    let mut d = three_cycles();
    d.dat.truncate(5 + 3 * 46 + 20);
    assert_eq!(dat::walk(&d.dat, 2, &dat::cycles(&d.exp).0).lost, 3);
    let mut r = run(&[parked("", 20.0), parked("", 21.0)], &d);
    let t = traces(&mut *r);
    assert_eq!((t[0].intensity.len(), t[1].intensity.len()), (2, 1));
    assert!(r.losses(0).unwrap().partial());
}

#[test]
fn without_a_scan_list_that_agrees_the_channels_have_no_mass() {
    let d = three_cycles();
    for list in [Vec::new(), scn(7, &[parked("", 20.0)])] {
        let mut r = opened(&[
            ("a.dat", d.dat.clone()),
            ("a.exp", d.exp.clone()),
            ("a.scn", list),
        ])
        .unwrap();
        let t = traces(&mut *r);
        assert_eq!(t[1].id, "Channel 2");
        assert_eq!((t[1].q1, t[1].intensity.len()), (None, 3));
        assert!(r.method(0).unwrap().contains("no mass is known"));
    }
}

#[test]
fn files_that_cannot_be_read_alone_are_refused_by_name() {
    let d = three_cycles();
    for (name, b) in [
        ("a.dat", d.dat),
        ("a.exp", d.exp),
        ("a.scn", scn(6, &[parked("", 20.0)])),
        ("a.env", env()),
    ] {
        let e = opened(&[(name, b)]).err().unwrap();
        assert_eq!(e.key, "err.file.massoftSet", "{name}");
        let missing = if name == "a.dat" { ".scn" } else { ".dat" };
        assert!(e.to_string().contains(missing), "{e}");
    }
}

#[test]
fn a_clock_that_goes_back_is_said_and_the_order_is_kept() {
    let d = Data::default()
        .mark()
        .cycle(&[(6000.0, &[1.0])])
        .mark()
        .cycle(&[(600.0, &[2.0])]);
    let mut r = run(&[parked("", 20.0)], &d);
    assert_eq!(traces(&mut *r)[0].time, [0.1, 0.01]);
    assert!(r.method(0).unwrap().contains("the time goes back"));
}

#[test]
fn cycles_that_the_program_wrote_over_are_counted() {
    let mut d = three_cycles();
    let row = d.exp[105..210].to_vec();
    d.exp.splice(210..210, row);
    let mut r = run(&[parked("", 20.0), parked("", 21.0)], &d);
    assert_eq!(traces(&mut *r)[0].intensity, [0.1, 1.1, 2.1]);
    assert!(!r.losses(0).unwrap().partial());
    let m = r.method(0).unwrap();
    assert!(m.contains("1 or more written over"), "{m}");
}

#[test]
fn a_sweep_cut_in_the_middle_keeps_its_first_points() {
    let [(_, dat), (_, list), (_, exp), _] = fixture::experiment("a");
    for (cut, points) in [(0, 5), (12, 3), (32, 1), (40, 0)] {
        let b = dat[..dat.len() - cut].to_vec();
        let files = [
            ("a.dat", b),
            ("a.scn", list.clone()),
            ("a.exp", exp.clone()),
        ];
        let mut r = opened(&files).unwrap();
        let sweeps = r.index(0).unwrap().len();
        assert_eq!(sweeps, if points > 0 { 3 } else { 2 }, "{cut}");
        if points > 0 {
            assert_eq!(r.scan(0, 2).unwrap().mz.len(), points);
        }
        assert_eq!(r.losses(0).unwrap().partial(), cut > 0, "{cut}");
    }
}

#[test]
fn no_cut_of_any_file_panics() {
    let d = three_cycles();
    let list = scn(7, &[parked("Neon", 20.0), parked("", 21.0)]);
    let whole = [d.dat, d.exp, list, env()];
    for k in 0..4 {
        for n in 0..whole[k].len() {
            let mut cut = whole.clone();
            cut[k].truncate(n);
            let _ = read(&cut[0], &cut[1], &cut[2], &cut[3], &Limits::sito());
        }
    }
}
