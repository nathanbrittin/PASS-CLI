//! Which windows of a frame are joined, on invented windows.
use super::*;

/// The windows of frame `frame`: `(first scan, end, centre, width)`.
fn frame(frame: usize, windows: &[(u32, u32, f64, f64)]) -> Vec<Desc> {
    let row = |(k, &(a, b, mz, width)): (usize, &(u32, u32, f64, f64))| Desc {
        frame,
        scan: vec![(a, b)],
        livello: 2,
        names: Some(Box::new((
            format!("frame={} window={}", frame + 1, k + 1),
            String::new(),
        ))),
        iso: Some(Window {
            scan: (a, b),
            mz,
            width,
            ce: 20.0 + k as f64,
        }),
        precursor: None,
        load: None,
        mz_prec: Some(mz),
    };
    windows.iter().enumerate().map(row).collect()
}

fn moving(n: u32, step: f64) -> Vec<(u32, u32, f64, f64)> {
    let row = |k: u32| (k, k + 1, 900.0 - step * f64::from(k), 24.0);
    (0..n).map(row).collect()
}

#[test]
fn neighbours_of_a_moving_window_are_joined_within_half_its_width() {
    let mut d = frame(0, &moving(30, 1.0));
    d.extend(frame(1, &moving(30, 1.0)));
    assert_eq!(join(&mut d), Some((60, 6)));
    assert_eq!((d[0].id(), d[0].frame), ("frame=1 window=1-12", 0));
    assert_eq!((d[3].id(), d[3].frame), ("frame=2 window=1-12", 1));
    assert_eq!(d[2].id(), "frame=1 window=25-30");
    let w = d[0].iso.unwrap();
    // centres 889 to 900, 24 wide
    assert_eq!((w.mz, w.width, w.ce), (894.5, 35.0, 25.5));
    assert_eq!((w.scan, d[0].scan.clone()), ((0, 12), vec![(0, 12)]));
    assert_eq!(d[0].mz_prec, Some(894.5));
    // an ion nearer to the middle of this window than to the next one was isolated in all of its scans
    let next = d[1].iso.unwrap().mz;
    let ion = (w.mz + next) / 2.0;
    assert!((0..12).all(|k| (900.0 - f64::from(k) - ion).abs() <= 12.0));
    // no scan is lost
    let scans = |d: &[Desc]| d.iter().map(|x| x.scan[0].1 - x.scan[0].0).sum::<u32>();
    assert_eq!(scans(&d), 60);
}

#[test]
fn other_windows_stay_as_they_are() {
    let plain = |windows: &[(u32, u32, f64, f64)]| {
        let mut d = frame(0, windows);
        let ids: Vec<String> = d.iter().map(|x| x.id().to_string()).collect();
        assert_eq!(join(&mut d), None);
        assert_eq!(
            d.iter().map(|x| x.id().to_string()).collect::<Vec<_>>(),
            ids
        );
    };
    // side by side, overlapping by half, with a gap on the ramp, of two widths
    plain(&[(0, 300, 900.0, 25.0), (300, 600, 875.0, 25.0)]);
    plain(&[(0, 300, 900.0, 25.0), (300, 600, 887.5, 25.0)]);
    plain(&[(0, 10, 900.0, 25.0), (20, 30, 899.0, 25.0)]);
    plain(&[(0, 10, 900.0, 25.0), (10, 20, 899.0, 30.0)]);
    // the precursors of a DDA-PASEF frame can lie near by chance
    let mut d = frame(0, &moving(5, 1.0));
    for x in &mut d {
        x.names = Some(Box::new((
            x.id().replace("window", "precursor"),
            String::new(),
        )));
    }
    assert_eq!(join(&mut d), None);
}
