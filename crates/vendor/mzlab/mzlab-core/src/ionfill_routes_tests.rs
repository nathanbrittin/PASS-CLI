//! The commands that count ions with the quantum of a level (`raw info`, `raw scan`, `raw isotopes`, `raw companions`, `raw ms2`, the sum of spectra) on
//! trap scans filled for different times: each gives the count of the scans, as with one fill time.
use super::*;

/// The scans of the window 2.5..3.0 min, and how many times the ions of a scan filled for `REF` each holds.
fn held(times: [f64; 3], count: impl Fn(usize) -> f64) -> f64 {
    let inside = |i: &usize| (2.5..=3.0).contains(&(1.0 + *i as f64 * 0.02));
    let of = |i: usize| count(i) * times[i % 3] / REF;
    (0..200).filter(inside).map(of).sum()
}

fn close(got: f64, want: f64, what: &str) {
    assert!(
        (got - want).abs() < 2e-3 * want.max(1.0),
        "{what}: {got} for {want}"
    );
}

fn each(f: impl Fn(&[u8], u8, [f64; 3], &str)) {
    for level in [1u8, 2] {
        for times in [[REF; 3], TIMES] {
            let what = format!("level {level}, {times:?}");
            f(&steady(level, times), level, times, &what);
        }
    }
}

fn row<'a>(v: &'a Value, key: &str, at: f64) -> &'a Value {
    let rows = v.get("rows").unwrap().arr();
    rows.iter().find(|r| num(r, key) == at).unwrap()
}

/// The quantum is the one of a stated fill time, never the step between two scans.
fn quantum(v: &Value, times: [f64; 3], what: &str) {
    let q = v.get("ion_quantum").unwrap();
    let longest = times.iter().copied().fold(0.0, f64::max);
    close(num(q, "cps"), S * REF / longest, what);
    assert_eq!(q.get("fill_ref_ms").is_some(), times == TIMES, "{what}");
}

#[test]
fn raw_info_gives_the_quantum_of_a_fill_time() {
    each(|idx, _, times, what| quantum(&ask(idx, "/api/rawinfo", ""), times, what));
}

#[test]
fn raw_scan_counts_the_bins() {
    each(|idx, level, times, what| {
        let q = format!("rt=2.5,3.0&ms_level={level}&top=0");
        let v = ask(idx, "/api/rawscan", &q);
        quantum(&v, times, what);
        close(
            num(row(&v, "bin", 250.0), "counts_net"),
            held(times, ions),
            what,
        );
        // a steady mass has no net signal
        let steady = row(&v, "bin", 190.0).get("verdict").unwrap().str();
        assert_ne!(steady, Some("peak"), "{what}");
    });
}

#[test]
fn raw_isotopes_counts_m() {
    each(|idx, level, times, what| {
        let q = format!("mz=250.3&rt=2.5,3.0&ms_level={level}");
        let v = ask(idx, "/api/rawiso", &q);
        quantum(&v, times, what);
        let m = &v.get("result").unwrap().get("ions").unwrap().arr()[0];
        close(num(m, "gross"), held(times, ions), what);
        close(num(m, "net"), held(times, ions), what);
    });
}

#[test]
fn raw_companions_counts_m() {
    each(|idx, level, times, what| {
        let q = format!("mz=250.3&rt=2.5,3.0&mz_range=140,260&ms_level={level}");
        let v = ask(idx, "/api/rawcomp", &q);
        quantum(&v, times, what);
        let m = v.get("result").unwrap().get("m").unwrap();
        close(num(m, "net"), held(times, ions), what);
    });
}

#[test]
fn raw_ms2_counts_the_products() {
    for times in [[REF; 3], TIMES] {
        let (idx, what) = (steady(2, times), format!("{times:?}"));
        let v = ask(&idx, "/api/rawms2", "op=spectrum&precursor=400&rt=2.5,3.0");
        quantum(&v, times, &what);
        close(
            num(row(&v, "bin", 250.0), "counts"),
            held(times, ions),
            &what,
        );
        let two = |i: usize| (2 + i % 5) as f64;
        close(
            num(row(&v, "bin", 190.0), "counts"),
            held(times, two),
            &what,
        );
        let v = ask(
            &idx,
            "/api/rawms2",
            "op=xic&precursor=400&product=250.3&rt=2.5,3.0",
        );
        quantum(&v, times, &what);
        close(
            num(row(&v, "mz", 250.3), "counts_net"),
            held(times, ions),
            &what,
        );
    }
}

#[test]
fn a_summed_spectrum_counts_its_ions_and_no_fill_time_changes_them() {
    each(|idx, level, times, what| {
        let all = |i: usize| ions(i) + (1 + i % 3) as f64 + (2 + i % 5) as f64;
        for fill in ["", "&fill_ms=20"] {
            let q = format!("rt0=2.5&rt1=3.0&level={level}{fill}");
            let v = ask(idx, "/api/specsum", &q);
            quantum(&v, times, what);
            close(num(&v, "ions_by_quantum"), held(times, all), what);
            assert_eq!(v.get("ions"), Some(&Value::Null), "{what}{fill}");
            let note = v.get("fill_time").unwrap().get("note").unwrap();
            assert_eq!(note.str(), Some(crate::specsum::STEP_COUNTS));
        }
    });
}

/// Scans that do not all state their time: no count in any of them.
#[test]
fn no_command_counts_where_a_fill_time_is_missing() {
    let idx = file(2, |i| (i % 7 > 0).then(|| DYNAMIC[i % 5]));
    let (win, level) = ("rt=2.5,3.0", "ms_level=2");
    for (path, q) in [
        ("/api/rawinfo", String::new()),
        ("/api/rawscan", format!("{win}&{level}")),
        ("/api/rawiso", format!("mz=250.3&{win}&{level}")),
        ("/api/rawcomp", format!("mz=250.3&{win}&{level}")),
        ("/api/rawms2", format!("op=spectrum&precursor=400&{win}")),
        ("/api/specsum", "rt0=2.5&rt1=3.0&level=2".into()),
    ] {
        let v = ask(&idx, path, &q);
        let cps = v.get("ion_quantum").unwrap().get("cps");
        assert_eq!(cps, Some(&Value::Null), "{path}");
    }
}
