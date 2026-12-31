//! The chromatograms of a `.xms` file: the TIC and the base peak of its spectra (of an MRM run, the total of each cycle), and one for each transition or single ion.
//! The segments of a scheduled method list the same transition again and again: it is one chromatogram, whatever segment measured it.

use super::scans::Scan;
use mzlab_core::mzml::{ChromKind, Chromatogram};

pub const UNITS: &str = "number of detector counts";

struct Series<'a> {
    first: &'a Scan,
    /// How many times its segments had listed this transition before.
    again: usize,
    time: Vec<f64>,
    intensity: Vec<f64>,
}

fn chromatogram(id: String, kind: ChromKind, points: (Vec<f64>, Vec<f64>)) -> Chromatogram {
    Chromatogram {
        index: 0,
        id,
        kind,
        q1: None,
        q3: None,
        unit: UNITS.into(),
        time: points.0,
        intensity: points.1,
    }
}

/// `SRM SIC Q1=222 Q3=136.1 ce=20 polarity=positive`, as the other readers name a transition; ` transition=2` when the method lists it twice in a segment.
fn id(s: &Series) -> String {
    let mut out = match s.first.single() {
        Some((Some(q1), Some(q3))) => {
            let ce = s.first.event.energy;
            let ce = ce.map_or(String::new(), |v| format!(" ce={v}"));
            format!("SRM SIC Q1={q1} Q3={q3}{ce}")
        }
        Some((Some(q), _)) | Some((_, Some(q))) => format!("SIC {q}"),
        _ => String::new(),
    };
    out.push_str(match s.first.event.polarity {
        1 => " polarity=positive",
        -1 => " polarity=negative",
        _ => "",
    });
    if s.again > 0 {
        out.push_str(&format!(" transition={}", s.again + 1));
    }
    out
}

/// Two scans that measured the same.
fn alike(a: &Scan, b: &Scan) -> bool {
    let energy = |s: &Scan| s.event.energy.filter(|_| s.level() == 2);
    (a.q1, a.q3, a.event.polarity) == (b.q1, b.q3, b.event.polarity) && energy(a) == energy(b)
}

/// One chromatogram for each transition or ion of `singles`, in the order the run measured them first.
fn series(singles: &[Scan]) -> Vec<Series<'_>> {
    let mut out: Vec<Series> = Vec::new();
    // the series of each event of the segment being read, by its place
    let mut now: Vec<Option<usize>> = Vec::new();
    let mut segment = None;
    for s in singles {
        if segment != Some(s.segment) {
            segment = Some(s.segment);
            now.clear();
        }
        let place = usize::from(s.place);
        if now.len() <= place {
            now.resize(place + 1, None);
        }
        let held = now[place].filter(|&i| alike(out[i].first, s));
        let i = held.unwrap_or_else(|| {
            let same: Vec<usize> = (0..out.len()).filter(|&i| alike(out[i].first, s)).collect();
            let free = same.iter().find(|i| !now.contains(&Some(**i)));
            free.copied().unwrap_or_else(|| {
                out.push(Series {
                    first: s,
                    again: same.len(),
                    time: Vec::new(),
                    intensity: Vec::new(),
                });
                out.len() - 1
            })
        });
        now[place] = Some(i);
        out[i].time.push(s.time);
        out[i].intensity.push(s.total);
    }
    out
}

/// The total of each cycle of the events, at the time of its first one.
fn cycles(singles: &[Scan]) -> (Vec<f64>, Vec<f64>) {
    let (mut time, mut total) = (Vec::new(), Vec::new());
    let mut last: Option<(u16, u16)> = None;
    for s in singles {
        match (last, total.last_mut()) {
            (Some((segment, place)), Some(t)) if segment == s.segment && place < s.place => {
                *t += s.total;
            }
            _ => {
                time.push(s.time);
                total.push(s.total);
            }
        }
        last = Some((s.segment, s.place));
    }
    (time, total)
}

/// Every chromatogram of the run: `spectra` and `singles` are its scans.
pub fn all(spectra: &[Scan], singles: &[Scan]) -> Vec<Chromatogram> {
    let level = spectra.iter().map(Scan::level).min();
    let of = |value: fn(&Scan) -> f64| {
        let own = spectra.iter().filter(|s| Some(s.level()) == level);
        own.map(|s| (s.time, value(s))).unzip()
    };
    let mut out = match level {
        Some(_) => vec![
            chromatogram("TIC".into(), ChromKind::Tic, of(|s| s.total)),
            chromatogram("BPC".into(), ChromKind::Bpc, of(|s| s.top)),
        ],
        None => vec![chromatogram("TIC".into(), ChromKind::Tic, cycles(singles))],
    };
    out.extend(series(singles).into_iter().map(|s| {
        let (q1, q3) = s.first.single().unwrap_or_default();
        let id = id(&s);
        let srm = q1.is_some() && q3.is_some();
        Chromatogram {
            q1: q1.or(q3),
            q3: q3.filter(|_| srm),
            ..chromatogram(
                id,
                if srm { ChromKind::Srm } else { ChromKind::Sic },
                (s.time, s.intensity),
            )
        }
    }));
    for (i, c) in out.iter_mut().enumerate() {
        c.index = i;
    }
    out
}
