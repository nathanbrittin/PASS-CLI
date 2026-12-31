//! The analog traces of the LC: `_CHROMS.INF` lists them and `_CHROnnn.DAT` holds the points (pressure, flow, gradient, temperatures, a UV wavelength). What a copy lost of them is
//! told: a member that is not there or is cut, a list shorter than the members, points whose time is out of order. The traces of a run are logged together and end within one step of
//! each other in the real folders, so a trace that ends earlier than the others is told. The scans say nothing about it: a whole run can go on after the log of the pump.

use super::folder::{base, f32_at, text, Folder};
use mzlab_core::error::Result;
use mzlab_core::mzml::{ChromKind, Chromatogram};
use mzlab_core::pressure_unit::pascal_per;
use mzlab_core::sortc::SortC as _;

const CHROMS_INF: &str = "_CHROMS.INF";
const HEADER: usize = 128;
const RECORD_INF: usize = 85;
const RECORD_DAT: usize = 8;

/// One analog trace: `_CHROMS.INF` record `n - 1` is the file `_CHROnnn.DAT`.
#[derive(Debug, Clone)]
pub(super) struct Analog {
    pub(super) n: u32,
    pub(super) name: String,
    pub(super) units: String,
    /// Counts of the file in one unit (1000000 for a wavelength in AU, 1 for the others seen).
    pub(super) scale: f64,
    /// The text after the name, as the file wrote it (`$CC$,scale,type,low,high,units`).
    pub(super) raw_value: String,
    /// Its record in the list is blank or stops before the units: the name, the scale or the unit are not the ones of the run.
    pub(super) unnamed: bool,
}

fn member(n: u32) -> String {
    format!("_CHRO{n:03}.DAT")
}

/// The trace number of a member called as `member` calls it (case ignored).
fn number(file: &str) -> Option<u32> {
    let k = file.get(5..)?.split('.').next()?.parse().ok()?;
    member(k).eq_ignore_ascii_case(file).then_some(k)
}

/// The analog traces `_CHROMS.INF` lists (none when the folder has no `_CHROMS.INF`); a list that is there and cannot be read leaves the traces out, with the notice that says so.
/// A list shorter than the trace members that hold points is told too: a trace without its record has no name and no unit.
pub(super) fn analog(c: &mut Folder) -> (Vec<Analog>, Option<String>) {
    let Ok(v) = listed(c) else {
        return (
            Vec::new(),
            Some(format!("{CHROMS_INF} unreadable: analog traces left out")),
        );
    };
    // the members that are there, not a count up to the first gap: a copy may have lost some of them too
    let mut extra: Vec<&str> = (c.fs.members.iter())
        .filter(|m| m.dim >= (HEADER + RECORD_DAT) as u64)
        .map(|m| base(&m.name))
        .filter(|m| number(m).is_some_and(|k| k as usize > v.len()))
        .collect();
    extra.sortc();
    let note = (!extra.is_empty()).then(|| {
        let list = if c.search(CHROMS_INF).is_some() {
            format!("{CHROMS_INF} lists {} analog traces", v.len())
        } else {
            format!("{CHROMS_INF} missing")
        };
        format!("{list}, left out: {}", extra.join(", "))
    });
    let blank: Vec<String> = (v.iter().filter(|a| a.unnamed).map(|a| a.n.to_string())).collect();
    let blank = (!blank.is_empty()).then(|| {
        let which = blank.join(", ");
        format!("{CHROMS_INF} damaged: no name, scale or unit for analog traces {which}")
    });
    let notes: Vec<String> = note.into_iter().chain(blank).collect();
    (v, (!notes.is_empty()).then(|| notes.join("; ")))
}

fn listed(c: &mut Folder) -> Result<Vec<Analog>> {
    let Some(b) = c.read(CHROMS_INF)? else {
        return Ok(Vec::new());
    };
    let n = b.len().saturating_sub(HEADER) / RECORD_INF;
    c.limits.ok_entries(n as u64)?;
    Ok((0..n)
        .map(|i| {
            let r = &b[HEADER + i * RECORD_INF..HEADER + (i + 1) * RECORD_INF];
            let mut fields = r[4..].split(|&x| x == 0);
            let name = text(fields.next().unwrap_or(&[])).trim().to_string();
            let raw_value = text(fields.next().unwrap_or(&[])).trim().to_string();
            let p: Vec<&str> = raw_value.split(',').collect();
            Analog {
                n: i as u32 + 1,
                unnamed: name.is_empty() || p.len() < 6,
                name,
                units: p.get(5).map_or(String::new(), |u| u.trim().to_string()),
                scale: p
                    .get(1)
                    .and_then(|s| s.trim().parse().ok())
                    .filter(|x: &f64| x.is_finite() && *x > 0.0)
                    .unwrap_or(1.0),
                raw_value,
            }
        })
        .collect())
}

fn analog_kind(a: &Analog) -> ChromKind {
    let n = a.name.to_ascii_lowercase();
    if n.contains("pressure") {
        ChromKind::Pressure
    } else if a.units.eq_ignore_ascii_case("AU") || n.contains(" nm") {
        ChromKind::Pda
    } else {
        ChromKind::Analog
    }
}

/// The points of one trace whose time is in order, how many were not, and whether the file ends inside a point.
struct Points {
    time: Vec<f64>,
    intensity: Vec<f64>,
    damaged: usize,
    partial: bool,
}

fn points(c: &mut Folder, a: &Analog) -> Result<Option<Points>> {
    let file = member(a.n);
    let Some(b) = c.read(&file)? else {
        return Ok(None);
    };
    if b.len() < HEADER {
        return Err(super::cuts::in_file(c, "err.file.folderDamaged", &file));
    }
    let n = (b.len() - HEADER) / RECORD_DAT;
    c.limits.ok_entries(n as u64)?;
    // the first point can be at 0 minutes, in a trace that goes on
    let goes_on = b
        .get(HEADER + RECORD_DAT..)
        .is_some_and(|r| f32_at(r, 0) != 0.0);
    let finite: Vec<(f64, f64)> = b[HEADER..]
        .chunks_exact(RECORD_DAT)
        .map(|r| (f64::from(f32_at(r, 0)), f64::from(f32_at(r, 4)) / a.scale))
        .enumerate()
        .filter(|(i, (t, v))| t.is_finite() && v.is_finite() && !blank(*i == 0 && goes_on, *t, *v))
        .map(|(_, p)| p)
        .collect();
    let kept = in_order(&finite);
    Ok(Some(Points {
        damaged: n - kept.len(),
        partial: !(b.len() - HEADER).is_multiple_of(RECORD_DAT),
        time: kept.iter().map(|p| p.0).collect(),
        intensity: kept.iter().map(|p| p.1).collect(),
    }))
}

/// Whether point (t, v) is in the part of the file that was never written: a time of 0 when it is not the `first` one, or a value of which only the low bytes are there.
fn blank(first: bool, t: f64, v: f64) -> bool {
    let none = |x: f64| x.abs() < 1e-30;
    (none(t) && !first) || (v != 0.0 && none(v))
}

/// The longest run of points whose times never go back: one damaged time leaves out its own point only. A last time farther away than the whole trace before it is damaged too.
fn in_order(p: &[(f64, f64)]) -> Vec<(f64, f64)> {
    let mut kept = p.to_vec();
    if p.windows(2).any(|w| w[1].0 < w[0].0) {
        // ends[l]: the point with the smallest time that ends a run of l + 1 points
        let mut ends: Vec<usize> = Vec::new();
        let mut before = vec![usize::MAX; p.len()];
        for (i, x) in p.iter().enumerate() {
            let l = ends.partition_point(|&e| p[e].0 <= x.0);
            if l > 0 {
                before[i] = ends[l - 1];
            }
            if l == ends.len() {
                ends.push(i);
            } else {
                ends[l] = i;
            }
        }
        kept.clear();
        let mut at = ends.last().copied().unwrap_or(usize::MAX);
        while let Some(x) = p.get(at) {
            kept.push(*x);
            at = before[at];
        }
        kept.reverse();
    }
    if matches!(kept[..], [first, _, .., near, last] if last.0 - near.0 > near.0 - first.0) {
        kept.pop();
    }
    kept
}

/// The last time of a trace and its typical step.
fn end_of(p: &Points) -> Option<(f64, f64)> {
    let n = p.time.len();
    (n > 1).then(|| (p.time[n - 1], (p.time[n - 1] - p.time[0]) / (n - 1) as f64))
}

/// The traces `list` of the folder as chromatograms from place `first` on, and the notices of what is lost of them.
pub(super) fn traces(
    c: &mut Folder,
    list: &[Analog],
    first: usize,
) -> (Vec<Chromatogram>, Vec<String>) {
    let (mut out, mut gone, mut notices, mut read) =
        (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    for a in list {
        match points(c, a) {
            Ok(Some(p)) => read.push((a, p)),
            Ok(None) => notices.push(format!(
                "analog trace {} ({}): {} missing",
                a.n,
                a.name,
                member(a.n)
            )),
            Err(_) => gone.push(format!("{} ({})", a.n, a.name)),
        }
    }
    if !gone.is_empty() {
        notices.push(format!(
            "{} analog traces unreadable, left out: {}",
            gone.len(),
            gone.join(", ")
        ));
    }
    let longest = read
        .iter()
        .filter_map(|(_, p)| end_of(p))
        .fold((0.0, 0.0), |m, e| if e.0 > m.0 { e } else { m });
    let whole_end = longest.0;
    for (a, p) in read {
        let mut why = Vec::new();
        let end = end_of(&p);
        let early = end.map_or(whole_end > 0.0, |(t, step)| {
            whole_end - t > (3.0 * step.max(longest.1)).max(0.01 * whole_end)
        });
        let t = p.time.last().copied().unwrap_or(0.0);
        if p.partial {
            why.push(format!("cut inside a point after {t:.2} min"));
        }
        if early {
            why.push(format!(
                "ends at {t:.2} min, the longest at {whole_end:.2} min"
            ));
        }
        if p.damaged > 0 {
            why.push(format!("{} damaged points left out", p.damaged));
        }
        if !why.is_empty() {
            notices.push(format!(
                "analog trace {} ({}): {}",
                a.n,
                a.name,
                why.join(", ")
            ));
        }
        let kind = analog_kind(a);
        let (mut unit, mut intensity) = (a.units.clone(), p.intensity);
        if let (ChromKind::Pressure, Some(k)) = (kind, pascal_per(&unit)) {
            intensity.iter_mut().for_each(|y| *y *= k);
            unit = "pascal".into();
        }
        out.push(Chromatogram {
            index: first + out.len(),
            id: a.name.clone(),
            kind,
            q1: None,
            q3: None,
            unit,
            time: p.time,
            intensity,
        });
    }
    (out, notices)
}
