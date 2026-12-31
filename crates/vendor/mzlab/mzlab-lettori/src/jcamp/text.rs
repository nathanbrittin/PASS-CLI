//! The labels `##NAME=value`, the blocks and the points of a labelled text file.

use super::lines::Lines;
use crate::exchange::looks_profile;
use mzlab_core::error::{Error, Result};
use mzlab_core::idxread::ReadAt;
use mzlab_core::readers::Limits;

/// The most labels kept of a file, and the longest value.
const LABELS_MAX: usize = 400;
const VALUE_MAX: usize = 4096;
/// The labels under which the points stand (`DATA` is the one of MassCenter).
const POINTS: [&str; 5] = ["DATA", "XYDATA", "XYPOINTS", "PEAKTABLE", "DATATABLE"];

/// The labels that belong to one spectrum of a block with several (the pages of an LC-MS or GC-MS run): they do not pass to the next one.
const OF_ONE: [&str; 5] = ["NPOINTS", "RETENTIONTIME", "SCANNUMBER", "PAGE", "TIC"];

/// A label with its value; `key` is the name as JCAMP-DX compares it: capitals only, no spaces, `-`, `/` or `_`, and without the dot of the mass spectrometry labels.
#[derive(Clone, Debug)]
pub(super) struct Label {
    pub(super) name: String,
    pub(super) key: String,
    pub(super) value: String,
}

/// The value of `key` nearest the end of `labels`: a label given again replaces the one before.
pub(super) fn value<'a>(labels: &'a [Label], key: &str) -> Option<&'a str> {
    let l = labels.iter().rev().find(|l| l.key == key)?;
    Some(l.value.as_str()).filter(|v| !v.is_empty())
}

/// The text of a line: UTF-8, else one character per byte.
fn decode(b: &[u8]) -> String {
    match std::str::from_utf8(b) {
        Ok(t) => t.to_string(),
        Err(_) => b.iter().map(|&c| char::from(c)).collect(),
    }
}

/// `##NAME=value` of a line, if it is one; `##END` with no `=` is one too. `$$` starts a comment.
fn label(line: &[u8]) -> Option<Label> {
    let line = line.trim_ascii_start().strip_prefix(b"##")?;
    let t = decode(&line[..line.len().min(VALUE_MAX)]);
    let t = t.split("$$").next().unwrap_or_default();
    let (name, value) = t.split_once('=').unwrap_or((t, ""));
    let name = name.trim();
    let key: String = name
        .strip_prefix('.')
        .unwrap_or(name)
        .chars()
        .filter(|c| !matches!(c, ' ' | '-' | '/' | '_'))
        .map(|c| c.to_ascii_uppercase())
        .collect();
    Some(Label {
        name: name.into(),
        key,
        value: value.trim().into(),
    })
}

/// Does the file start as one of these, whatever comes before the first label (a byte order mark, comments, empty lines)?
pub(super) fn starts(head: &[u8]) -> bool {
    head.split(|b| matches!(b, b'\n' | b'\r'))
        .map(|l| l.strip_prefix(b"\xEF\xBB\xBF").unwrap_or(l).trim_ascii())
        .find(|l| !l.is_empty() && !l.starts_with(b"$$"))
        .and_then(label)
        .is_some_and(|l| matches!(l.key.as_str(), "TITLE" | "JEOLDX" | "JCAMPDX"))
}

/// The points of a spectrum as they are read, one line at a time.
#[derive(Default)]
struct Points {
    mz: Vec<f64>,
    intensity: Vec<f32>,
    /// An m/z whose intensity has not come yet.
    pending: Option<f64>,
    /// The points end at something that is not a number.
    stopped: bool,
}

impl Points {
    fn line(&mut self, line: &[u8]) {
        let line = match line.windows(2).position(|w| w == b"$$") {
            Some(n) => &line[..n],
            None => line,
        };
        let split = |b: &u8| b.is_ascii_whitespace() || matches!(b, b',' | b';');
        for w in line.split(split).filter(|w| !w.is_empty()) {
            if self.stopped {
                return;
            }
            // `inf` and `nan` are numbers for Rust and not here
            let number = std::str::from_utf8(w).ok().and_then(|t| t.parse().ok());
            match (number.filter(|v: &f64| v.is_finite()), self.pending) {
                (Some(y), Some(x)) => {
                    self.mz.push(x);
                    self.intensity.push(y as f32);
                    self.pending = None;
                }
                (Some(x), None) if x >= 0.0 => self.pending = Some(x),
                _ => self.stopped = true,
            }
        }
    }
}

/// One spectrum of the file.
pub(super) struct Entry {
    /// Its labels: those of its block up to its points.
    pub(super) labels: Vec<Label>,
    /// The bytes of its points.
    from: u64,
    end: u64,
    /// Fewer points than the file states, or points that end at something that is not a number.
    pub(super) partial: bool,
    pub(super) profile: bool,
    pub(super) total: f64,
    pub(super) highest: f32,
}

/// What a file holds: the spectra, and the name of the first block that is something else (`NMR SPECTRUM`).
#[derive(Default)]
pub(super) struct Contents {
    pub(super) spectra: Vec<Entry>,
    pub(super) other: Option<String>,
    /// The way the points of a mass spectrum are written, when it is not pairs.
    pub(super) form: Option<String>,
    /// Spectra left out: a factor that is not a number, or no point at all.
    pub(super) lost: usize,
}

/// Are the labels those of a mass spectrum? A file that does not say its kind has at least the unit of its masses or its scan number.
fn mass(labels: &[Label]) -> bool {
    let has =
        |k: &str, t: &str| value(labels, k).is_some_and(|v| v.to_ascii_uppercase().contains(t));
    if value(labels, "DATATYPE").is_some() {
        return has("DATATYPE", "MASS");
    }
    has("XUNITS", "M/Z") || has("DATAUNITS", "M/Z") || value(labels, "SCANNUMBER").is_some()
}

/// Are the points of the label `l` pairs of m/z and intensity: `(XY..XY)`, or MassCenter's `##DATA=` with nothing after it?
fn pairs(l: &Label) -> bool {
    let form: String = l.value.split_whitespace().collect();
    form.to_ascii_uppercase().starts_with("(XY..XY)") || (l.key == "DATA" && form.is_empty())
}

/// The spectrum whose points end at byte `end`; `None` when it cannot be used.
fn entry(labels: &[Label], from: u64, end: u64, p: Points) -> Option<Entry> {
    let stated = value(labels, "NPOINTS").and_then(|v| v.parse().ok());
    let partial = p.stopped || p.pending.is_some() || stated.is_some_and(|n: usize| p.mz.len() < n);
    let (mz, y) = ordered(labels, p.mz, p.intensity).filter(|(x, _)| !x.is_empty())?;
    Some(Entry {
        from,
        end,
        partial,
        profile: profile(labels, &mz, &y),
        total: y.iter().map(|&v| f64::from(v)).sum(),
        highest: y.iter().copied().fold(f32::MIN, f32::max),
        labels: labels.to_vec(),
    })
}

/// The `##TITLE` and the `##END` of a file. A block ends with `##END`: without it the last one was cut. A few programs never write it: a file of many blocks with
/// none says nothing, and so does one spectrum with all the points it states.
#[derive(Default)]
struct Blocks {
    titles: usize,
    ends: usize,
    closed: bool,
    /// The last label is the one of points: no spectrum was begun after them.
    points: bool,
}

impl Blocks {
    fn see(&mut self, l: &Label) {
        let key = l.key.as_str();
        self.closed = key == "END";
        self.points = POINTS.contains(&key) && pairs(l);
        self.ends += usize::from(self.closed);
        self.titles += usize::from(matches!(key, "TITLE" | "JEOLDX"));
    }

    /// Counts the last spectrum as short when the file ends inside its block.
    fn mark(&self, spectra: &mut [Entry]) {
        let one = spectra.len() == 1;
        let Some(last) = spectra.last_mut() else {
            return;
        };
        let stated = one && value(&last.labels, "NPOINTS").is_some();
        let omitted = self.points && self.ends == 0 && (self.titles > 1 || stated);
        last.partial |= !self.closed && !omitted;
    }
}

/// Reads the labels of the file, and every spectrum once: where it is and what its points say.
pub(super) fn contents(data: &mut dyn ReadAt, size: u64, limits: &Limits) -> Result<Contents> {
    let mut out = Contents::default();
    let mut labels: Vec<Label> = Vec::new();
    // the points being read, with where they start
    let mut open: Option<(u64, Points)> = None;
    let mut blocks = Blocks::default();
    let close = |out: &mut Contents, open: Option<(u64, Points)>, labels: &mut Vec<Label>, end| {
        if let Some((from, p)) = open {
            match entry(labels, from, end, p) {
                Some(e) => out.spectra.push(e),
                None => out.lost += 1,
            }
            labels.retain(|l| !OF_ONE.contains(&l.key.as_str()));
        }
    };
    Lines::new(data, 0, size).each(|at, line| {
        let Some(l) = label(line) else {
            if let Some((_, p)) = &mut open {
                p.line(line);
                if p.mz.len() as u64 * 12 > limits.byte {
                    return Err(Error::memory_budget());
                }
            } else if let Some(last) = labels.last_mut().filter(|l| l.value.len() < VALUE_MAX) {
                // a value goes on in the lines after it
                let t = decode(&line[..line.len().min(VALUE_MAX)]);
                if !t.trim().is_empty() {
                    last.value.push('\n');
                    last.value.push_str(t.trim());
                }
            }
            return Ok(());
        };
        close(&mut out, open.take(), &mut labels, at);
        blocks.see(&l);
        if matches!(l.key.as_str(), "TITLE" | "JEOLDX") {
            labels.clear();
        }
        if POINTS.contains(&l.key.as_str()) {
            if !mass(&labels) {
                let kind = value(&labels, "DATATYPE").unwrap_or("not stated");
                out.other.get_or_insert_with(|| kind.to_string());
            } else if pairs(&l) {
                limits.ok_entries(out.spectra.len() as u64 + 1)?;
                open = Some((at + line.len() as u64, Points::default()));
            } else {
                out.form.get_or_insert(l.value);
            }
        } else if labels.len() < LABELS_MAX && !l.key.starts_with("END") {
            labels.push(l);
        }
        Ok(())
    })?;
    close(&mut out, open.take(), &mut labels, size);
    blocks.mark(&mut out.spectra);
    Ok(out)
}

/// The points of a spectrum in the order of their m/z, with the factors the file gives.
pub(super) fn points(data: &mut dyn ReadAt, e: &Entry) -> Result<(Vec<f64>, Vec<f32>)> {
    let mut p = Points::default();
    Lines::new(data, e.from, e.end).each(|_, line| {
        p.line(line);
        Ok(())
    })?;
    // the factors were good when the file was opened
    Ok(ordered(&e.labels, p.mz, p.intensity).unwrap_or_default())
}

/// The points by m/z with `XFACTOR` and `YFACTOR` applied; `None` when a factor is not a number above zero.
fn ordered(labels: &[Label], mut x: Vec<f64>, mut y: Vec<f32>) -> Option<(Vec<f64>, Vec<f32>)> {
    let factor = |k: &str| match value(labels, k) {
        None => Some(1.0),
        Some(v) => v.parse().ok().filter(|f: &f64| f.is_finite() && *f > 0.0),
    };
    let (fx, fy) = (factor("XFACTOR")?, factor("YFACTOR")?);
    if fx != 1.0 {
        x.iter_mut().for_each(|v| *v *= fx);
    }
    if fy != 1.0 {
        y.iter_mut().for_each(|v| *v = (f64::from(*v) * fy) as f32);
    }
    // a library lists its peaks from the highest to the lowest
    if x.windows(2).any(|w| w[1] < w[0]) {
        let mut order: Vec<usize> = (0..x.len()).collect();
        mzlab_core::sortc::slice_by(&mut order, |&a, &b| x[a].total_cmp(&x[b]));
        x = order.iter().map(|&i| x[i]).collect();
        y = order.iter().map(|&i| y[i]).collect();
    }
    Some((x, y))
}

/// Do the points follow a profile? The labels say it, or the points do. (The label `PEAK TABLE` says nothing: programs write profiles under it.)
fn profile(labels: &[Label], x: &[f64], y: &[f32]) -> bool {
    let kind = value(labels, "DATATYPE")
        .unwrap_or_default()
        .to_ascii_uppercase();
    if kind.contains("PROFILE") || kind.contains("CONTINUOUS") {
        return true;
    }
    if kind.contains("CENTROID") || kind.contains("PEAK") || kind.contains("STICK") {
        return false;
    }
    looks_profile(x, y)
}
