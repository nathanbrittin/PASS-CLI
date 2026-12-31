//! `.icp` of the ICP-MS ChemStation (Agilent, before that HP and Yokogawa: 4500 and 7500), docs/agenti/agilent-icp.md: `DATA01.ICP` in the `.d` of a run, or on its own.
//! The header is that of a `data.ms`; a record holds a sweep over the masses, each with the time spent on it and its counts. A run in time gives a trace for each mass, a few
//! sweeps over a long list are spectra, in counts per second as the CSV of the maker's program.

use super::broken;
use crate::exchange::run::{self, About, Layout, One, Points, Run, Scan};
use crate::exchange::{by_mz, named};
use mzlab_core::agilent::info::chemstation_date;
use mzlab_core::error::{Error, Result};
use mzlab_core::idxread::ReadAt;
use mzlab_core::mzml::{ChromKind, Chromatogram};
use mzlab_core::readers::{Fiducia, FileSet, Limits, Reader, ReaderEntry, CONTRATTO};

const FORMAT: &str = "ICP-MS ChemStation";
const EXTENSIONS: [&str; 1] = [".icp"];
/// The type bytes and the kind of file, with its length before it. `acqinfo.icp`, beside the data, has another kind.
const MAGIC: &[u8] = b"\x01\x32\x00\x00\x10ICP-MS DATA";
const CPS: &str = "counts per second";

/// Pascal strings of the header.
const SAMPLE: usize = 0x18;
const COMMENT: usize = 0x56;
const OPERATOR: usize = 0x94;
const DATE: usize = 0xb2;
const INLET: usize = 0xda;
const METHOD: usize = 0xe4;
const SERIAL: usize = 0x142;
/// Where the table of the sweeps and the first sweep start, in words of two bytes counted from 1, and the number of the sweeps.
const TABLE_AT: usize = 0x104;
const FIRST_AT: usize = 0x108;
const COUNT_AT: usize = 0x116;
/// The masses of the method with their elements, up to the first sweep.
const ELEMENTS: usize = 0x2f2;
const ELEMENT: usize = 24;

/// A sweep: 24 bytes, 10 for each mass, 10 at its end.
const HEAD: usize = 24;
const MASS: usize = 10;
const TAIL: usize = 10;
/// A line of the table of the sweeps.
const ROW: usize = 20;
/// The masses are in twentieths; these quadrupoles stop before 300.
const PARTS: f64 = 20.0;
const HIGHEST: u16 = 300 * 20;

/// So many sweeps are a run in time, however many masses there are (as the later instruments, `agilent/icp.rs`).
const MANY_SWEEPS: usize = 10;

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "agilent-icp",
    contratto: CONTRATTO,
    estensioni: &EXTENSIONS,
    riconosci: recognize,
    open,
};

/// The data files of `fs`, by name.
fn data_files(fs: &mut FileSet) -> Vec<usize> {
    let named_so = |n: &str| n.to_ascii_lowercase().ends_with(EXTENSIONS[0]);
    let mut all: Vec<usize> = (0..fs.members.len())
        .filter(|&i| named_so(&fs.members[i].name))
        .collect();
    all.retain(|&i| fs.testa(i, MAGIC.len()) == MAGIC);
    mzlab_core::sortc::slice_by(&mut all, |&a, &b| {
        fs.members[a].name.cmp(&fs.members[b].name)
    });
    all
}

fn recognize(fs: &mut FileSet) -> Fiducia {
    match data_files(fs).is_empty() {
        true => Fiducia::No,
        false => Fiducia::Si,
    }
}

fn open(mut fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    let all = data_files(&mut fs);
    let i = *all.first().ok_or_else(|| fs.not_accepted())?;
    let others: Vec<String> = all[1..]
        .iter()
        .map(|&k| run::base(&fs.members[k].name).to_string())
        .collect();
    let mut file = fs.members.swap_remove(i);
    limits.fits(file.dim)?;
    let mut b = vec![0; file.dim as usize];
    file.data.read_at(0, &mut b)?;
    let (mut one, spectra) = decode(&b, limits).map_err(|e| named(e, run::base(&file.name)))?;
    for name in others {
        let what = "another data file of the run, not read".to_string();
        one.about.fields.push((what, name, false));
    }
    Ok(Run {
        id: ENTRY.id,
        not_carried: crate::not_carried::ICPCHEM,
        file,
        samples: vec![one],
        layout: Box::new(Spectra(spectra)),
    }
    .boxed())
}

struct Spectra(Vec<Points>);

impl Layout for Spectra {
    fn points(&mut self, _: &mut dyn ReadAt, _: usize, k: usize) -> Result<Points> {
        let one = self.0.get(k).cloned();
        one.ok_or_else(|| Error::new("error.badIndex").with("k", k))
    }
}

fn bytes<const N: usize>(b: &[u8], at: usize) -> Option<[u8; N]> {
    b.get(at..at.checked_add(N)?)?.try_into().ok()
}

fn u16_at(b: &[u8], at: usize) -> Option<u16> {
    bytes(b, at).map(u16::from_le_bytes)
}

fn u32_at(b: &[u8], at: usize) -> Option<u32> {
    bytes(b, at).map(u32::from_le_bytes)
}

fn f32_at(b: &[u8], at: usize) -> Option<f64> {
    bytes(b, at).map(|w| f64::from(f32::from_le_bytes(w)))
}

/// The place `at` says, in bytes.
fn place(b: &[u8], at: usize) -> Option<usize> {
    let words = u32_at(b, at)?.checked_sub(1)? as usize;
    words.checked_mul(2)
}

/// A string with its length before it.
fn pascal(b: &[u8], at: usize) -> String {
    let n = b.get(at).map_or(0, |n| usize::from(*n));
    super::latin1(b.get(at + 1..at + 1 + n).unwrap_or_default())
}

/// A mass of a sweep: twentieths of m/z, seconds on it, counts.
struct Point {
    mass: u16,
    dwell: f64,
    counts: f64,
}

struct Sweep {
    minutes: f64,
    /// What kind of sweep it is, a number whose meaning is not known (1 in every run seen).
    kind: u16,
    points: Vec<Point>,
}

/// The bytes of the sweep at `at`, when its two lengths agree.
fn length(b: &[u8], at: usize) -> Option<usize> {
    let n = usize::from(u16_at(b, at + 16)?);
    let words = usize::from(u16_at(b, at)?);
    let long = HEAD + MASS * n + TAIL;
    (n > 0 && (words.checked_sub(1)?) * 2 == long).then_some(long)
}

/// The sweep at `at`; `None` when it is damaged or cut.
fn sweep(b: &[u8], at: usize) -> Option<Sweep> {
    let long = length(b, at)?;
    let b = b.get(at..at + long)?;
    let good = |v: f64| (v.is_finite() && v >= 0.0).then_some(v);
    let point = |p: &[u8]| {
        Some(Point {
            mass: u16_at(p, 0).filter(|m| (1..=HIGHEST).contains(m))?,
            dwell: f32_at(p, 2).and_then(good).filter(|d| *d > 0.0)?,
            counts: f32_at(p, 6).and_then(good)?,
        })
    };
    let points = b[HEAD..long - TAIL].chunks_exact(MASS).map(point);
    Some(Sweep {
        minutes: good(f64::from_le_bytes(bytes(b, 2)?))? / 60.0,
        kind: u16_at(b, 12)?,
        points: points.collect::<Option<_>>()?,
    })
}

/// The sweeps of the file, and how many of those it declares are not there. The table at the end says where each one is; without it they follow each other.
fn sweeps(b: &[u8], first: usize, limits: &Limits) -> Result<(Vec<Sweep>, usize)> {
    let declared = u32_at(b, COUNT_AT).unwrap_or(0) as usize;
    // a cut inside the table leaves its first lines, and all the sweeps
    let table = place(b, TABLE_AT).filter(|t| (first + 1..=b.len()).contains(t));
    // a file that was never closed has no table, and can end with a blank part
    let end = table.unwrap_or_else(|| b.iter().rposition(|v| *v != 0).map_or(0, |p| p + 1));
    let (mut all, mut damaged) = (Vec::new(), 0);
    let (mut next, mut step) = (first, 0);
    for k in 0.. {
        let row = table.filter(|_| k < declared).map(|t| t + ROW * k);
        let told = row.and_then(|r| place(b, r));
        // a place before the last sweep is damaged; with no place and no length there is no next one
        let told = told.filter(|p| (next..end).contains(p));
        if told.is_none() && step == 0 && k > 0 {
            break;
        }
        let at = told.unwrap_or(next);
        if at >= end {
            break;
        }
        match sweep(&b[..table.unwrap_or(b.len())], at) {
            Some(s) => all.push(s),
            None => damaged += 1,
        }
        limits.ok_entries((all.len() + damaged) as u64)?;
        // the sweeps of a run are as long as the one before: a damaged length does not hide the next
        step = length(b, at).unwrap_or(step);
        next = at + step.max(1);
    }
    // a line of the table with no place was blanked, with whatever stands before it
    let blank = table.map_or(0, |t| {
        let line = |k: usize| b.get(t + ROW * k..)?.get(..4);
        (0..declared.min((b.len() - t) / ROW))
            .filter(|k| line(*k) == Some(&[0; 4]))
            .count()
    });
    let lost = declared.saturating_sub(all.len()).max(damaged).max(blank);
    Ok((all, lost))
}

/// The element of each mass of the method.
fn elements(b: &[u8], first: usize) -> Vec<(u16, String)> {
    let table = b.get(ELEMENTS..first).unwrap_or_default();
    let one = |r: &[u8]| {
        let name = super::latin1(&r[3..11]);
        let word = !name.is_empty() && name.bytes().all(|c| c.is_ascii_alphabetic());
        word.then_some((u16_at(r, 0)?, name))
    };
    table.chunks_exact(ELEMENT).filter_map(one).collect()
}

/// The sweeps over one list of masses.
struct Group {
    kind: u16,
    masses: Vec<u16>,
    sweeps: Vec<Sweep>,
}

fn grouped(all: Vec<Sweep>) -> Vec<Group> {
    let mut out: Vec<Group> = Vec::new();
    for s in all {
        let same =
            |g: &Group| g.kind == s.kind && g.masses.iter().eq(s.points.iter().map(|p| &p.mass));
        // the list seldom changes from a sweep to the next: the last group is looked at first
        match out.iter().rposition(same) {
            Some(i) => out[i].sweeps.push(s),
            None => out.push(Group {
                kind: s.kind,
                masses: s.points.iter().map(|p| p.mass).collect(),
                sweeps: vec![s],
            }),
        }
    }
    out
}

fn trace(id: String, kind: ChromKind, q1: Option<f64>, points: Vec<(f64, f64)>) -> Chromatogram {
    let (time, intensity) = points.into_iter().unzip();
    Chromatogram {
        index: 0,
        id,
        kind,
        q1,
        q3: None,
        unit: CPS.into(),
        time,
        intensity,
    }
}

fn cps(p: &Point) -> f64 {
    p.counts / p.dwell
}

/// The total and the highest point of each sweep.
fn totals(all: &[Sweep]) -> Vec<Chromatogram> {
    let over = |f: fn(&[Point]) -> f64| all.iter().map(|s| (s.minutes, f(&s.points))).collect();
    let total = over(|p| p.iter().map(cps).sum());
    let top = over(|p| p.iter().map(cps).fold(0.0, f64::max));
    vec![
        trace("TIC".into(), ChromKind::Tic, None, total),
        trace("BPC".into(), ChromKind::Bpc, None, top),
    ]
}

/// A trace for each mass of each list, from the lowest: `SIM SIC Q1=56 dwell=100 polarity=positive name=Fe`, with ` segment=` when the run has several lists and
/// ` transition=` for a mass measured again, as the runs of the later instruments.
fn traces(groups: &[Group], elements: &[(u16, String)]) -> Vec<Chromatogram> {
    let mut out = Vec::new();
    for (n, g) in groups.iter().enumerate() {
        let mut order: Vec<usize> = (0..g.masses.len()).collect();
        mzlab_core::sortc::slice_by(&mut order, |&a, &b| g.masses[a].cmp(&g.masses[b]));
        for (i, &k) in order.iter().enumerate() {
            let mass = g.masses[k];
            let mz = f64::from(mass) / PARTS;
            let mut id = format!("SIM SIC Q1={mz}");
            if groups.len() > 1 {
                id += &format!(" segment={}", n + 1);
            }
            let again = order[..i].iter().filter(|&&j| g.masses[j] == mass).count();
            if again > 0 {
                id += &format!(" transition={}", again + 1);
            }
            let dwell = g.sweeps[0].points[k].dwell;
            id += &format!(" dwell={} polarity=positive", (dwell * 1e6).round() / 1e3);
            if let Some((_, name)) = elements.iter().find(|e| f64::from(e.0) == mz.round()) {
                id += " name=";
                id += name;
            }
            let points = g.sweeps.iter().map(|s| (s.minutes, cps(&s.points[k])));
            out.push(trace(id, ChromKind::Sic, Some(mz), points.collect()));
        }
    }
    out
}

/// The sweeps as spectra.
fn spectra(all: &[Sweep]) -> (Vec<Scan>, Vec<Points>) {
    let one = |s: &Sweep| {
        let mz = s.points.iter().map(|p| f64::from(p.mass) / PARTS).collect();
        let points = by_mz((mz, s.points.iter().map(|p| cps(p) as f32).collect()));
        let scan = Scan {
            time: Some(s.minutes),
            polarity: 1,
            ..Scan::of(&points)
        };
        (scan, points)
    };
    all.iter().map(one).unzip()
}

fn about(b: &[u8]) -> About {
    let serial = pascal(b, SERIAL);
    // `G1234A JP00000000`: the product number, then the number of the instrument
    let model = serial.split_whitespace().next().map(str::to_string);
    let field = |name: &str, at: usize, own: bool| (name.to_string(), pascal(b, at), own);
    let mut fields = vec![
        field("method", METHOD, true),
        field("inlet", INLET, false),
        field("comment", COMMENT, true),
        field("operator", OPERATOR, true),
        ("serial number".to_string(), serial, true),
    ];
    fields.retain(|f| !f.1.is_empty());
    let part = |kind: &str, id: &str, name: &str| (kind.into(), id.into(), name.into());
    About {
        cut: false,
        acquired: chemstation_date(&pascal(b, DATE)),
        maker: Some("Agilent Technologies".into()),
        model,
        sample: Some(pascal(b, SAMPLE)).filter(|s| !s.is_empty()),
        components: vec![
            part("source", "MS:1000059", "inductively coupled plasma"),
            part("analyzer", "MS:1000081", "quadrupole"),
            part("detector", "MS:1000253", "electron multiplier"),
        ],
        source: Vec::new(),
        fields,
    }
}

fn decode(b: &[u8], limits: &Limits) -> Result<(One, Vec<Points>)> {
    let first = place(b, FIRST_AT).filter(|p| (ELEMENTS..b.len()).contains(p));
    let first = first.ok_or_else(|| broken(FORMAT, "no sweeps after the header"))?;
    let (all, lost) = sweeps(b, first, limits)?;
    if all.is_empty() {
        return Err(broken(FORMAT, "no sweep of the masses is whole"));
    }
    let mut one = One {
        lost,
        about: about(b),
        traces: totals(&all),
        ..One::default()
    };
    // more sweeps than masses, or many, are a run in time; a few over a long list are the spectrum of a sample and its replicates
    let masses = all.iter().map(|s| s.points.len()).max().unwrap_or(0);
    let mut points = Vec::new();
    if all.len() >= MANY_SWEEPS.min(masses + 1) {
        let mut groups = grouped(all);
        // a damaged byte gives a list of masses no other sweep has
        let before = groups.len();
        if groups.iter().any(|g| g.sweeps.len() > 1) {
            groups.retain(|g| g.sweeps.len() > 1);
        }
        one.lost += before - groups.len();
        one.traces.extend(traces(&groups, &elements(b, first)));
    } else {
        (one.scans, points) = spectra(&all);
    }
    Ok((one, points))
}
