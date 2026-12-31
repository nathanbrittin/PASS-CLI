//! An Agilent ICP-MS run (7700 to 8900, one `.d` of a batch `.b`): the counts of a short list of masses, sweep after sweep (docs/agenti/agilent-icp.md).
//! `MSScan.bin` has a record per sweep, `MSProfile.bin` a block of 28 bytes per mass, `MSTS_XSpecific.xml` the element and the time spent on each mass, and
//! `MSTS_XAddition.xml` the two masses of each pair of a triple quadrupole. The values are counts per second, as the CSV that the maker's program leaves in the run.

use std::collections::BTreeMap;

use super::lcmethod::{blocks, tag};
use super::lcms::SCAN_MRM;
use super::scan::{Kind, Layout, ScanRec};
use super::{info, AgilentD, Files, SCAN_SIM};
use crate::error::{Error, Result};
use crate::mzml::{ChromKind, Chromatogram};

pub(super) const TIMES: &str = "AcqData/MSTS_XSpecific.xml";
pub(super) const PAIRS: &str = "MSTS_XAddition.xml";
const CPS: &str = "counts per second";
/// A mass in a block: its number (`f32`), then three `f64`.
const BLOCK: usize = 28;

/// The fields of a sweep in `MSScan.bin` (136 bytes), for a folder without its xsd.
const SCAN_FIELDS: &[(&str, Kind)] = &[
    ("ScanID", Kind::I32),
    ("ScanMethodID", Kind::I32),
    ("TimeSegmentID", Kind::I32),
    ("ScanTime", Kind::F64),
    ("MSLevel", Kind::I32),
    ("ScanType", Kind::I32),
    ("TIC", Kind::F64),
    ("BasePeakMZ", Kind::F64),
    ("BasePeakValue", Kind::F64),
    ("Status", Kind::I32),
    ("IonMode", Kind::I32),
    ("IonPolarity", Kind::I32),
    ("SamplingPeriod", Kind::F64),
];
const SPECTRUM_FIELDS: &[(&str, Kind)] = &[
    ("SpectrumFormatID", Kind::I32),
    ("SpectrumOffset", Kind::I64),
    ("ByteCount", Kind::I32),
    ("PointCount", Kind::I32),
    ("MinX", Kind::F64),
    ("MaxX", Kind::F64),
    ("MinY", Kind::F64),
    ("MaxY", Kind::F64),
    ("XSpecificOffset", Kind::I64),
    ("XSpecificByteCount", Kind::I32),
];

pub(super) fn layout() -> Layout {
    Layout::of(SCAN_FIELDS, SPECTRUM_FIELDS)
}

/// A mass of the method, in the order of the blocks.
#[derive(Debug, Clone, Default, PartialEq)]
struct Mass {
    mz: f64,
    /// The mass the first quadrupole selects, when it selects one.
    q1: Option<f64>,
    mapped: bool,
    element: String,
    /// The time spent on it in a sweep, in seconds (0: not said).
    seconds: f64,
}

/// What the two XML files say of the masses, by time segment.
#[derive(Debug, Default)]
pub(super) struct Method {
    segments: Vec<(i32, BTreeMap<usize, Mass>)>,
    /// The instrument is a triple quadrupole.
    triple: bool,
    /// The instrument numbers its masses 1, 2, 3 and the file with the pairs is not there.
    unpaired: bool,
}

fn number(block: &str, name: &str) -> Option<f64> {
    let v: f64 = tag(block, name)?.parse().ok()?;
    (v.is_finite() && v > 0.0).then_some(v)
}

/// Each element `name` with its time segment (its attribute, else its place).
fn by_segment<'a>(xml: &'a str, name: &str) -> Vec<(i32, &'a str)> {
    let open = format!("<{name} ");
    let parts = xml.split(open.as_str()).skip(1);
    let one = |(k, b): (usize, &'a str)| {
        let id = b.split_once("TimeSegmentID=\"").and_then(|(_, t)| {
            let (n, _) = t.split_once('"')?;
            n.parse().ok()
        });
        (id.unwrap_or(k as i32 + 1), b)
    };
    parts.enumerate().map(one).collect()
}

impl Method {
    /// The method of an ICP-MS run, `None` for any other run.
    pub(super) fn read(
        times: Option<&[u8]>,
        pairs: Option<&[u8]>,
        devices: Option<&[u8]>,
    ) -> Option<Method> {
        let names = devices.map(info::devices).unwrap_or_default();
        let icp = names.iter().any(|d| d.name.starts_with("ICP"));
        let text = |b: Option<&[u8]>| super::method::decode(b.unwrap_or(&[]));
        let mut out = Method::default();
        for (id, segment) in by_segment(&text(times), "IonRecord") {
            let mass = |b: &str| Mass {
                mz: number(b, "Mass").unwrap_or(0.0),
                q1: None,
                mapped: false,
                element: tag(b, "Name").unwrap_or_default(),
                seconds: number(b, "AccumulationTime").unwrap_or(0.0),
            };
            let masses = blocks(segment, "Masses")
                .into_iter()
                .map(mass)
                .enumerate()
                .collect();
            out.segments.push((id, masses));
        }
        if !icp && out.segments.iter().all(|s| s.1.is_empty()) {
            return None;
        }
        let pairs = text(pairs);
        let mut paired = false;
        for (id, segment) in by_segment(&pairs, "MSTS_XAddition") {
            // in the other mode the first quadrupole lets every mass through
            let both = tag(segment, "ScanType").is_some_and(|t| t == "MS_MS");
            let at = out.segments.iter().position(|s| s.0 == id);
            let at = at.unwrap_or_else(|| {
                out.segments.push((id, BTreeMap::new()));
                out.segments.len() - 1
            });
            let masses = &mut out.segments[at].1;
            for (k, b) in blocks(segment, "MSTS_XAddition_IndexedMasses")
                .into_iter()
                .enumerate()
            {
                // Keep sparse positions without allocating up to an untrusted index.
                let k = match tag(b, "Index") {
                    Some(n) => match n.parse::<usize>().ok().and_then(|v| v.checked_sub(1)) {
                        Some(i) => i,
                        None => continue,
                    },
                    None => k,
                };
                if let Some((q1, q3)) = number(b, "PrecursorIonMZ").zip(number(b, "ProductIonMZ")) {
                    let m = masses.entry(k).or_default();
                    (m.mz, m.q1) = (q3, both.then_some(q1));
                    m.mapped = true;
                    paired = true;
                }
            }
        }
        out.triple = paired || names.iter().any(|d| d.name.contains("QQQ"));
        out.unpaired = out.triple && !paired;
        Some(out)
    }

    fn of(&self, r: &ScanRec) -> Option<&BTreeMap<usize, Mass>> {
        let (_, list) = self.segments.iter().find(|s| s.0 == r.segment)?;
        (self.triple || (complete(list, r) && list.values().all(|m| m.mz > 0.0))).then_some(list)
    }
}

fn complete(list: &BTreeMap<usize, Mass>, r: &ScanRec) -> bool {
    list.len() == r.points as usize && list.keys().next_back().is_none_or(|&k| k < list.len())
}

/// So many sweeps are a run in time, however many masses there are.
const MANY_SWEEPS: usize = 10;

impl Method {
    // With only part of the table, keep unresolved signals as channels. The
    // profile numbers on a QQQ are positions, not masses.
    fn incomplete(&self, all: &[ScanRec]) -> Vec<i32> {
        let mut ids = Vec::new();
        if self.triple && !self.unpaired {
            for r in all {
                if !ids.contains(&r.segment)
                    && self
                        .of(r)
                        .is_none_or(|l| !complete(l, r) || l.values().any(|m| !m.mapped))
                {
                    ids.push(r.segment);
                }
            }
        }
        ids
    }

    fn report(&self, d: &mut AgilentD, cps: bool, incomplete: &[i32]) {
        if cps {
            d.unit = CPS;
        } else {
            d.notes.push(format!("{TIMES} does not say how long each mass was measured: the values are counts of a sweep, not counts per second"));
        }
        if self.unpaired {
            d.notes.push(format!(
                "{PAIRS} is missing: the m/z are 1, 2, 3, the places of the masses in the method"
            ));
        }
        for segment in incomplete {
            d.notes.push(format!(
            "{PAIRS} is incomplete in segment {segment}: channels without a mass mapping are numbered by position"
        ));
        }
    }

    /// The run is read as one trace per mass: a segment has more sweeps than masses, or many, or selects pairs, which no spectrum shows. A few sweeps over a long list
    /// (the spectrum of a sample, its replicates) are spectra. One answer for the whole run: it is one experiment.
    fn traced(&self, all: &[ScanRec]) -> bool {
        self.segments
            .iter()
            .any(|s| s.1.values().any(|m| m.q1.is_some()))
            || all.iter().any(|r| {
                let sweeps = all.iter().filter(|x| x.segment == r.segment).count();
                sweeps >= MANY_SWEEPS.min(r.points as usize + 1)
            })
    }
}

/// The masses and the counts of a sweep, `None` when its block is damaged. The first two of the three columns hold the counts (equal in every run seen).
fn sweep(profile: &[u8], r: &ScanRec) -> Option<Vec<(f64, f64)>> {
    let n = r.points as usize;
    let at = usize::try_from(r.offset).ok()?;
    let block = profile.get(at..at.checked_add(r.bytes as usize)?)?;
    if block.len() != n.checked_mul(BLOCK)? {
        return None;
    }
    let (masses, counts) = block.split_at(n * 4);
    let pairs = masses
        .as_chunks::<4>()
        .0
        .iter()
        .zip(counts.as_chunks::<8>().0);
    let good = |v: f64| (v.is_finite() && v >= 0.0).then_some(v);
    pairs
        .map(|(m, c)| {
            let m = f64::from(f32::from_le_bytes(*m));
            // no mass is 0: a block of zeros is a part a stopped download left blank
            Some((good(m).filter(|m| *m > 0.0)?, good(f64::from_le_bytes(*c))?))
        })
        .collect()
}

struct Trace {
    segment: i32,
    mass: Mass,
    time: Vec<f64>,
    values: Vec<f64>,
}

impl Trace {
    fn new(segment: i32, mass: &Mass) -> Trace {
        Trace {
            segment,
            mass: mass.clone(),
            time: Vec::new(),
            values: Vec::new(),
        }
    }
}

/// The total and the highest of the points of a sweep: the record of the file has those of the counts.
fn totals(r: &mut ScanRec, points: &[(f64, f64)]) {
    (r.base_mz, r.base_value, r.tic) = (0.0, 0.0, 0.0);
    for &(mz, v) in points {
        r.tic += v;
        if v > r.base_value {
            (r.base_mz, r.base_value) = (mz, v);
        }
    }
    r.max_y = r.base_value;
}

/// The method and the bytes of `MSProfile.bin`.
pub(super) type Run = (Method, Vec<u8>);

/// The run of a folder; with `icp`, its points are in counts per second: spectra, or traces, one for each mass (or pair) of each time segment.
pub(super) fn open(name: &str, f: &Files, icp: Option<Run>) -> Result<AgilentD> {
    let mut d = AgilentD::open(name, f)?;
    let Some((mut method, profile)) = icp else {
        return Ok(d);
    };
    let all = std::mem::take(&mut d.records);
    // Only a single-segment run can safely tolerate different numbering.
    if let ([one], Some(first)) = (method.segments.as_mut_slice(), all.first())
        && all.iter().all(|r| r.segment == first.segment)
    {
        one.0 = first.segment;
    }
    let cps = all.iter().all(|r| {
        method
            .of(r)
            .is_some_and(|l| complete(l, r) && l.values().all(|m| m.seconds > 0.0))
    });
    let incomplete = method.incomplete(&all);
    let partial = !incomplete.is_empty();
    let traced = partial || method.traced(&all);
    let mut inline = vec![(Vec::new(), Vec::new()); all.last().map_or(0, |r| r.ordinal + 1)];
    let mut traces: Vec<Trace> = Vec::new();
    for mut r in all {
        let Some(mut points) = sweep(&profile, &r) else {
            d.damaged += 1;
            continue;
        };
        let list = method.of(&r);
        let at = traces
            .iter()
            .position(|t| t.segment == r.segment)
            .unwrap_or(traces.len());
        for (k, p) in points.iter_mut().enumerate() {
            let own = Mass {
                mz: p.0,
                ..Mass::default()
            };
            let mass = list.and_then(|l| l.get(&k)).unwrap_or(&own);
            p.0 = if partial && !mass.mapped {
                0.0
            } else {
                mass.mz
            };
            if cps {
                p.1 /= mass.seconds;
            }
            if traced {
                if traces.get(at + k).is_none_or(|t| t.segment != r.segment) {
                    traces.insert(at + k, Trace::new(r.segment, mass));
                }
                traces[at + k].time.push(r.time_min);
                traces[at + k].values.push(p.1);
            }
        }
        crate::sortc::slice_by(&mut points, |a, b| a.0.total_cmp(&b.0));
        totals(&mut r, &points);
        r.id = r.ordinal as i32 + 1;
        (r.level, r.format, r.scan_type) = (1, 0, if traced { SCAN_MRM } else { SCAN_SIM });
        if traced {
            r.points = 0;
        } else {
            inline[r.ordinal] = points.into_iter().unzip();
        }
        d.records.push(r);
    }
    if d.records.is_empty() {
        return Err(Error::new("err.file.agilent").with("detail", "no sweep of masses is whole"));
    }
    method.report(&mut d, cps, &incomplete);
    d.inline = Some(inline);
    d.icp_quads = if method.triple { 2 } else { 1 };
    d.traces = named(traces, d.unit, partial);
    Ok(d)
}

/// The traces with their ids: `SIM SIC Q1=56 dwell=100 polarity=positive name=Fe`, or `SRM SIC Q1=75 Q3=91 …`; ` segment=` when the run has several (the steps of the
/// tune), ` transition=` when a segment measures the same mass again.
fn named(all: Vec<Trace>, unit: &str, partial: bool) -> Vec<Chromatogram> {
    let several = all.iter().any(|t| t.segment != all[0].segment);
    let key = |t: &Trace| (t.segment, t.mass.mz, t.mass.q1);
    let again = |k: usize| 1 + all[..k].iter().filter(|t| key(t) == key(&all[k])).count();
    let again: Vec<usize> = (0..all.len()).map(again).collect();
    let one = |(t, again): (Trace, usize)| {
        let m = t.mass;
        let unknown = partial && !m.mapped;
        let mut id = match m.q1 {
            None if unknown => format!("ICP channel {}", m.mz),
            Some(q1) => format!("SRM SIC Q1={q1} Q3={}", m.mz),
            None => format!("SIM SIC Q1={}", m.mz),
        };
        if several {
            id += &format!(" segment={}", t.segment);
        }
        if again > 1 {
            id += &format!(" transition={again}");
        }
        if m.seconds > 0.0 {
            id += &format!(" dwell={}", (m.seconds * 1e6).round() / 1e3);
        }
        id += " polarity=positive";
        if !m.element.is_empty() {
            id += " name=";
            id += &m.element;
        }
        Chromatogram {
            index: 0,
            id,
            kind: if unknown {
                ChromKind::Other
            } else {
                m.q1.map_or(ChromKind::Sic, |_| ChromKind::Srm)
            },
            q1: m.q1.or((!unknown).then_some(m.mz)),
            q3: m.q1.map(|_| m.mz),
            unit: unit.into(),
            time: t.time,
            intensity: t.values,
        }
    };
    all.into_iter().zip(again).map(one).collect()
}
