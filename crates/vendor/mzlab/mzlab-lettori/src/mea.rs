//! `.mea` of the GC-IMS instruments of G.A.S. (FlavourSpec): a header of `name = value [unit]` lines, a zero byte, then one spectrum of drift times after the other (docs/agenti/small-formats.md).
//! The instrument measures no mass: the run opens as traces over the retention time.

use crate::exchange::run::{base, About, Layout, One, Points, Run};
use crate::exchange::{broken, named};
use mzlab_core::error::{Error, Result};
use mzlab_core::idxread::ReadAt;
use mzlab_core::mzml::{ChromKind, Chromatogram};
use mzlab_core::readers::{Fiducia, FileSet, Limits, Reader, ReaderEntry, CONTRATTO};

// the page gunzips it itself, as an mzXML.gz: only the app and the CLI carry this reader
#[cfg(feature = "tutte")]
pub mod gz;

const EXTENSION: &str = ".mea";
/// The header of a long run records its flows and pressures one by one.
pub(super) const LONGEST: usize = 1 << 20;
/// Written by every version met.
pub(super) const MARK: &str = "Chunk sample count";
const SECOND: f64 = 1.0 / 60.0;

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "gas-mea",
    contratto: CONTRATTO,
    estensioni: &[EXTENSION],
    riconosci: |fs| match fs.find(EXTENSION) {
        Some(i) if Head::read(&fs.testa(i, LONGEST)).is_some() => Fiducia::Si,
        _ => Fiducia::No,
    },
    open,
};

/// One line of the header.
struct Line {
    name: String,
    value: String,
    unit: String,
}

pub(super) struct Head {
    lines: Vec<Line>,
    /// Where the spectra start.
    data: u64,
}

impl Head {
    pub(super) fn read(b: &[u8]) -> Option<Head> {
        let end = b.iter().position(|&c| c == 0)?;
        let text: String = match std::str::from_utf8(&b[..end]) {
            Ok(s) => s.into(),
            Err(_) => b[..end].iter().map(|&c| char::from(c)).collect(),
        };
        let line = |l: &str| {
            let (name, rest) = l.split_once('=')?;
            let rest = rest.trim();
            // the unit is in brackets after the value, which may have brackets of its own between quotes
            let (value, unit) = match rest.rsplit_once('[') {
                Some((v, u)) if u.ends_with(']') => (v.trim(), &u[..u.len() - 1]),
                _ => (rest, ""),
            };
            Some(Line {
                name: name.trim().into(),
                value: value.trim_matches('"').trim().into(),
                unit: unit.into(),
            })
        };
        let lines: Vec<Line> = text.lines().filter_map(line).collect();
        let ours = lines.iter().any(|l| l.name == MARK);
        ours.then_some(Head {
            lines,
            data: end as u64 + 1,
        })
    }

    fn line(&self, name: &str) -> Option<&Line> {
        self.lines.iter().find(|l| l.name == name)
    }

    fn text(&self, name: &str) -> Option<String> {
        let v = self.line(name)?.value.clone();
        (!v.is_empty()).then_some(v)
    }

    fn count(&self, name: &str) -> Result<usize> {
        let n = self.line(name).and_then(|l| l.value.parse().ok());
        n.filter(|&n| n > 0)
            .ok_or_else(|| broken(format!("no {name}")))
    }

    /// An interval in seconds.
    fn seconds(&self, name: &str) -> Option<f64> {
        let l = self.line(name)?;
        let scale = match l.unit.as_str() {
            "ms" => 1e-3,
            "s" => 1.0,
            _ => return None,
        };
        l.value.parse::<f64>().ok().map(|v| v * scale)
    }
}

/// There is no spectrum to read: the file has none by mass.
struct NoScan;

impl Layout for NoScan {
    fn points(&mut self, _data: &mut dyn ReadAt, _c: usize, k: usize) -> Result<Points> {
        Err(Error::new("error.badIndex").with("k", k))
    }
}

pub(super) fn open(mut fs: FileSet, _limits: &Limits) -> Result<Box<dyn Reader>> {
    let i = fs.find(EXTENSION).ok_or_else(|| fs.not_accepted())?;
    let head = Head::read(&fs.testa(i, LONGEST)).ok_or_else(|| fs.not_accepted())?;
    let mut file = fs.members.remove(i);
    let name = base(&file.name).to_string();
    let (traces, lost) = traces(&head, &mut *file.data, file.dim).map_err(|e| named(e, &name))?;
    let one = One {
        name: None,
        traces,
        lost,
        about: about(&head),
        ..One::default()
    };
    Ok(Run {
        id: ENTRY.id,
        not_carried: crate::not_carried::GAS_MEA,
        file,
        samples: vec![one],
        layout: Box::new(NoScan),
    }
    .boxed())
}

fn trace(id: &str, unit: &str, step: f64, intensity: Vec<f64>) -> Chromatogram {
    Chromatogram {
        index: 0,
        id: id.into(),
        kind: ChromKind::Analog,
        q1: None,
        q3: None,
        unit: unit.into(),
        time: (0..intensity.len()).map(|k| k as f64 * step).collect(),
        intensity,
    }
}

/// The traces of the run and how many of its spectra the file does not hold.
fn traces(h: &Head, data: &mut dyn ReadAt, dim: u64) -> Result<(Vec<Chromatogram>, usize)> {
    let (wide, declared) = (h.count(MARK)?, h.count("Chunks count")?);
    let row = 2 * wide as u64;
    let held = (dim.saturating_sub(h.data) / row).min(declared as u64) as usize;
    if held == 0 {
        return Err(broken("no spectrum of drift times"));
    }
    // each row is the mean of so many pulses, and the instrument waits one more to store it
    let pulses = h.count("Chunk averages")? as f64 + 1.0;
    let every = h.seconds("Chunk trigger repetition");
    let step = every.ok_or_else(|| broken("no Chunk trigger repetition"))? * pulses * SECOND;
    let mut rows = Rows {
        data,
        at: h.data,
        buffer: vec![0; row as usize],
    };
    let mut drift = vec![0i64; wide];
    let (mut total, mut top) = (Vec::with_capacity(held), Vec::with_capacity(held));
    for k in 0..held {
        let (mut sum, mut high) = (0i64, i16::MIN);
        for (v, d) in rows.row(k)?.zip(&mut drift) {
            *d += i64::from(v);
            sum += i64::from(v);
            high = high.max(v);
        }
        total.push(sum as f64);
        top.push(f64::from(high));
    }
    // the ions of the drift gas give the highest sum over the run; a compound takes its charge from them
    let ions = (0..wide).max_by_key(|&i| (drift[i], wide - i)).unwrap_or(0);
    let mut reactant = Vec::with_capacity(held);
    for k in 0..held {
        reactant.push(rows.row(k)?.nth(ions).map_or(0.0, f64::from));
    }
    let mut out = vec![
        trace("Sum over the drift time", "", step, total),
        trace("Highest point of the drift time", "", step, top),
        trace("Reactant ion peak", "", step, reactant),
    ];
    for (name, every) in [
        ("Flow Epc 1", "Flow record interval"),
        ("Flow Epc 2", "Flow record interval"),
        ("Pressure Epc 1", "Pressure record interval"),
        ("Pressure Epc 2", "Pressure record interval"),
        ("Pressure Ambient", "Pressure record interval"),
    ] {
        let (Some(l), Some(every)) = (h.line(name), h.seconds(every)) else {
            continue;
        };
        // `[kPa*1000]`: the values are written a thousand times larger
        let (unit, scale) = match l.unit.split_once('*') {
            Some((u, n)) => (u, n.parse().unwrap_or(1.0)),
            None => (l.unit.as_str(), 1.0),
        };
        let one = |v: &str| v.parse::<f64>().ok().map(|v| v / scale);
        let values: Vec<f64> = l.value.split_whitespace().map_while(one).collect();
        if !values.is_empty() {
            out.push(trace(name, unit, every * SECOND, values));
        }
    }
    Ok((out, declared - held))
}

struct Rows<'a> {
    data: &'a mut dyn ReadAt,
    at: u64,
    buffer: Vec<u8>,
}

impl Rows<'_> {
    fn row(&mut self, k: usize) -> Result<impl Iterator<Item = i16> + '_> {
        let at = self.at + (k * self.buffer.len()) as u64;
        self.data.read_at(at, &mut self.buffer)?;
        let pairs = self.buffer.chunks_exact(2);
        Ok(pairs.map(|c| i16::from_le_bytes([c[0], c[1]])))
    }
}

fn about(h: &Head) -> About {
    let recorded = |l: &&Line| l.value.len() < 200 && !l.value.is_empty();
    let fields = h.lines.iter().filter(recorded).map(|l| {
        let value = match l.unit.as_str() {
            "" => l.value.clone(),
            u => format!("{} {u}", l.value),
        };
        (l.name.clone(), value, false)
    });
    About {
        acquired: h.text("Timestamp"),
        maker: Some("G.A.S.".into()),
        model: h.text("Machine type"),
        sample: h.text("Sample"),
        fields: fields.collect(),
        ..About::default()
    }
}
