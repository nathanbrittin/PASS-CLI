//! Pfeiffer Quadera measurements. Each channel has its own clock. Keep the
//! original samples as traces instead of interpolating a common scan grid.
mod jet;

use crate::exchange::run::{About, Layout, One, Points, Run};
use crate::exchange::{broken, named};
use mzlab_core::error::{Error, Result};
use mzlab_core::idxread::ReadAt;
use mzlab_core::mzml::{ChromKind, Chromatogram};
use mzlab_core::readers::{Fiducia, FileSet, Limits, Reader, ReaderEntry, CONTRATTO};
use mzlab_core::sortc::SortC as _;
use std::collections::BTreeMap;

const EXT: &str = ".qmp";
const MAGIC: &[u8] = b"\x00\x01\x00\x00Standard Jet DB\x00\x01\x00\x00\x00";

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "pfeiffer-qmp",
    contratto: CONTRATTO,
    estensioni: &[EXT],
    riconosci: |fs| match fs.find(EXT) {
        Some(i) if fs.testa(i, MAGIC.len()) == MAGIC => Fiducia::Si,
        _ => Fiducia::No,
    },
    open,
};

struct Traces(usize);

impl Layout for Traces {
    fn damaged_traces(&self) -> usize {
        self.0
    }

    fn points(&mut self, _: &mut dyn ReadAt, _: usize, k: usize) -> Result<Points> {
        Err(Error::new("error.badIndex").with("k", k))
    }
}

fn open(mut fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    let i = fs.find(EXT).ok_or_else(|| fs.not_accepted())?;
    let mut file = fs.members.remove(i);
    limits.fits(file.dim)?;
    let mut bytes = vec![0; usize::try_from(file.dim).map_err(|_| broken("QMP file size"))?];
    file.data.read_at(0, &mut bytes)?;
    let (one, damaged) = decode(&bytes, limits).map_err(|e| named(e, &file.name))?;
    Ok(Run {
        id: ENTRY.id,
        not_carried: crate::not_carried::QMP,
        file,
        samples: vec![one],
        layout: Box::new(Traces(damaged)),
    }
    .boxed())
}

#[derive(Default)]
struct Channel {
    unit: usize,
    points: Vec<(i64, f64)>,
}

fn decode(bytes: &[u8], limits: &Limits) -> Result<(One, usize)> {
    // Allow for the source, both long values, decoded pairs and output vectors.
    let free = limits.byte.saturating_sub(bytes.len() as u64);
    let limit = (free / 64).min(limits.entries as u64) as usize;
    let jet::History {
        blocks,
        mut lost,
        mut damaged,
    } = jet::read(bytes, limit).ok_or_else(|| broken("QMP measurement history"))?;
    let mut series = BTreeMap::<u32, Channel>::new();
    let mut masses = BTreeMap::new();
    for block in blocks {
        // A mass summary repeats the final current and timestamp. Only use
        // an unambiguous pair, never infer a mass from table row order.
        if let Some(mass) = block.mass.filter(|m| *m > 0.0)
            && let [(t, value)] = block.points.as_slice()
        {
            masses
                .entry((*t, value.to_bits()))
                .and_modify(|m| *m = None)
                .or_insert(Some(mass));
            continue;
        }
        let ch = series.entry(block.component).or_default();
        if !ch.points.is_empty() && ch.unit != block.unit {
            damaged.insert(block.component);
            lost += 1;
            continue;
        }
        ch.unit = block.unit;
        ch.points.extend(block.points);
    }
    let start = series
        .values()
        .flat_map(|c| &c.points)
        .map(|p| p.0)
        .min()
        .ok_or_else(|| broken("No QMP measurement points"))?;
    let mut ends = std::collections::BTreeSet::new();
    for ch in series.values_mut() {
        ch.points.sortc_by_key(|p| p.0);
        if ch.unit == 1
            && let Some(&(t, v)) = ch.points.last()
            && !ends.insert((t, v.to_bits()))
        {
            masses.remove(&(t, v.to_bits()));
        }
    }
    // A missing row can hide another current with the same endpoint.
    // Summary matches are only provable with the complete history.
    if lost != 0 {
        masses.clear();
    }
    let mut traces = Vec::new();
    for (component, ch) in series {
        let &(t, v) = ch
            .points
            .last()
            .ok_or_else(|| broken("Empty QMP channel"))?;
        let mass = masses
            .get(&(t, v.to_bits()))
            .copied()
            .flatten()
            .filter(|_| ch.unit == 1);
        traces.push(trace(traces.len(), component, ch, start, mass));
    }
    Ok((
        One {
            traces,
            lost,
            about: About {
                maker: Some("Pfeiffer Vacuum".into()),
                ..About::default()
            },
            ..One::default()
        },
        damaged.len(),
    ))
}

fn trace(index: usize, component: u32, ch: Channel, start: i64, mass: Option<f64>) -> Chromatogram {
    let id = match mass {
        Some(m) => format!("SIM SIC Q1={m} channel={component}"),
        None => format!("Channel {component}"),
    };
    let unit = match ch.unit {
        1 => "ampere",
        7 => "volt",
        _ => "",
    };
    let (time, intensity) = ch
        .points
        .into_iter()
        .map(|(t, v)| ((t - start) as f64 / 600_000_000.0, v))
        .unzip();
    Chromatogram {
        index,
        id,
        kind: if mass.is_some() {
            ChromKind::Sic
        } else {
            ChromKind::Analog
        },
        q1: mass,
        q3: None,
        unit: unit.into(),
        time,
        intensity,
    }
}

#[cfg(test)]
mod tests;
